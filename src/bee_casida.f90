!> calculation = 'exciton' or 'trion'  (static properties)
!>
!> Builds and diagonalises the effective two-particle Hamiltonian on the
!> k-point mesh (Tamm-Dancoff form of the Casida equation, see
!> docs/bee_subroutines.tex):
!>   H(k,q) = E(k) delta_kq + K(k,q) w(q)
!>   E(k)   = eps_c(k) - eps_v(k)          exciton (eps_v from energy_v_file,
!>                                          0 if it is not given)
!>          = eps_c(k) + E_exc              trion (exciton_energy)
!>   K      = kernel_scale/epsilon F + x_corr F_c
!>            [ + ee_spin_factor/epsilon_ee W ]   trions
!> w(q) are the k-point weights. With D = diag(w), K D is similar to the
!> matrix D^(1/2) K D^(1/2), which is Hermitian when K is: both have the
!> same eigenvalues (weighting = 'symmetric' or 'general'). The original
!> code gave K D to a Hermitian solver ('legacy'), which only reads one
!> triangle and therefore solves a different problem.
!> Eigenvalues are written relative to E(k_ref) (eV): negative values are
!> bound states.
module bee_casida
   use bee_kinds
   use bee_variables
   use bee_parallel, only: ionode, bee_error
   use bee_io,       only: open_new, read_kmatrix
   use bee_qe,       only: read_energies, read_weights
   implicit none
   private
   public :: run_casida

   interface
      subroutine zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
         import :: dp
         character, intent(in) :: jobz, uplo
         integer, intent(in) :: n, lda, lwork
         complex(dp), intent(inout) :: a(lda,*)
         real(dp), intent(out) :: w(*), rwork(*)
         complex(dp), intent(inout) :: work(*)
         integer, intent(out) :: info
      end subroutine zheev
      subroutine zgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, &
                       work, lwork, rwork, info)
         import :: dp
         character, intent(in) :: jobvl, jobvr
         integer, intent(in) :: n, lda, ldvl, ldvr, lwork
         complex(dp), intent(inout) :: a(lda,*)
         complex(dp), intent(out) :: w(*), vl(ldvl,*), vr(ldvr,*)
         complex(dp), intent(inout) :: work(*)
         real(dp), intent(out) :: rwork(*)
         integer, intent(out) :: info
      end subroutine zgeev
   end interface

contains

   subroutine run_casida(with_trion)
      logical, intent(in) :: with_trion
      real(dp),    allocatable :: e(:), ev_e(:), wk(:), ev(:), evi(:)
      complex(dp), allocatable :: h(:,:), kt(:,:), kmat(:,:), x(:,:)
      character(len=16) :: scheme
      real(dp) :: dev, eref
      integer  :: i, u

      allocate(e(nk), wk(nk), ev(nk), evi(nk), h(nk,nk), kt(nk,nk), kmat(nk,nk))
      call read_energies(energy_file, nk, energy_unit, e)
      if (.not. with_trion .and. len_trim(energy_v_file) > 0) then
         allocate(ev_e(nk))
         call read_energies(energy_v_file, nk, energy_unit, ev_e)
         e = e - ev_e
      end if
      eref = e(ik_ref)
      if (with_trion) e = e + exciton_energy/hartree_ev
      call read_weights(weight_file, nk, wk)
      if (any(wk <= 0.0_dp)) call bee_error('run_casida', &
          'all k-point weights must be > 0')

      ! ---- total kernel K (without weights)
      kt = zero
      if (len_trim(kernel_file) > 0 .and. kernel_scale /= 0.0_dp) then
         call read_kmatrix(kernel_file, nk, kmat)
         kt = kt + (kernel_scale/epsilon)*kmat
      end if
      if (len_trim(corr_file) > 0 .and. x_corr /= 0.0_dp) then
         call read_kmatrix(corr_file, nk, kmat)
         kt = kt + x_corr*kmat
      end if
      if (with_trion) then
         call read_kmatrix(w_file, nk, kmat)
         kt = kt + (ee_spin_factor/epsilon_ee)*kmat
      end if
      deallocate(kmat)

      dev = 0.0_dp
      if (sum(abs(kt)) > 0.0_dp) dev = sqrt(sum(abs(kt - conjg(transpose(kt)))**2)) &
                                     / sqrt(sum(abs(kt)**2))
      scheme = weighting
      if (scheme == 'auto') then
         scheme = 'symmetric'
         if (dev > herm_tol) scheme = 'general'
      end if
      if (ionode) then
         write(stdout,'(a,es10.3)') ' |K - K^H| / |K| = ', dev
         write(stdout,'(a)') ' weighting scheme: '//trim(scheme)
         if (scheme == 'symmetric' .and. dev > herm_tol) write(stdout,'(a)') &
            ' WARNING: K is not Hermitian; its Hermitian part is used.'
         if (scheme == 'legacy') write(stdout,'(a)') ' WARNING: legacy '// &
            'weighting solves a different (wrong) eigenproblem; use it only'// &
            ' to reproduce old results.'
      end if

      allocate(x(nk,nk))
      evi = 0.0_dp
      select case (scheme)
      case ('legacy')
         h = kt*spread(wk, 1, nk)
         call add_diagonal(h, e)
         call diag_hermitian(h, ev)
         x = h
      case ('symmetric')
         h = kt*spread(sqrt(wk), 1, nk)*spread(sqrt(wk), 2, nk)
         h = 0.5_dp*(h + conjg(transpose(h)))
         call add_diagonal(h, e)
         call diag_hermitian(h, ev)
         x = h
      case ('general')
         h = kt*spread(wk, 1, nk)
         call add_diagonal(h, e)
         call diag_general(h, ev, evi, x)
         ! X = sqrt(w) A, normalised: sum_k |X(k)|^2 = 1
         do i = 1, nk
            x(:,i) = sqrt(wk)*x(:,i)
            x(:,i) = x(:,i)/sqrt(sum(abs(x(:,i))**2))
         end do
         if (ionode .and. maxval(abs(evi)) > 1.0e-10_dp) write(stdout, &
            '(a,es10.3,a)') ' WARNING: complex eigenvalues, max |Im E| =', &
            hartree_ev*maxval(abs(evi)), ' eV (third column of Eq0)'
      end select

      if (.not. ionode) return
      u = open_new('Eq0')
      do i = 1, nk
         if (scheme == 'general') then
            write(u,'(i8,2es26.15e3)') i, hartree_ev*(ev(i) - eref), hartree_ev*evi(i)
         else
            write(u,'(i8,es26.15e3)') i, hartree_ev*(ev(i) - eref)
         end if
      end do
      close(u)
      write(stdout,'(a)') ' lowest states (eV, relative to E(k_ref)):'
      do i = 1, min(nk, 10)
         write(stdout,'(i8,f16.8)') i, hartree_ev*(ev(i) - eref)
      end do

      if (write_vectors) call write_eigenvectors(x)
      if (spectra) call write_spectra(hartree_ev*ev, x, wk)
   end subroutine run_casida

   subroutine add_diagonal(h, e)
      complex(dp), intent(inout) :: h(:,:)
      real(dp),    intent(in)    :: e(:)
      integer :: i
      do i = 1, size(e)
         h(i,i) = h(i,i) + e(i)
      end do
   end subroutine add_diagonal

   !> LAPACK ZHEEV (upper triangle), eigenvalues ascending.
   subroutine diag_hermitian(h, ev)
      complex(dp), intent(inout) :: h(:,:)
      real(dp),    intent(out)   :: ev(:)
      complex(dp), allocatable :: work(:)
      real(dp),    allocatable :: rwork(:)
      complex(dp) :: wq(1)
      integer :: n, lwork, info
      character(len=12) :: cinfo
      n = size(h,1)
      allocate(rwork(max(1, 3*n-2)))
      call zheev('V', 'U', n, h, n, ev, wq, -1, rwork, info)
      lwork = max(2*n-1, int(real(wq(1))))
      allocate(work(lwork))
      call zheev('V', 'U', n, h, n, ev, work, lwork, rwork, info)
      if (info /= 0) then
         write(cinfo,'(i12)') info
         call bee_error('diag_hermitian', 'ZHEEV failed, info = '//adjustl(cinfo))
      end if
   end subroutine diag_hermitian

   !> LAPACK ZGEEV (right eigenvectors), sorted by the real part.
   subroutine diag_general(h, evr, evi, vr)
      complex(dp), intent(inout) :: h(:,:)
      real(dp),    intent(out)   :: evr(:), evi(:)
      complex(dp), intent(out)   :: vr(:,:)
      complex(dp), allocatable :: work(:), w(:), vtmp(:,:)
      real(dp),    allocatable :: rwork(:)
      complex(dp) :: wq(1), vl(1,1)
      integer, allocatable :: idx(:)
      integer :: n, lwork, info, i, j, t
      character(len=12) :: cinfo
      n = size(h,1)
      allocate(rwork(2*n), w(n), vtmp(n,n), idx(n))
      call zgeev('N', 'V', n, h, n, w, vl, 1, vtmp, n, wq, -1, rwork, info)
      lwork = max(2*n, int(real(wq(1))))
      allocate(work(lwork))
      call zgeev('N', 'V', n, h, n, w, vl, 1, vtmp, n, work, lwork, rwork, info)
      if (info /= 0) then
         write(cinfo,'(i12)') info
         call bee_error('diag_general', 'ZGEEV failed, info = '//adjustl(cinfo))
      end if
      idx = [(i, i = 1, n)]
      do i = 2, n                      ! insertion sort on Re(w)
         t = idx(i); j = i - 1
         do while (j >= 1)
            if (real(w(idx(j))) <= real(w(t))) exit
            idx(j+1) = idx(j); j = j - 1
         end do
         idx(j+1) = t
      end do
      evr = real(w(idx)); evi = aimag(w(idx)); vr = vtmp(:, idx)
   end subroutine diag_general

   !> 'vectors': lines "k lambda (re,im)" = X(k, lambda), the amplitude of
   !> pair k in state lambda, normalised as sum_k |X(k,lambda)|^2 = 1.
   subroutine write_eigenvectors(a)
      complex(dp), intent(in) :: a(:,:)
      integer :: u, i, j
      u = open_new('vectors')
      do i = 1, size(a,1)
         do j = 1, size(a,2)
            write(u,'(2i8,1x,"(",es24.15e3,",",es24.15e3,")")') &
                 i, j, real(a(i,j)), aimag(a(i,j))
         end do
      end do
      close(u)
   end subroutine write_eigenvectors

   !> Model absorption and emission spectra (eV):
   !>   A(w) = sum_l d_l L(w - E_l)
   !>   P(w) = emission_scale * 4 pi |w^4 A(w) / (exp((w - E_1)/T) - 1)|
   !> (P = 0 below E_1). d_l: 'oscillator'; L: 'lineshape'.
   subroutine write_spectra(ev, x, wk)
      real(dp),    intent(in) :: ev(:), wk(:)
      complex(dp), intent(in) :: x(:,:)
      real(dp), allocatable :: d(:)
      real(dp) :: omega, ax, bx, arg
      integer  :: n, l, i, ua, ue
      n = size(ev)
      allocate(d(n))
      do l = 1, n
         select case (oscillator)
         case ('legacy')       ! original BEE: row l of the eigenvector matrix
            d(l) = sum(abs(x(l,:))**2*wk)
         case ('weighted')
            d(l) = sum(abs(x(:,l))**2*wk)
         case ('coherent')
            d(l) = abs(sum(sqrt(wk)*x(:,l)))**2/sum(wk)
         case default
            d(l) = 1.0_dp
         end select
      end do
      ua = open_new('absorption_0')
      ue = open_new('emission_0')
      do i = 0, n_omega - 1
         omega = omega_min + omega_step*i
         if (lineshape == 'legacy') then
            ax = sum(d/((omega - ev)**2 + gamma2))
         else
            ax = sum(d*(broadening/pi)/((omega - ev)**2 + broadening**2))
         end if
         write(ua,'(2es20.10e3)') omega, ax
         bx  = 0.0_dp
         arg = (omega - ev(1))/temperature_em
         if (omega > ev(1) .and. arg < 700.0_dp) &
            bx = 4.0_dp*pi*abs(omega**4*ax/(exp(arg) - 1.0_dp))
         write(ue,'(2es20.10e3)') omega, emission_scale*bx
      end do
      close(ue); close(ua)
   end subroutine write_spectra

end module bee_casida
