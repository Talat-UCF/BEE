!> calculation = 'exciton' or 'trion'  (static properties)
!>
!> Builds and diagonalises the effective two-particle Hamiltonian
!>   H(k,q) = E(k) delta_kq + kernel_scale/epsilon  F(k,q) w(q)
!>                         + x_corr                F_c(k,q) w(q)
!>          [ + ee_spin_factor/epsilon_ee          W(k,q) w(q) ]  trions
!> on the k-point mesh, with the hole fixed at k_ref (Tamm-Dancoff form of
!> the Casida equation). Eigenvalues are written relative to E(k_ref):
!> negative values are bound states (binding energies, eV).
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
   end interface

contains

   subroutine run_casida(with_trion)
      logical, intent(in) :: with_trion
      real(dp),    allocatable :: e(:), wk(:), ev(:)
      complex(dp), allocatable :: h(:,:), kmat(:,:)
      integer :: i, u

      allocate(e(nk), wk(nk), ev(nk), h(nk,nk), kmat(nk,nk))
      call read_energies(energy_file, nk, energy_unit, e)
      call read_weights(weight_file, nk, wk)

      h = zero
      do i = 1, nk
         h(i,i) = e(i)
      end do

      if (len_trim(kernel_file) > 0 .and. kernel_scale /= 0.0_dp) then
         call read_kmatrix(kernel_file, nk, kmat)
         call add_weighted(h, kmat, kernel_scale/epsilon, wk)
      end if
      if (len_trim(corr_file) > 0 .and. x_corr /= 0.0_dp) then
         call read_kmatrix(corr_file, nk, kmat)
         call add_weighted(h, kmat, x_corr, wk)
      end if
      if (with_trion) then
         call read_kmatrix(w_file, nk, kmat)
         call add_weighted(h, kmat, ee_spin_factor/epsilon_ee, wk)
      end if
      deallocate(kmat)

      call diagonalize(h, ev)          ! h now holds the eigenvectors

      if (.not. ionode) return
      u = open_new('Eq0')
      do i = 1, nk
         write(u,'(i8,es26.15e3)') i, hartree_ev*(ev(i) - e(ik_ref))
      end do
      close(u)
      write(stdout,'(a)') ' lowest states (eV, relative to E(k_ref)):'
      do i = 1, min(nk, 10)
         write(stdout,'(i8,f16.8)') i, hartree_ev*(ev(i) - e(ik_ref))
      end do

      if (write_vectors) call write_eigenvectors(h)
      if (spectra) call write_spectra(hartree_ev*ev, h, wk)
   end subroutine run_casida

   !> h += scale * K * weights ('column' or 'symmetric' scheme).
   subroutine add_weighted(h, kmat, scale, wk)
      complex(dp), intent(inout) :: h(:,:)
      complex(dp), intent(in)    :: kmat(:,:)
      real(dp),    intent(in)    :: scale, wk(:)
      integer :: i, j
      do j = 1, size(h,2)
         do i = 1, size(h,1)
            if (weighting == 'symmetric') then
               h(i,j) = h(i,j) + scale*kmat(i,j)*sqrt(wk(i)*wk(j))
            else
               h(i,j) = h(i,j) + scale*kmat(i,j)*wk(j)
            end if
         end do
      end do
   end subroutine add_weighted

   !> LAPACK ZHEEV (upper triangle), eigenvalues ascending.
   subroutine diagonalize(h, ev)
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
         call bee_error('diagonalize', 'ZHEEV failed, info = '//adjustl(cinfo))
      end if
   end subroutine diagonalize

   !> 'vectors': lines "k lambda (re,im)" = component k of eigenvector lambda.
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
   !>   A(w) = sum_l d_l / ((w - E_l)^2 + gamma2)
   !>   P(w) = emission_scale * 4 pi |w^4 A(w) / (exp((w - E_1)/T) - 1)|
   !> (P = 0 below E_1). d_l is the oscillator strength ('oscillator').
   subroutine write_spectra(ev, a, wk)
      real(dp),    intent(in) :: ev(:), wk(:)
      complex(dp), intent(in) :: a(:,:)
      real(dp), allocatable :: d(:)
      real(dp) :: omega, ax, bx, arg
      integer  :: n, l, i, ua, ue
      n = size(ev)
      allocate(d(n))
      do l = 1, n
         if (oscillator == 'legacy') then
            ! original BEE: row l of the eigenvector matrix, weights by column
            d(l) = sum((real(a(l,:))**2 + aimag(a(l,:))**2)*wk)
         else
            d(l) = sum((real(a(:,l))**2 + aimag(a(:,l))**2)*wk)
         end if
      end do
      ua = open_new('absorption_0')
      ue = open_new('emission_0')
      do i = 0, n_omega - 1
         omega = omega_min + omega_step*i
         ax = sum(d/((omega - ev)**2 + gamma2))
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
