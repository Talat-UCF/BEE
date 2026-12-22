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
!>
!> Several bands (pair_file set; written by the kernel run, n_val, n_cond):
!> the basis is the list of pairs p = (k, v, c) of pair_file, with
!>   E(p) = eps_c(k) - eps_v(k) + scissor     exciton
!>        = eps_c(k) + scissor + E_exc        trion
!> from band_energy_file (eV, one line per k-point, all bands), w(p) =
!> w(k), and E(k_ref) = E of the pair (k_ref, iv, ic).
!> write_epsilon (exciton): with Y_S the eigenvectors (sum_p |Y_S|^2 = 1),
!>   t_S = sum_p Y_S(p) sqrt(w(p)) <v k|r_j|c k>   (dipole_file, bohr)
!>   eps_j(w) = 1 - (4 pi/V) sum_S |t_S|^2 [1/(w - E_S + i d) - 1/(w + E_S + i d)]
!> (V cell volume, d = broadening; QE weights sum to 2, so both spins are
!> included). epsilon_ip_0 is the same with Y_S = 1 on one pair (no kernel).
!>
!> Frequency-dependent f_xc in pole form (exciton, pole_file written by the
!> kernel run with kernels = '... poles'): K(omega) = K + s sum_n g_n g_n^H
!> /(omega - wbar_n), s = kernel_scale/epsilon. With y_n = sqrt(s) g_n^H
!> D^(1/2) A/(omega - wbar_n) the Casida equation becomes the linear
!> Hermitian problem
!>   [ E + D^(1/2) K D^(1/2)    sqrt(s) D^(1/2) g ] [A]         [A]
!>   [ sqrt(s) g^H D^(1/2)      diag(wbar)        ] [y] = omega [y]
!> (one extra row per pole). Eq0 lists all its states; the oscillator
!> strengths and epsilon use the pair part A (|A|^2 + |y|^2 = 1).
module bee_casida
   use bee_kinds
   use bee_variables
   use bee_parallel, only: ionode, bee_error
   use bee_io,       only: open_new, open_old, read_kmatrix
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
      real(dp),    allocatable :: e(:), ev_e(:), wk(:), ev(:), evi(:), wp(:)
      complex(dp), allocatable :: h(:,:), kt(:,:), kmat(:,:), x(:,:), gp(:,:)
      real(dp),    allocatable :: wbar(:)
      integer,     allocatable :: pk(:), pv(:), pc(:)
      character(len=16) :: scheme
      real(dp) :: dev, eref, vol
      integer  :: i, u, n, pref, nbh, npole

      allocate(wk(nk))
      call read_weights(weight_file, nk, wk)
      if (any(wk <= 0.0_dp)) call bee_error('run_casida', &
          'all k-point weights must be > 0')
      if (len_trim(pair_file) > 0) then
         ! ---- several bands: pairs (k, v, c) of pair_file
         call read_pairs(with_trion, pk, pv, pc, pref, nbh, vol)
         n = size(pk)
         allocate(e(n))
         call pair_energies(with_trion, pk, pv, pc, e)
         wp = wk(pk)
         if (ionode) write(stdout,'(a,i0,a)') ' pairs: ', n, ' from '// &
            trim(pair_file)//', energies from '//trim(band_energy_file)
      else
         ! ---- one pair per k-point
         n = nk
         pref = ik_ref
         allocate(e(n))
         call read_energies(energy_file, nk, energy_unit, e)
         if (.not. with_trion .and. len_trim(energy_v_file) > 0) then
            allocate(ev_e(nk))
            call read_energies(energy_v_file, nk, energy_unit, ev_e)
            e = e - ev_e
         end if
         e = e + scissor/hartree_ev
         wp = wk
      end if
      eref = e(pref)
      if (with_trion) e = e + exciton_energy/hartree_ev
      allocate(ev(n), evi(n), h(n,n), kt(n,n), kmat(n,n))

      ! ---- total kernel K (without weights)
      kt = zero
      if (len_trim(kernel_file) > 0 .and. kernel_scale /= 0.0_dp) then
         call read_kmatrix(kernel_file, n, kmat)
         kt = kt + (kernel_scale/epsilon)*kmat
      end if
      if (len_trim(corr_file) > 0 .and. x_corr /= 0.0_dp) then
         call read_kmatrix(corr_file, n, kmat)
         kt = kt + x_corr*kmat
      end if
      if (with_trion) then
         call read_kmatrix(w_file, n, kmat)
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
      npole = 0
      if (len_trim(pole_file) > 0) then
         if (scheme /= 'symmetric') call bee_error('run_casida', 'pole_file needs'// &
            ' a Hermitian kernel (|K - K^H|/|K| above herm_tol)')
         call read_poles(n, wbar, gp)
         npole = size(wbar)
         gp = sqrt(kernel_scale/epsilon)*gp
      end if
      if (ionode) then
         write(stdout,'(a,es10.3)') ' |K - K^H| / |K| = ', dev
         write(stdout,'(a)') ' weighting scheme: '//trim(scheme)
         if (npole > 0) write(stdout,'(a,i0,a,f10.4,a,f10.4,a)') ' f_xc poles: ', &
            npole, ' from '//trim(pole_file)//' (', hartree_ev*minval(wbar), ' to', &
            hartree_ev*maxval(wbar), ' eV), extended Casida matrix'
         if (scheme == 'symmetric' .and. dev > herm_tol) write(stdout,'(a)') &
            ' WARNING: K is not Hermitian; its Hermitian part is used.'
         if (scheme == 'legacy') write(stdout,'(a)') ' WARNING: legacy '// &
            'weighting solves a different (wrong) eigenproblem; use it only'// &
            ' to reproduce old results.'
      end if

      allocate(x(n,n))
      evi = 0.0_dp
      select case (scheme)
      case ('legacy')
         h = kt*spread(wp, 1, n)
         call add_diagonal(h, e)
         call diag_hermitian(h, ev)
         x = h
      case ('symmetric')
         h = kt*spread(sqrt(wp), 1, n)*spread(sqrt(wp), 2, n)
         h = 0.5_dp*(h + conjg(transpose(h)))
         call add_diagonal(h, e)
         if (npole > 0) then
            ! extended matrix: one row per pole of f_xc
            deallocate(x, ev)
            allocate(x(n+npole, n+npole), ev(n+npole))
            x = zero
            x(1:n, 1:n) = h
            do i = 1, npole
               x(1:n, n+i) = sqrt(wp)*gp(:,i)
               x(n+i, 1:n) = conjg(x(1:n, n+i))
               x(n+i, n+i) = wbar(i)
            end do
            call diag_hermitian(x, ev)
         else
            call diag_hermitian(h, ev)
            x = h
         end if
      case ('general')
         h = kt*spread(wp, 1, n)
         call add_diagonal(h, e)
         call diag_general(h, ev, evi, x)
         ! X = sqrt(w) A, normalised: sum_k |X(k)|^2 = 1
         do i = 1, n
            x(:,i) = sqrt(wp)*x(:,i)
            x(:,i) = x(:,i)/sqrt(sum(abs(x(:,i))**2))
         end do
         if (ionode .and. maxval(abs(evi)) > 1.0e-10_dp) write(stdout, &
            '(a,es10.3,a)') ' WARNING: complex eigenvalues, max |Im E| =', &
            hartree_ev*maxval(abs(evi)), ' eV (third column of Eq0)'
      end select

      if (.not. ionode) return
      u = open_new('Eq0')
      do i = 1, size(ev)
         if (scheme == 'general') then
            write(u,'(i8,2es26.15e3)') i, hartree_ev*(ev(i) - eref), hartree_ev*evi(i)
         else
            write(u,'(i8,es26.15e3)') i, hartree_ev*(ev(i) - eref)
         end if
      end do
      close(u)
      write(stdout,'(a)') ' lowest states (eV, relative to E(k_ref)):'
      do i = 1, min(size(ev), 10)
         write(stdout,'(i8,f16.8)') i, hartree_ev*(ev(i) - eref)
      end do

      ! spectra and epsilon from the pair part of the eigenvectors
      if (write_vectors) call write_eigenvectors(x)
      if (spectra) call write_spectra(hartree_ev*ev, x(1:n,:), wp)
      if (write_epsilon) call write_eps(ev, x(1:n,:), wp, pk, pv, pc, nbh, vol, e)
   end subroutine run_casida

   !> pole_file (kernel run, kernels = '... poles'): a comment, "npole np",
   !> npole lines "n wbar_n" (Hartree), np x npole lines "p n (re,im)" = g(p,n)
   subroutine read_poles(n, wbar, gp)
      integer,                  intent(in)  :: n
      real(dp),    allocatable, intent(out) :: wbar(:)
      complex(dp), allocatable, intent(out) :: gp(:,:)
      integer :: u, ios, npole, nph, i, j, p, jn
      complex(dp) :: z
      u = open_old(pole_file)
      read(u, *, iostat=ios)
      read(u, *, iostat=ios) npole, nph
      if (ios /= 0 .or. npole < 1) call bee_error('read_poles', 'cannot read the'// &
         ' header of '//trim(pole_file))
      if (nph /= n) call bee_error('read_poles', trim(pole_file)// &
         ' was written for another number of pairs')
      allocate(wbar(npole), gp(n, npole))
      do i = 1, npole
         read(u, *, iostat=ios) j, wbar(i)
         if (ios /= 0 .or. j /= i) call bee_error('read_poles', 'bad pole list in '// &
                                                  trim(pole_file))
      end do
      do i = 1, n*npole
         read(u, *, iostat=ios) p, jn, z
         if (ios /= 0 .or. p < 1 .or. p > n .or. jn < 1 .or. jn > npole) &
            call bee_error('read_poles', trim(pole_file)//' is incomplete')
         gp(p, jn) = z
      end do
      close(u)
   end subroutine read_poles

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

   !> Read pair_file (written by the kernel run): the pairs (k, v, c), the
   !> index of the pair (k_ref, iv, ic), nbnd_file and the cell volume.
   subroutine read_pairs(with_trion, pk, pv, pc, pref, nbh, vol)
      logical,              intent(in)  :: with_trion
      integer, allocatable, intent(out) :: pk(:), pv(:), pc(:)
      integer,              intent(out) :: pref, nbh
      real(dp),             intent(out) :: vol
      character(len=16) :: ptype
      integer :: u, ios, np, nkh, nvh, nch, ivh, ich, p, i
      u = open_old(pair_file)
      read(u, *, iostat=ios)
      read(u, *, iostat=ios) np, nkh, nvh, nch, ivh, ich, nbh, vol, ptype
      if (ios /= 0) call bee_error('read_pairs', 'cannot read the header of '// &
                                   trim(pair_file))
      if (nkh /= nk) call bee_error('read_pairs', trim(pair_file)// &
                                    ' was written for another nk')
      if (with_trion .neqv. (trim(ptype) == 'trion')) call bee_error('read_pairs', &
         trim(pair_file)//' holds '//trim(ptype)//' pairs: run the kernel'// &
         ' step with the pair_type of this calculation')
      allocate(pk(np), pv(np), pc(np))
      do i = 1, np
         read(u, *, iostat=ios) p, pk(i), pv(i), pc(i)
         if (ios /= 0 .or. p /= i) call bee_error('read_pairs', &
            'bad pair list in '//trim(pair_file))
      end do
      close(u)
      pref = 0
      do i = 1, np
         if (pk(i) == ik_ref .and. pv(i) == ivh .and. pc(i) == ich) pref = i
      end do
      if (pref == 0) call bee_error('read_pairs', 'the pair (ik_ref, iv, ic)'// &
                                    ' is not in '//trim(pair_file))
   end subroutine read_pairs

   !> E(p) in Hartree from band_energy_file (eV, one line per k-point,
   !> all bands): eps_c - eps_v + scissor (exciton) or eps_c + scissor
   !> (trion; the hole is the fixed state (iv, k_ref)).
   subroutine pair_energies(with_trion, pk, pv, pc, e)
      logical,  intent(in)  :: with_trion
      integer,  intent(in)  :: pk(:), pv(:), pc(:)
      real(dp), intent(out) :: e(:)
      real(dp), allocatable :: eb(:,:)
      character(len=10000) :: line
      integer :: u, ios, nb, ik, i
      u = open_old(band_energy_file)
      read(u, '(a)', iostat=ios) line
      nb = 0
      do                                    ! count the numbers on line 1
         read(line, *, iostat=ios) (e(1), i = 1, nb + 1)
         if (ios /= 0) exit
         nb = nb + 1
         if (nb > 2000) exit
      end do
      if (nb < maxval(pc)) call bee_error('pair_energies', trim(band_energy_file)// &
         ' has fewer bands than the pairs need')
      rewind(u)
      allocate(eb(nb, nk))
      do ik = 1, nk
         read(u, *, iostat=ios) eb(:,ik)
         if (ios /= 0) call bee_error('pair_energies', trim(band_energy_file)// &
                                      ' has fewer than nk lines')
      end do
      close(u)
      do i = 1, size(pk)
         if (with_trion) then
            e(i) = eb(pc(i), pk(i)) + scissor
         else
            e(i) = eb(pc(i), pk(i)) - eb(pv(i), pk(i)) + scissor
         end if
      end do
      e = e/hartree_ev
   end subroutine pair_energies

   !> epsilon_0 and epsilon_ip_0: omega (eV), Im eps_x, Im eps_y, Im eps_z,
   !> Re eps_x, Re eps_y, Re eps_z (formula at the top of this module).
   subroutine write_eps(ev, x, wp, pk, pv, pc, nbh, vol, ep)
      real(dp),    intent(in) :: ev(:), wp(:), vol, ep(:)
      complex(dp), intent(in) :: x(:,:)
      integer,     intent(in) :: pk(:), pv(:), pc(:), nbh
      complex(dp), allocatable :: dk(:,:,:), d(:,:), t(:,:)
      real(dp),    allocatable :: f(:,:), fip(:,:)
      complex(dp) :: z
      integer :: u, ios, ik, n1b, m1b, j, p, n
      if (.not. ionode) return
      n = size(pk)
      ! <v k|r|c k> for every pair; file: for k, n, m, j one "(re,im)" line
      allocate(dk(3, nbh, nbh), d(3, n))
      u = open_old(dipole_file)
      p = 1
      do ik = 1, nk
         do n1b = 1, nbh
            do m1b = 1, nbh
               do j = 1, 3
                  read(u, *, iostat=ios) z
                  if (ios /= 0) call bee_error('write_eps', trim(dipole_file)// &
                     ' is shorter than nk x nbnd_file^2 x 3 lines')
                  dk(j, m1b, n1b) = z
               end do
            end do
         end do
         do while (p <= n)
            if (pk(p) /= ik) exit
            d(:,p) = dk(:, pc(p), pv(p))
            p = p + 1
         end do
      end do
      close(u)
      if (p <= n) call bee_error('write_eps', 'pairs of '//trim(pair_file)// &
                                 ' are not in k order')
      ! oscillator strengths |t_S,j|^2 with and without the kernel
      do p = 1, n
         d(:,p) = sqrt(wp(p))*d(:,p)
      end do
      t = matmul(d, x)
      f = abs(t)**2
      fip = abs(d)**2
      call eps_file('epsilon_0', ev, f)
      call eps_file('epsilon_ip_0', ep, fip)
      write(stdout,'(a,f14.4,a)') ' written epsilon_0 and epsilon_ip_0 '// &
         '(cell volume', vol, ' bohr^3)'
   contains
      subroutine eps_file(fname, es, fs)
         character(len=*), intent(in) :: fname
         real(dp),         intent(in) :: es(:), fs(:,:)
         real(dp) :: w, dl, im(3), re(3), a, b
         integer  :: uo, i, s, jj
         dl = broadening/hartree_ev
         uo = open_new(fname)
         write(uo,'(a)') '# omega (eV)   Im eps_x   Im eps_y   Im eps_z'// &
                         '   Re eps_x   Re eps_y   Re eps_z'
         do i = 0, n_omega - 1
            w = (omega_min + omega_step*i)/hartree_ev
            im = 0.0_dp; re = 1.0_dp
            do s = 1, size(es)
               a = es(s) - w; b = es(s) + w
               do jj = 1, 3
                  im(jj) = im(jj) + (4.0_dp*pi/vol)*fs(jj,s)* &
                           (dl/(a**2 + dl**2) - dl/(b**2 + dl**2))
                  re(jj) = re(jj) + (4.0_dp*pi/vol)*fs(jj,s)* &
                           (a/(a**2 + dl**2) + b/(b**2 + dl**2))
               end do
            end do
            write(uo,'(7es18.8e3)') hartree_ev*w, im, re
         end do
         close(uo)
      end subroutine eps_file
   end subroutine write_eps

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
