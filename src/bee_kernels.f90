!> calculation = 'kernel'
!> Builds the k-space kernel matrices used by the Casida solver (and the
!> interaction tensor G used by TDDFT) from the QE wavefunctions on a
!> real-space grid:
!>
!>  local kernels (f(r) delta(r-r')):  local, LDA, GEA, PW91, PBE, corr
!>     F(k,q) = dV sum_r B*(r,k) f(r) B(r,q)
!>  non-local kernels g(r,r')/|r-r'|:  LR, Slater
!>     F(k,q) = dV^2 sum_{r/=r'} B*(r,k) g(r,r')/|r-r'| B(r',q)
!>              + c_self g(r,r) sum_r B*(r,k) B(r,q)
!>       LR    : g = -alpha_lr/(4 pi)            (f(q) = -alpha_lr/q^2)
!>       Slater: g = -n_nl(r,r')/(2 n(r) n(r'))  (PGG, xc_form='standard')
!>               g = -2 n_nl(r,r')/(n(r) n(r'))  (xc_form = 'legacy')
!>  electron-electron (trion) term:    W
!>     W(k,q) = dV sum_r psi_c*(r,k) V_ref(r) psi_c(r,q)
!>  TDDFT interaction tensor:          G
!>     G(l,m,a,b,k,p) = dV sum_r psi*_lk(r) psi_mk(r) psi_ap(r) psi*_bp(r)
!>  plane-wave kernels (exciton pairs, q -> 0; fxcg_file):  fxcG, vbar
!>     F(p,q) = (1/V) sum_GG' rho_p(G) f*(G,G') rho*_q(G')  (the kernel in
!>     BEE's pair basis conj(psi_v) psi_c, whose densities are rho*_p)
!>     rho_p(G) = <c k|exp(iG.r)|v k>  (G = 0: i q0 . <c k|r|v k>, dipole_file)
!>       fxcG: f = f_xc(G,G') of a Yambo run (e.g. the static kernel whose
!>             Casida matrix is the W part of the BSE)
!>       vbar: f = 4 pi/|q+G|^2 delta_GG', G /= 0 (exchange; |q+G| from
!>             the same file, so a Coulomb cutoff of that run is kept)
!>  pole couplings of a frequency-dependent f_xc (fxcg_file written by
!>  tools/poles_to_bee.py: f = f_bg + sum_n w_n w_n^H/(omega - wbar_n)):  poles
!>     g(p,n) = V^(-1/2) sum_G rho_p(G) conj(w_n(G)), so that the kernel is
!>     F_fxcG + sum_n g_n g_n^H/(omega - wbar_n)  (file <prefix>poles.dat,
!>     read by the exciton run through pole_file)
!>
!> Pair amplitude B(r,p) = psi_{c,k}(r) psi*_{v,k_ref}(r) for
!> pair_type = 'trion' (hole fixed at k_ref) and psi_{c,k} psi*_{v,k}
!> for pair_type = 'exciton' (vertical pairs). The pairs p = (k, v, c)
!> run over the valence bands v = iv-n_val+1..iv and the conduction bands
!> c = ic..ic+n_cond-1 (n_val = n_cond = 1: one pair per k-point, p = k), in the
!> order of pair_index; they are listed in pair_file. c_self =
!> 2 pi (3/4pi)^(2/3) dV^(5/3) is the integral of 1/r over a sphere of
!> volume dV. The products over the grid use BLAS (ZGEMM, DGEMM).
module bee_kernels
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io, only: write_kmatrix, to_lower, open_new, open_old
   use bee_qe
   use bee_xc, only: xc_kernel
   use bee_density, only: density_from_psi, density_derivatives, &
                          density_nonlocal
   implicit none
   private
   public :: run_kernels

   integer, parameter :: nknown = 13
   character(len=*), parameter :: known(nknown) = [character(len=8) :: &
        'local', 'lda', 'gea', 'pw91', 'pbe', 'corr', 'lr', 'slater', 'w', 'g', &
        'fxcg', 'vbar', 'poles']
   character(len=*), parameter :: suffix(8) = [character(len=8) :: &
        'localx', 'LDAx', 'GEAx', 'PW91x', 'PBEx', 'corr', 'LR', 'Slater']
   integer, parameter :: nblk = 64   !< grid rows per DGEMM in nonlocal_kernel

   interface
      subroutine zgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
         import :: dp
         character, intent(in) :: ta, tb
         integer, intent(in) :: m, n, k, lda, ldb, ldc
         complex(dp), intent(in) :: alpha, beta, a(lda,*), b(ldb,*)
         complex(dp), intent(inout) :: c(ldc,*)
      end subroutine zgemm
      subroutine dgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
         import :: dp
         character, intent(in) :: ta, tb
         integer, intent(in) :: m, n, k, lda, ldb, ldc
         real(dp), intent(in) :: alpha, beta, a(lda,*), b(ldb,*)
         real(dp), intent(inout) :: c(ldc,*)
      end subroutine dgemm
   end interface

contains

   subroutine run_kernels()
      type(qe_grid) :: g
      logical :: want(nknown)
      complex(dp), allocatable :: psib(:,:,:), psi_occ(:,:,:), b(:,:), f(:,:)
      complex(dp), allocatable :: pc(:,:)
      real(dp),    allocatable :: rho(:), grad(:), lap(:), rho_nl(:,:), wk(:)
      real(dp),    allocatable :: nl_all(:,:)
      integer,     allocatable :: shifts(:,:)
      real(dp) :: c_self, g_onsite
      integer  :: k, i, r0, r1, np, jv, jc, p
      logical  :: need_pairs

      call parse_kernel_list(kernels, want)
      need_pairs = any(want(1:9)) .or. any(want(11:13))
      if (need_pairs) call require_bands(want(9))
      if (any(want(11:13)) .and. pair_type /= 'exciton') call bee_error( &
         'run_kernels', 'kernels fxcG, vbar and poles need pair_type = ''exciton''')

      call grid_setup(n1, n2, n3, a1, a2, a3, g)
      if (ionode) then
         write(stdout,'(a,f14.6,a,i10,a,es12.4)') &
            ' cell volume (bohr^3) =', g%volume, '   grid points =', g%nr, &
            '   dV =', g%dv
         write(stdout,'(a)') ' pair type: '//trim(pair_type)// &
            '   xc_form: '//trim(xc_form)
      end if
      c_self = 2.0_dp*pi*(3.0_dp/(4.0_dp*pi))**(2.0_dp/3.0_dp) &
               * g%dv**(5.0_dp/3.0_dp)

      np = nk*n_val*n_cond
      if (need_pairs) then
         ! psib(:,jv,k)    = valence band iv-n_val+jv        (jv = 1..n_val)
         ! psib(:,n_val+jc,k) = conduction band ic+jc-1      (jc = 1..n_cond)
         allocate(psib(g%nr, n_val+n_cond, nk))
         call read_psi_bands(psi_file, g, nk, nbnd_file, &
                             [(iv-n_val+i, i = 1, n_val), (ic+i-1, i = 1, n_cond)], psib)
         allocate(b(g%nr, np), f(np, np))
         do k = 1, nk
            do jv = 1, n_val
               do jc = 1, n_cond
                  p = pair_index(k, jv, jc)
                  if (pair_type == 'trion') then
                     b(:,p) = psib(:,n_val+jc,k)*conjg(psib(:,jv,ik_ref))
                  else
                     b(:,p) = psib(:,n_val+jc,k)*conjg(psib(:,jv,k))
                  end if
               end do
            end do
         end do
         if (.not. want(9)) deallocate(psib)     ! W needs the bands later
         call write_pairs(g)
         if (ionode) write(stdout,'(a,i0,a,i0,a,i0,a,i0,a)') ' pairs: ', np, &
            ' (', nk, ' k-points x ', n_val, ' valence x ', n_cond, &
            ' conduction bands), listed in '//trim(pair_file)
      end if

      ! ------------------------------------------------ density (if needed)
      if (any(want(2:6)) .or. want(8)) then
         allocate(rho(g%nr), grad(g%nr), lap(g%nr))
         if (density_source == 'psi') then
            allocate(wk(nk), psi_occ(g%nr, n_occ, nk))
            call read_weights(weight_file, nk, wk)
            call read_psi_bands(psi_file, g, nk, nbnd_file, &
                                [(i, i = 1, n_occ)], psi_occ)
            call density_from_psi(g, psi_occ, wk, rho)
            call density_derivatives(g, rho, grad, lap)
            if (ionode) write(stdout,'(a,f12.6)') &
               ' density from psi_file, electrons in cell =', g%dv*sum(rho)
         else
            call read_density(density_file, g, rho, grad, lap)
         end if
      end if
      ! n_nl(r',r): each rank keeps only the columns r of its own rows in
      ! nonlocal_kernel (same para_range)
      if (want(8)) then
         call para_range(1, g%nr, r0, r1)
         allocate(rho_nl(g%nr, r0:r1))
         if (density_source == 'psi') then
            call density_nonlocal(g, n_occ, nk, psi_occ, wk, r0, r1, rho_nl)
         else
            allocate(nl_all(g%nr, g%nr))
            call read_density_nonloc(density_nonloc_file, g, nl_all)
            rho_nl = nl_all(:, r0:r1)
            deallocate(nl_all)
         end if
      end if
      if (allocated(psi_occ)) deallocate(psi_occ)

      ! ---------------------------------------------------- local kernels
      do k = 1, 6
         if (.not. want(k)) cycle
         if (k == 1) then
            call local_kernel(g, np, b, spread(xc_kernel('local', xc_form, &
                 1.0_dp, 0.0_dp, 0.0_dp, n_min), 1, g%nr), f)
         else
            call local_kernel(g, np, b, xc_kernel(trim(known(k)), xc_form, rho, &
                 grad, lap, n_min), f)
         end if
         call write_kernel(suffix(k), f)
      end do

      ! ------------------------------------------------ non-local kernels
      call image_list(shifts)
      if (want(7)) then
         call nonlocal_kernel(g, np, b, 'lr', shifts, f)
         f = f - (alpha_lr/(4.0_dp*pi))*c_self*pair_overlap(g, np, b)
         call write_kernel(suffix(7), f)
      end if
      if (want(8)) then
         if (ionode .and. size(shifts,2) > 1) write(stdout,'(a)') &
            ' note: the Slater kernel uses the home cell only (n(r,r'') is'// &
            ' known there)'
         call nonlocal_kernel(g, np, b, 'slater', reshape([0,0,0], [3,1]), f, &
                              rho, rho_nl)
         g_onsite = -0.5_dp
         if (xc_form == 'legacy') g_onsite = -2.0_dp
         f = f + g_onsite*c_self*pair_overlap(g, np, b)
         call write_kernel(suffix(8), f)
      end if

      ! ------------------------------------- plane-wave kernels (q -> 0)
      if (any(want(11:13))) call gspace_kernels(g, np, b, want(11), want(12), &
                                                want(13), f)

      ! --------------------------------------------- electron-electron W
      if (want(9)) then
         ! electron states (c, k) in pair order (n_val = 1): column (k-1)*n_cond + jc
         allocate(pc(g%nr, nk*n_cond))
         pc = reshape(psib(:, n_val+1:n_val+n_cond, :), [g%nr, nk*n_cond])
         call ee_kernel(g, nk*n_cond, pc, psib(:,n_val+1,ik_ref), c_self, f)
         call write_kmatrix(w_output_file, f)
         if (ionode) write(stdout,'(a)') ' written '//trim(w_output_file)
      end if

      ! ------------------------------------------ TDDFT interaction G
      if (want(10)) call g_tensor(g)
   end subroutine run_kernels

   subroutine require_bands(with_w)
      logical, intent(in) :: with_w
      if (iv <= 0 .or. ic <= 0) call bee_error('run_kernels', &
         '&kernel iv and ic must be > 0 for the pair kernels and W')
      if (n_val < 1 .or. n_cond < 1) call bee_error('run_kernels', &
         '&kernel n_val and n_cond must be >= 1')
      if (iv - n_val + 1 < 1) call bee_error('run_kernels', 'iv - n_val + 1 < 1')
      if (nbnd_file < max(iv, ic + n_cond - 1)) call bee_error('run_kernels', &
         'nbnd_file < max(iv, ic + n_cond - 1)')
      if (pair_type == 'trion' .and. n_val /= 1) call bee_error('run_kernels', &
         'trion pairs have one hole state (iv, k_ref): use n_val = 1')
      if (with_w .and. n_val /= 1) call bee_error('run_kernels', &
         'kernel W needs n_val = 1')
   end subroutine require_bands

   !> Pair p = (k, jv, jc): valence band iv-n_val+jv, conduction band ic+jc-1
   !> at k-point k (trions: hole (iv, k_ref)). n_val = n_cond = 1 gives p = k.
   pure integer function pair_index(k, jv, jc)
      integer, intent(in) :: k, jv, jc
      pair_index = ((k - 1)*n_val + jv - 1)*n_cond + jc
   end function pair_index

   !> pair_file: a comment, the line "np nk n_val n_cond iv ic nbnd_file volume
   !> pair_type" (volume in bohr^3), then one line "p k v c" per pair
   !> (band numbers as in psi_file). Read by the exciton/trion step.
   subroutine write_pairs(g)
      type(qe_grid), intent(in) :: g
      integer :: u, k, jv, jc
      if (.not. ionode) return
      u = open_new(pair_file)
      write(u,'(a)') '# BEE pairs: np nk n_val n_cond iv ic nbnd_file volume(bohr^3)'// &
                     ' pair_type, then lines "p k v c"'
      write(u,'(7i8,es24.15e3,1x,a)') nk*n_val*n_cond, nk, n_val, n_cond, iv, ic, nbnd_file, &
                                      g%volume, trim(pair_type)
      do k = 1, nk
         do jv = 1, n_val
            do jc = 1, n_cond
               write(u,'(4i8)') pair_index(k, jv, jc), k, iv - n_val + jv, ic + jc - 1
            end do
         end do
      end do
      close(u)
   end subroutine write_pairs

   subroutine write_kernel(suf, f)
      character(len=*), intent(in) :: suf
      complex(dp),      intent(in) :: f(:,:)
      call write_kmatrix(trim(kernel_prefix)//trim(suf)//'.dat', f)
      if (ionode) write(stdout,'(a)') ' written '// &
         trim(kernel_prefix)//trim(suf)//'.dat'
   end subroutine write_kernel

   !> Lattice shifts R (units of a1, a2, a3) summed in the non-local
   !> kernels: only R = 0 unless image_shells is set.
   subroutine image_list(shifts)
      integer, allocatable, intent(out) :: shifts(:,:)
      integer :: i, j, k, n
      n = product(2*image_shells + 1)
      allocate(shifts(3, n))
      n = 0
      do i = -image_shells(1), image_shells(1)
         do j = -image_shells(2), image_shells(2)
            do k = -image_shells(3), image_shells(3)
               n = n + 1
               shifts(:,n) = [i, j, k]
            end do
         end do
      end do
   end subroutine image_list

   !> Turn the user list (e.g. 'LR Slater W') into flags.
   subroutine parse_kernel_list(list, want)
      character(len=*), intent(in)  :: list
      logical,          intent(out) :: want(nknown)
      character(len=len(list)) :: s
      integer :: i0, i1, k
      logical :: found
      want = .false.
      s = to_lower(list)
      do k = 1, len(s)
         if (s(k:k) == ',') s(k:k) = ' '
      end do
      i0 = 1
      do
         do while (i0 <= len(s))
            if (s(i0:i0) /= ' ') exit
            i0 = i0 + 1
         end do
         if (i0 > len(s)) exit
         i1 = index(s(i0:), ' ') + i0 - 2
         if (i1 < i0) i1 = len(s)
         found = .false.
         do k = 1, nknown
            if (s(i0:i1) == trim(known(k))) then
               want(k) = .true.; found = .true.
            end if
         end do
         if (.not. found) call bee_error('parse_kernel_list', &
            'unknown kernel "'//s(i0:i1)//'"; use local LDA GEA PW91 PBE '// &
            'corr LR Slater W G fxcG vbar poles')
         i0 = i1 + 1
      end do
      if (.not. any(want)) call bee_error('parse_kernel_list', &
                                          '&kernel kernels is empty')
      if (want(10) .and. (g_bands(1) < 1 .or. g_bands(2) < g_bands(1))) &
         call bee_error('parse_kernel_list', 'kernel G needs g_bands = lo, hi')
   end subroutine parse_kernel_list

   !> F(p,q) = dV sum_r conj(B(r,p)) fr(r) B(r,q)   (r split over ranks)
   subroutine local_kernel(g, n, b, fr, f)
      type(qe_grid), intent(in)  :: g
      integer,       intent(in)  :: n
      complex(dp),   intent(in)  :: b(g%nr, n)
      real(dp),      intent(in)  :: fr(g%nr)
      complex(dp),   intent(out) :: f(n, n)
      integer :: r0, r1, k
      complex(dp), allocatable :: fb(:,:)
      call para_range(1, g%nr, r0, r1)
      f = zero
      if (r1 >= r0) then
         allocate(fb(r0:r1, n))
         do k = 1, n
            fb(:,k) = fr(r0:r1)*b(r0:r1,k)
         end do
         call zgemm('C', 'N', n, n, r1-r0+1, cmplx(g%dv, 0.0_dp, dp), &
                    b(r0,1), g%nr, fb, r1-r0+1, zero, f, n)
      end if
      call para_sum(f)
   end subroutine local_kernel

   !> sum_r conj(B(r,p)) B(r,q)
   function pair_overlap(g, n, b) result(s)
      type(qe_grid), intent(in) :: g
      integer,       intent(in) :: n
      complex(dp),   intent(in) :: b(g%nr, n)
      complex(dp) :: s(n, n)
      integer :: r0, r1
      call para_range(1, g%nr, r0, r1)
      s = zero
      if (r1 >= r0) call zgemm('C', 'N', n, n, r1-r0+1, (1.0_dp, 0.0_dp), &
                               b(r0,1), g%nr, b(r0,1), g%nr, zero, s, n)
      call para_sum(s)
   end function pair_overlap

   !> Off-diagonal part of a non-local kernel, rows r split over ranks:
   !>   K(r,r') = sum_R g(r,r') / |r - r' - R|   (R = 0 excluded at r = r')
   !>   kind = 'lr'    : g = -alpha_lr/(4 pi)
   !>   kind = 'slater': g = -n_nl/(2 n n')  (legacy: -2 n_nl/(n n'))
   !> With minimum_image the nearest image of r' is used instead.
   !> rho_nl holds the columns r0..r1 of n_nl(r',r) of this rank.
   subroutine nonlocal_kernel(g, n, b, kind, shifts, f, rho, rho_nl)
      type(qe_grid),     intent(in)  :: g
      integer,           intent(in)  :: n
      complex(dp),       intent(in)  :: b(g%nr, n)
      character(len=*),  intent(in)  :: kind
      integer,           intent(in)  :: shifts(:,:)
      complex(dp),       intent(out) :: f(n, n)
      real(dp), optional, intent(in) :: rho(:), rho_nl(:,:)
      real(dp),    allocatable :: kr(:,:), br(:,:), bi(:,:), tr(:,:), ti(:,:)
      complex(dp), allocatable :: kb(:,:)
      real(dp) :: gfac, csl
      integer  :: r0, r1, ir, jr, is, i0, i1, m
      csl = -0.5_dp
      if (xc_form == 'legacy') csl = -2.0_dp
      call para_range(1, g%nr, r0, r1)
      f = zero
      if (r1 >= r0) then
         ! K B for nblk rows at a time: real kernel rows times the real and
         ! imaginary parts of B (two DGEMMs)
         allocate(br(g%nr, n), bi(g%nr, n), kr(g%nr, nblk), &
                  tr(nblk, n), ti(nblk, n), kb(r0:r1, n))
         br = real(b); bi = aimag(b)
         do i0 = r0, r1, nblk
            i1 = min(i0 + nblk - 1, r1)
            m  = i1 - i0 + 1
            do ir = i0, i1
               do jr = 1, g%nr
                  if (kind == 'lr') then
                     gfac = -alpha_lr/(4.0_dp*pi)
                  else if (rho(ir) > n_min .and. rho(jr) > n_min) then
                     gfac = csl*rho_nl(jr, ir-r0+1)/(rho(ir)*rho(jr))
                  else
                     gfac = 0.0_dp
                  end if
                  kr(jr, ir-i0+1) = 0.0_dp
                  if (minimum_image) then
                     if (jr /= ir) kr(jr, ir-i0+1) = gfac/grid_distance(g, ir, jr, .true.)
                  else
                     do is = 1, size(shifts,2)
                        if (jr == ir .and. all(shifts(:,is) == 0)) cycle
                        kr(jr, ir-i0+1) = kr(jr, ir-i0+1) &
                           + gfac/grid_image_distance(g, ir, jr, shifts(:,is))
                     end do
                  end if
               end do
            end do
            call dgemm('T', 'N', m, n, g%nr, 1.0_dp, kr, g%nr, br, g%nr, &
                       0.0_dp, tr, nblk)
            call dgemm('T', 'N', m, n, g%nr, 1.0_dp, kr, g%nr, bi, g%nr, &
                       0.0_dp, ti, nblk)
            kb(i0:i1,:) = cmplx(tr(1:m,:), ti(1:m,:), dp)
            if (verbosity > 1) write(stdout,'(a,a,i3,a,i10)') &
               trim(kind), ' rank', rank, ' row', i1
         end do
         call zgemm('C', 'N', n, n, r1-r0+1, cmplx(g%dv**2, 0.0_dp, dp), &
                    b(r0,1), g%nr, kb, r1-r0+1, zero, f, n)
      end if
      call para_sum(f)
   end subroutine nonlocal_kernel

   !> Electron-electron repulsion with a second electron in (ic, k_ref):
   !> V(r) = dV sum_{r'/=r} n_ref(r')/|r-r'| + (c_self/dV) n_ref(r),
   !> W(p,q) = dV sum_r psi_p*(r) V(r) psi_q(r) for the electron states
   !> psi_p = (c, k).  Home cell only (the potential of a periodic extra
   !> charge is not defined).
   subroutine ee_kernel(g, n, psi_c, psi_ref, c_self, w)
      type(qe_grid), intent(in)  :: g
      integer,       intent(in)  :: n
      complex(dp),   intent(in)  :: psi_c(g%nr, n), psi_ref(g%nr)
      real(dp),      intent(in)  :: c_self
      complex(dp),   intent(out) :: w(n, n)
      real(dp), allocatable :: nref(:), v(:)
      integer :: r0, r1, ir, jr
      allocate(nref(g%nr), v(g%nr))
      nref = real(psi_ref)**2 + aimag(psi_ref)**2
      v = 0.0_dp
      call para_range(1, g%nr, r0, r1)
      do ir = r0, r1
         do jr = 1, g%nr
            if (jr /= ir) v(ir) = v(ir) + nref(jr) &
                                 / grid_distance(g, ir, jr, .false.)
         end do
      end do
      call para_sum(v)
      v = g%dv*v + (c_self/g%dv)*nref
      call local_kernel(g, n, psi_c, v, w)
   end subroutine ee_kernel

   !> G(l,m,a,b,k,p) = dV sum_r psi*_lk psi_mk psi_ap psi*_bp, bands of
   !> g_bands, written as lines "k p l m a b (re,im)" (band numbers as in
   !> psi_file). Used by calculation = 'tddft' (g_file).
   subroutine g_tensor(g)
      type(qe_grid), intent(in) :: g
      complex(dp), allocatable :: psi(:,:,:), x(:,:), y(:,:), gm(:,:)
      integer :: nb, l, m, k, p, a, bb, i, j, r0, r1, u
      nb = g_bands(2) - g_bands(1) + 1
      if (nbnd_file < g_bands(2)) call bee_error('g_tensor', 'nbnd_file < g_bands(2)')
      allocate(psi(g%nr, nb, nk))
      call read_psi_bands(psi_file, g, nk, nbnd_file, &
                          [(i, i = g_bands(1), g_bands(2))], psi)
      call para_range(1, g%nr, r0, r1)
      allocate(x(r0:r1, nb*nb*nk), y(r0:r1, nb*nb*nk))
      do k = 1, nk
         do m = 1, nb
            do l = 1, nb
               i = l + nb*(m - 1) + nb*nb*(k - 1)
               x(:,i) = conjg(psi(r0:r1,l,k))*psi(r0:r1,m,k)
               y(:,i) = psi(r0:r1,l,k)*conjg(psi(r0:r1,m,k))
            end do
         end do
      end do
      gm = g%dv*matmul(transpose(x), y)
      call para_sum(gm)
      if (.not. ionode) return
      u = open_new(g_output_file)
      do k = 1, nk
         do p = 1, nk
            do m = 1, nb
               do l = 1, nb
                  do bb = 1, nb
                     do a = 1, nb
                        i = l + nb*(m - 1) + nb*nb*(k - 1)
                        j = a + nb*(bb - 1) + nb*nb*(p - 1)
                        write(u,'(6i6,1x,"(",es24.15e3,",",es24.15e3,")")') &
                           k, p, l + g_bands(1) - 1, m + g_bands(1) - 1, &
                           a + g_bands(1) - 1, bb + g_bands(1) - 1, &
                           real(gm(i,j)), aimag(gm(i,j))
                     end do
                  end do
               end do
            end do
         end do
      end do
      close(u)
      write(stdout,'(a)') ' written '//trim(g_output_file)
   end subroutine g_tensor

   !> Plane-wave kernels at q -> 0 for exciton pairs (top of the module):
   !> fxcG and vbar from fxcg_file (tools/fxc_to_bee.py). rho_p(G) =
   !> dV sum_r conj(B(r,p)) exp(iG.r) on the grid (r split over ranks), and
   !> rho_p(0) = i q0 . <c|r|v> from dipole_file (<v|r|c>, bohr, as written by
   !> 'import'), q0 the optical q of the Yambo run. The columns of F are split
   !> over ranks. Printed: sum_GG' |rho_p(G)| |f(G,G')| |rho_p(G')| over
   !> |F(p,p)|, i.e. how much the terms of F(p,p) cancel (1 = not at all);
   !> a large value makes F sensitive to small differences between these pair
   !> densities and those of the run that produced f.
   !> poles: the section 'POLES001' after the (single, q -> 0) f block of
   !> fxcg_file: npole, wbar(npole) (Hartree), w(ng,npole).
   subroutine gspace_kernels(g, n, b, do_fxc, do_vbar, do_poles, f)
      use iso_fortran_env, only: int32
      type(qe_grid), intent(in)  :: g
      integer,       intent(in)  :: n
      complex(dp),   intent(in)  :: b(g%nr, n)
      logical,       intent(in)  :: do_fxc, do_vbar, do_poles
      complex(dp),   intent(out) :: f(n, n)    !< work: the kernel matrix
      character(len=8) :: tag
      character(len=16) :: cm
      integer(int32) :: ng4, nq4, npole4
      integer(int32), allocatable :: iq4(:), mill(:,:)
      real(dp),    allocatable :: qcrys(:,:), qpg(:,:), wbar(:)
      complex(dp), allocatable :: fm(:,:), y(:,:), e(:,:), d(:,:), wv(:,:)
      real(dp) :: q0(3), ph
      integer  :: u, ios, ng, ig, r0, r1, ir, p, mmax(3)

      open(newunit=u, file=fxcg_file, access='stream', form='unformatted', &
           status='old', action='read', iostat=ios)
      if (ios /= 0) call bee_error('gspace_kernels', 'cannot open fxcg_file '// &
                                   trim(fxcg_file))
      read(u, iostat=ios) tag
      if (ios /= 0 .or. tag /= 'BEEFXC01') call bee_error('gspace_kernels', &
         trim(fxcg_file)//' was not written by tools/fxc_to_bee.py')
      read(u) ng4, nq4
      ng = ng4
      allocate(iq4(nq4), mill(3, ng), qcrys(3, nq4), qpg(ng, nq4))
      read(u) iq4
      read(u) mill
      read(u) q0
      read(u) qcrys
      read(u) qpg
      if (iq4(1) /= 1) call bee_error('gspace_kernels', 'the first q of '// &
         trim(fxcg_file)//' must be iq = 1 (q -> 0): convert with --iq 1')
      allocate(fm(ng, ng))
      if (do_fxc .or. do_poles) then
         read(u, iostat=ios) fm
         if (ios /= 0) call bee_error('gspace_kernels', trim(fxcg_file)// &
                                      ' is shorter than its header says')
      end if
      if (do_poles) then
         if (nq4 /= 1) call bee_error('gspace_kernels', 'kernel poles: '// &
            trim(fxcg_file)//' must hold one q (q -> 0)')
         read(u, iostat=ios) tag
         if (ios /= 0 .or. tag /= 'POLES001') call bee_error('gspace_kernels', &
            'kernel poles: '//trim(fxcg_file)//' has no pole section'// &
            ' (write it with tools/poles_to_bee.py)')
         read(u) npole4
         if (npole4 < 1) call bee_error('gspace_kernels', 'kernel poles: no poles in '// &
                                        trim(fxcg_file))
         allocate(wbar(npole4), wv(ng, npole4))
         read(u, iostat=ios) wbar
         read(u, iostat=ios) wv
         if (ios /= 0) call bee_error('gspace_kernels', trim(fxcg_file)// &
                                      ': the pole section is incomplete')
      end if
      close(u)
      if (any(mill(:,1) /= 0)) call bee_error('gspace_kernels', &
         'the first G of '//trim(fxcg_file)//' is not G = 0')
      if (sum(q0**2) <= 0.0_dp) call bee_error('gspace_kernels', &
         trim(fxcg_file)//' holds no optical q0')
      mmax = maxval(abs(mill), dim=2)
      if (any(2*mmax >= [g%n1, g%n2, g%n3])) then
         write(cm,'(3i5)') 2*mmax + 1
         call bee_error('gspace_kernels', 'the grid n1 n2 n3 is too coarse for'// &
            ' the G vectors of '//trim(fxcg_file)//': use n_i >='//trim(cm))
      end if
      if (ionode) write(stdout,'(a,i0,a,3i4,a,3es12.4,a)') ' plane-wave kernels: ', &
         ng, ' G vectors (max |m| =', mmax, '), q0 =', q0, ' bohr^-1'

      ! ---- rho_p(G) = <c k|exp(iG.r)|v k>
      call para_range(1, g%nr, r0, r1)
      allocate(y(ng, n))
      y = zero
      if (r1 >= r0) then
         allocate(e(r0:r1, ng))
         do ig = 1, ng
            do ir = r0, r1
               ph = 2.0_dp*pi*dot_product(real(mill(:,ig), dp), g%frac(:,ir))
               e(ir, ig) = cmplx(cos(ph), -sin(ph), dp)         ! exp(-iG.r)
            end do
         end do
         call zgemm('T', 'N', ng, n, r1-r0+1, cmplx(g%dv, 0.0_dp, dp), e, &
                    r1-r0+1, b(r0,1), g%nr, zero, y, ng)
         deallocate(e)
      end if
      call para_sum(y)
      y = conjg(y)
      ! ---- G = 0: i q0 . <c|r|v>
      allocate(d(3, n))
      if (ionode) call pair_dipoles(d)
      call para_bcast(d)
      do p = 1, n
         y(1, p) = zi*sum(q0*conjg(d(:,p)))
      end do

      if (do_fxc) call contract('fxcG')
      if (do_poles) call pole_couplings()
      if (do_vbar) then
         fm = zero
         do ig = 2, ng
            fm(ig, ig) = 4.0_dp*pi/qpg(ig, 1)**2
         end do
         call contract('vbar')
      end if

   contains

      !> F = conj((1/V) y^H fm y), columns split over ranks
      subroutine contract(name)
         character(len=*), intent(in) :: name
         complex(dp), allocatable :: t(:,:)
         real(dp),    allocatable :: ay(:,:), at(:,:), af(:,:), fabs(:)
         integer :: c0, c1, nc, q
         real(dp) :: rmax, fd
         allocate(fabs(n))
         f = zero; fabs = 0.0_dp
         call para_range(1, n, c0, c1)
         nc = c1 - c0 + 1
         if (nc > 0) then
            allocate(t(ng, nc), ay(ng, nc), at(ng, nc))
            call zgemm('N', 'N', ng, nc, ng, (1.0_dp, 0.0_dp), fm, ng, y(1,c0), ng, &
                       zero, t, ng)
            call zgemm('C', 'N', n, nc, ng, cmplx(1.0_dp/g%volume, 0.0_dp, dp), y, ng, &
                       t, ng, zero, f(1,c0), n)
            allocate(af(ng, ng))
            af = abs(fm)
            ay = abs(y(:, c0:c1))
            call dgemm('N', 'N', ng, nc, ng, 1.0_dp, af, ng, ay, ng, 0.0_dp, at, ng)
            do q = c0, c1
               fabs(q) = sum(ay(:, q-c0+1)*at(:, q-c0+1))/g%volume
            end do
         end if
         call para_sum(f)
         call para_sum(fabs)
         if (ionode) then
            rmax = 0.0_dp
            do q = 1, n
               fd = abs(f(q,q))
               if (fd > 0.0_dp) rmax = max(rmax, fabs(q)/fd)
            end do
            write(stdout,'(a,es10.3,a,es10.3,a,es10.3)') ' '//name// &
               ': max |F| =', maxval(abs(f)), ' Ha, cancellation sum|terms|/|F(p,p)|:'// &
               ' all pairs', sum(fabs)/max(sum(abs([(f(q,q), q = 1, n)])), tiny(1.0_dp)), &
               ', largest', rmax
         end if
         ! BEE's pair basis is B = conj(psi_v) psi_c (as for the real-space
         ! kernels and the dipoles of epsilon), whose plane-wave densities are
         ! conj(rho_p(G)): the kernel in that basis is conj(y^H fm y)
         f = conjg(f)
         call write_kernel(name, f)
      end subroutine contract

      !> g(p,n) = V^(-1/2) sum_G rho_p(G) conj(w_n(G)), written as
      !> <prefix>poles.dat: a comment, "npole np", npole lines "n wbar_n"
      !> (Hartree), then np x npole lines "p n (re,im)" = g(p,n)
      subroutine pole_couplings()
         complex(dp), allocatable :: gc(:,:)
         integer :: uo, jn
         character(len=len_path) :: fname
         if (.not. ionode) return
         allocate(gc(n, size(wbar)))
         call zgemm('C', 'N', n, size(wbar), ng, cmplx(1.0_dp/sqrt(g%volume), 0.0_dp, dp), &
                    y, ng, wv, ng, zero, gc, n)
         gc = conjg(gc)                     ! pair basis conj(psi_v) psi_c, see contract
         fname = trim(kernel_prefix)//'poles.dat'
         uo = open_new(fname)
         write(uo,'(a)') '# pole couplings g(p,n) of a frequency-dependent f_xc'// &
                         ' (tools/poles_to_bee.py): npole np, wbar_n (Ha), g(p,n)'
         write(uo,'(2i10)') size(wbar), n
         do jn = 1, size(wbar)
            write(uo,'(i8,es26.16e3)') jn, wbar(jn)
         end do
         do p = 1, n
            do jn = 1, size(wbar)
               write(uo,'(2i8,1x,"(",es24.15e3,",",es24.15e3,")")') p, jn, &
                    real(gc(p,jn)), aimag(gc(p,jn))
            end do
         end do
         close(uo)
         write(stdout,'(a,i0,a,f10.4,a,f10.4,a,es10.3,a)') ' poles: ', size(wbar), &
            ' poles from', hartree_ev*minval(wbar), ' to', hartree_ev*maxval(wbar), &
            ' eV, max |g| =', maxval(abs(gc)), ' Ha^(1/2)'
         write(stdout,'(a)') ' written '//trim(fname)
      end subroutine pole_couplings

      !> d(:,p) = <v k|r|c k> (bohr) of pair p from dipole_file: for each k,
      !> n, m (nbnd_file bands) three lines "(re,im)" = <n|r|m>_x,y,z
      subroutine pair_dipoles(d)
         complex(dp), intent(out) :: d(:,:)
         complex(dp), allocatable :: dk(:,:,:)
         complex(dp) :: z
         integer :: ud, k, nb, mb, j, jv, jc
         allocate(dk(3, nbnd_file, nbnd_file))
         ud = open_old(dipole_file)
         do k = 1, nk
            do nb = 1, nbnd_file
               do mb = 1, nbnd_file
                  do j = 1, 3
                     read(ud, *, iostat=ios) z
                     if (ios /= 0) call bee_error('gspace_kernels', trim(dipole_file)// &
                        ' is shorter than nk x nbnd_file^2 x 3 lines')
                     dk(j, mb, nb) = z
                  end do
               end do
            end do
            do jv = 1, n_val
               do jc = 1, n_cond
                  d(:, pair_index(k, jv, jc)) = dk(:, ic+jc-1, iv-n_val+jv)
               end do
            end do
         end do
         close(ud)
      end subroutine pair_dipoles
   end subroutine gspace_kernels

end module bee_kernels
