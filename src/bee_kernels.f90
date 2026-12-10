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
!>
!> Pair amplitude B(r,k) = psi_{ic,k}(r) psi*_{iv,k_ref}(r) for
!> pair_type = 'trion' (hole fixed at k_ref) and psi_{ic,k} psi*_{iv,k}
!> for pair_type = 'exciton' (vertical pairs). c_self = 2 pi (3/4pi)^(2/3)
!> dV^(5/3) is the integral of 1/r over a sphere of volume dV.
module bee_kernels
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io, only: write_kmatrix, to_lower, open_new
   use bee_qe
   use bee_xc, only: xc_kernel
   use bee_density, only: density_from_psi, density_derivatives, &
                          density_nonlocal
   implicit none
   private
   public :: run_kernels

   integer, parameter :: nknown = 10
   character(len=*), parameter :: known(nknown) = [character(len=8) :: &
        'local', 'lda', 'gea', 'pw91', 'pbe', 'corr', 'lr', 'slater', 'w', 'g']
   character(len=*), parameter :: suffix(8) = [character(len=8) :: &
        'localx', 'LDAx', 'GEAx', 'PW91x', 'PBEx', 'corr', 'LR', 'Slater']

contains

   subroutine run_kernels()
      type(qe_grid) :: g
      logical :: want(nknown)
      complex(dp), allocatable :: psi2(:,:,:), psi_occ(:,:,:), b(:,:), f(:,:)
      real(dp),    allocatable :: rho(:), grad(:), lap(:), rho_nl(:,:), wk(:)
      real(dp),    allocatable :: nl_all(:,:)
      integer,     allocatable :: shifts(:,:)
      real(dp) :: c_self, g_onsite
      integer  :: k, i, r0, r1

      call parse_kernel_list(kernels, want)
      if (any(want(1:9))) call require_bands()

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

      if (any(want(1:9))) then
         ! psi2(:,1,k) = valence band iv, psi2(:,2,k) = conduction band ic
         allocate(psi2(g%nr, 2, nk))
         call read_psi_bands(psi_file, g, nk, nbnd_file, [iv, ic], psi2)
         allocate(b(g%nr, nk), f(nk, nk))
         do k = 1, nk
            if (pair_type == 'trion') then
               b(:,k) = psi2(:,2,k)*conjg(psi2(:,1,ik_ref))
            else
               b(:,k) = psi2(:,2,k)*conjg(psi2(:,1,k))
            end if
         end do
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
            call local_kernel(g, b, spread(xc_kernel('local', xc_form, &
                 1.0_dp, 0.0_dp, 0.0_dp, n_min), 1, g%nr), f)
         else
            call local_kernel(g, b, xc_kernel(trim(known(k)), xc_form, rho, &
                 grad, lap, n_min), f)
         end if
         call write_kernel(suffix(k), f)
      end do

      ! ------------------------------------------------ non-local kernels
      call image_list(shifts)
      if (want(7)) then
         call nonlocal_kernel(g, b, 'lr', shifts, f)
         f = f - (alpha_lr/(4.0_dp*pi))*c_self*pair_overlap(g, b)
         call write_kernel(suffix(7), f)
      end if
      if (want(8)) then
         if (ionode .and. size(shifts,2) > 1) write(stdout,'(a)') &
            ' note: the Slater kernel uses the home cell only (n(r,r'') is'// &
            ' known there)'
         call nonlocal_kernel(g, b, 'slater', reshape([0,0,0], [3,1]), f, &
                              rho, rho_nl)
         g_onsite = -0.5_dp
         if (xc_form == 'legacy') g_onsite = -2.0_dp
         f = f + g_onsite*c_self*pair_overlap(g, b)
         call write_kernel(suffix(8), f)
      end if

      ! --------------------------------------------- electron-electron W
      if (want(9)) then
         call ee_kernel(g, psi2(:,2,:), c_self, f)
         call write_kmatrix(w_output_file, f)
         if (ionode) write(stdout,'(a)') ' written '//trim(w_output_file)
      end if

      ! ------------------------------------------ TDDFT interaction G
      if (want(10)) call g_tensor(g)
   end subroutine run_kernels

   subroutine require_bands()
      if (iv <= 0 .or. ic <= 0) call bee_error('run_kernels', &
         '&kernel iv and ic must be > 0 for the pair kernels and W')
      if (nbnd_file < max(iv, ic)) call bee_error('run_kernels', &
         'nbnd_file < max(iv, ic)')
   end subroutine require_bands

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
            'corr LR Slater W G')
         i0 = i1 + 1
      end do
      if (.not. any(want)) call bee_error('parse_kernel_list', &
                                          '&kernel kernels is empty')
      if (want(10) .and. (g_bands(1) < 1 .or. g_bands(2) < g_bands(1))) &
         call bee_error('parse_kernel_list', 'kernel G needs g_bands = lo, hi')
   end subroutine parse_kernel_list

   !> F(k,q) = dV sum_r conj(B(r,k)) fr(r) B(r,q)   (r split over ranks)
   subroutine local_kernel(g, b, fr, f)
      type(qe_grid), intent(in)  :: g
      complex(dp),   intent(in)  :: b(:,:)
      real(dp),      intent(in)  :: fr(:)
      complex(dp),   intent(out) :: f(:,:)
      integer :: r0, r1, k
      complex(dp), allocatable :: fb(:,:)
      call para_range(1, g%nr, r0, r1)
      allocate(fb(r0:r1, size(b,2)))
      do k = 1, size(b,2)
         fb(:,k) = fr(r0:r1)*b(r0:r1,k)
      end do
      f = g%dv*matmul(conjg(transpose(b(r0:r1,:))), fb)
      call para_sum(f)
   end subroutine local_kernel

   !> sum_r conj(B(r,k)) B(r,q)
   function pair_overlap(g, b) result(s)
      type(qe_grid), intent(in) :: g
      complex(dp),   intent(in) :: b(:,:)
      complex(dp) :: s(size(b,2), size(b,2))
      integer :: r0, r1
      call para_range(1, g%nr, r0, r1)
      s = matmul(conjg(transpose(b(r0:r1,:))), b(r0:r1,:))
      call para_sum(s)
   end function pair_overlap

   !> Off-diagonal part of a non-local kernel, rows r split over ranks:
   !>   K(r,r') = sum_R g(r,r') / |r - r' - R|   (R = 0 excluded at r = r')
   !>   kind = 'lr'    : g = -alpha_lr/(4 pi)
   !>   kind = 'slater': g = -n_nl/(2 n n')  (legacy: -2 n_nl/(n n'))
   !> With minimum_image the nearest image of r' is used instead.
   !> rho_nl holds the columns r0..r1 of n_nl(r',r) of this rank.
   subroutine nonlocal_kernel(g, b, kind, shifts, f, rho, rho_nl)
      type(qe_grid),     intent(in)  :: g
      complex(dp),       intent(in)  :: b(:,:)
      character(len=*),  intent(in)  :: kind
      integer,           intent(in)  :: shifts(:,:)
      complex(dp),       intent(out) :: f(:,:)
      real(dp), optional, intent(in) :: rho(:), rho_nl(:,:)
      real(dp),    allocatable :: krow(:)
      complex(dp), allocatable :: kb(:,:)
      real(dp) :: gfac, csl
      integer  :: r0, r1, ir, jr, is
      csl = -0.5_dp
      if (xc_form == 'legacy') csl = -2.0_dp
      call para_range(1, g%nr, r0, r1)
      allocate(krow(g%nr), kb(r0:r1, size(b,2)))
      do ir = r0, r1
         do jr = 1, g%nr
            if (kind == 'lr') then
               gfac = -alpha_lr/(4.0_dp*pi)
            else if (rho(ir) > n_min .and. rho(jr) > n_min) then
               gfac = csl*rho_nl(jr, ir-r0+1)/(rho(ir)*rho(jr))
            else
               gfac = 0.0_dp
            end if
            krow(jr) = 0.0_dp
            if (minimum_image) then
               if (jr /= ir) krow(jr) = gfac/grid_distance(g, ir, jr, .true.)
            else
               do is = 1, size(shifts,2)
                  if (jr == ir .and. all(shifts(:,is) == 0)) cycle
                  krow(jr) = krow(jr) + gfac/grid_image_distance(g, ir, jr, &
                                                                 shifts(:,is))
               end do
            end if
         end do
         kb(ir,:) = matmul(krow, b)
         if (verbosity > 1 .and. mod(ir - r0, 1000) == 0) &
            write(stdout,'(a,a,i3,a,i10)') trim(kind), ' rank', rank, ' row', ir
      end do
      f = g%dv**2*matmul(conjg(transpose(b(r0:r1,:))), kb)
      call para_sum(f)
   end subroutine nonlocal_kernel

   !> Electron-electron repulsion with a second electron in (ic, k_ref):
   !> V(r) = dV sum_{r'/=r} n_ref(r')/|r-r'| + (c_self/dV) n_ref(r),
   !> W(k,q) = dV sum_r psi_c*(r,k) V(r) psi_c(r,q).  Home cell only (the
   !> potential of a periodic extra charge is not defined).
   subroutine ee_kernel(g, psi_c, c_self, w)
      type(qe_grid), intent(in)  :: g
      complex(dp),   intent(in)  :: psi_c(:,:)
      real(dp),      intent(in)  :: c_self
      complex(dp),   intent(out) :: w(:,:)
      real(dp), allocatable :: nref(:), v(:)
      integer :: r0, r1, ir, jr
      allocate(nref(g%nr), v(g%nr))
      nref = real(psi_c(:,ik_ref))**2 + aimag(psi_c(:,ik_ref))**2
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
      call local_kernel(g, psi_c, v, w)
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

end module bee_kernels
