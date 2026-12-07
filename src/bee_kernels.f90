!> calculation = 'kernel'
!> Builds the k-space kernel matrices used by the Casida/exciton solver
!> from the QE wavefunctions on a real-space grid:
!>
!>  local kernels (f(r) delta(r-r')):  local, LDA, GEA, PW91, PBE, corr
!>     F(k,q) = dV sum_r B*(r,k) f(r) B(r,q)
!>  non-local kernels g(r,r')/|r-r'|:  LR, Slater
!>     F(k,q) = dV^2 sum_{r/=r'} B*(r,k) g(r,r')/|r-r'| B(r',q)
!>              + c_self g_self sum_r B*(r,k) B(r,q)
!>  electron-electron (trion) term:    W
!>     W(k,q) = dV sum_r psi_c*(r,k) V_ref(r) psi_c(r,q)
!>
!> with B(r,k) = psi_{ic,k}(r) psi*_{iv,k_ref}(r) the electron-hole pair
!> amplitude (hole fixed at k_ref), and c_self = 2 pi (3/4pi)^(2/3) dV^(5/3)
!> the integral of 1/r over a sphere of volume dV (removes the r = r'
!> singularity).
module bee_kernels
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io, only: write_kmatrix, to_lower
   use bee_qe
   use bee_xc, only: xc_kernel
   implicit none
   private
   public :: run_kernels

   character(len=*), parameter :: known(9) = [character(len=8) :: &
        'local', 'lda', 'gea', 'pw91', 'pbe', 'corr', 'lr', 'slater', 'w']
   character(len=*), parameter :: suffix(8) = [character(len=8) :: &
        'localx', 'LDAx', 'GEAx', 'PW91x', 'PBEx', 'corr', 'LR', 'Slater']

contains

   subroutine run_kernels()
      type(qe_grid) :: g
      logical :: want(9)
      complex(dp), allocatable :: psi_v(:), psi_c(:,:), b(:,:), f(:,:)
      real(dp),    allocatable :: rho(:), rho_p(:), rho_pp(:), rho_nl(:,:)
      real(dp) :: c_self
      integer  :: k

      call parse_kernel_list(kernels, want)

      call grid_setup(n1, n2, n3, a1, a2, a3, g)
      if (ionode) write(stdout,'(a,f14.6,a,i10,a,es12.4)') &
         ' cell volume (bohr^3) =', g%volume, '   grid points =', g%nr, &
         '   dV =', g%dv

      allocate(psi_v(g%nr), psi_c(g%nr, nk))
      call read_wavefunctions(psi_file, g, nk, nbnd_file, iv, ic, ik_ref, &
                              psi_v, psi_c)

      if (any(want(2:6)) .or. want(8)) then
         allocate(rho(g%nr), rho_p(g%nr), rho_pp(g%nr))
         call read_density(density_file, g, rho, rho_p, rho_pp)
      end if
      if (want(8)) then
         allocate(rho_nl(g%nr, g%nr))
         call read_density_nonloc(density_nonloc_file, g, rho_nl)
      end if

      ! electron-hole pair amplitude, hole fixed at (iv, ik_ref)
      allocate(b(g%nr, nk), f(nk, nk))
      do k = 1, nk
         b(:,k) = psi_c(:,k)*conjg(psi_v)
      end do

      c_self = 2.0_dp*pi*(3.0_dp/(4.0_dp*pi))**(2.0_dp/3.0_dp) &
               * g%dv**(5.0_dp/3.0_dp)

      ! ---------------------------------------------------- local kernels
      do k = 1, 6
         if (.not. want(k)) cycle
         if (k == 1) then
            call local_kernel(g, b, spread(xc_kernel('local', 1.0_dp, &
                              0.0_dp, 0.0_dp, n_min), 1, g%nr), f)
         else
            call local_kernel(g, b, xc_kernel(trim(known(k)), rho, rho_p, &
                              rho_pp, n_min), f)
         end if
         call write_kmatrix(trim(kernel_prefix)//trim(suffix(k))//'.dat', f)
         if (ionode) write(stdout,'(a)') ' written '// &
            trim(kernel_prefix)//trim(suffix(k))//'.dat'
      end do

      ! ------------------------------------------------ non-local kernels
      if (want(7)) then
         call nonlocal_kernel(g, b, 'lr', f)
         f = f + g_self_lr*c_self*pair_overlap(g, b)
         call write_kmatrix(trim(kernel_prefix)//'LR.dat', f)
         if (ionode) write(stdout,'(a)') ' written '// &
            trim(kernel_prefix)//'LR.dat'
      end if
      if (want(8)) then
         call nonlocal_kernel(g, b, 'slater', f, rho, rho_nl)
         f = f + g_self_slater*c_self*pair_overlap(g, b)
         call write_kmatrix(trim(kernel_prefix)//'Slater.dat', f)
         if (ionode) write(stdout,'(a)') ' written '// &
            trim(kernel_prefix)//'Slater.dat'
      end if

      ! --------------------------------------------- electron-electron W
      if (want(9)) then
         call ee_kernel(g, psi_c, c_self, f)
         call write_kmatrix(w_output_file, f)
         if (ionode) write(stdout,'(a)') ' written '//trim(w_output_file)
      end if
   end subroutine run_kernels

   !> Turn the user list (e.g. 'LR Slater W') into flags.
   subroutine parse_kernel_list(list, want)
      character(len=*), intent(in)  :: list
      logical,          intent(out) :: want(9)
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
         do k = 1, 9
            if (s(i0:i1) == trim(known(k))) then
               want(k) = .true.; found = .true.
            end if
         end do
         if (.not. found) call bee_error('parse_kernel_list', &
            'unknown kernel "'//s(i0:i1)//'"; use local LDA GEA PW91 PBE '// &
            'corr LR Slater W')
         i0 = i1 + 1
      end do
      if (.not. any(want)) call bee_error('parse_kernel_list', &
                                          '&kernel kernels is empty')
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

   !> Off-diagonal (r /= r') part of a non-local kernel, rows r split over
   !> ranks.  kind = 'lr'    : g(r,r') = g_lr
   !>          kind = 'slater': g(r,r') = -2 n(r,r') / (n(r) n(r'))
   subroutine nonlocal_kernel(g, b, kind, f, rho, rho_nl)
      type(qe_grid),     intent(in)  :: g
      complex(dp),       intent(in)  :: b(:,:)
      character(len=*),  intent(in)  :: kind
      complex(dp),       intent(out) :: f(:,:)
      real(dp), optional, intent(in) :: rho(:), rho_nl(:,:)
      real(dp),    allocatable :: krow(:)
      complex(dp), allocatable :: kb(:,:)
      integer :: r0, r1, ir, jr
      call para_range(1, g%nr, r0, r1)
      allocate(krow(g%nr), kb(r0:r1, size(b,2)))
      do ir = r0, r1
         do jr = 1, g%nr
            if (jr == ir) then
               krow(jr) = 0.0_dp
            else if (kind == 'lr') then
               krow(jr) = g_lr/grid_distance(g, ir, jr, minimum_image)
            else
               krow(jr) = -2.0_dp*rho_nl(jr, ir)/(rho(ir)*rho(jr)) &
                          / grid_distance(g, ir, jr, minimum_image)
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
   !> W(k,q) = dV sum_r psi_c*(r,k) V(r) psi_c(r,q).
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
                                 / grid_distance(g, ir, jr, minimum_image)
         end do
      end do
      call para_sum(v)
      v = g%dv*v + (c_self/g%dv)*nref
      call local_kernel(g, psi_c, v, w)
   end subroutine ee_kernel

end module bee_kernels
