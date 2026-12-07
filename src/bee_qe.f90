!> Interface to Quantum ESPRESSO (QE).
!>
!> BEE does not call QE. It reads plain-text files that are produced from
!> a QE plane-wave calculation (pw.x + post-processing). Everything that
!> depends on QE file layouts is kept in this module, so that a future
!> direct reader (e.g. of the QE XML/HDF5 output) only changes this file.
!>
!> Files read here (layout as in the original BEE codes):
!>   energy_file   E(k) of the transition / conduction band, one per line
!>   weight_file   "kx ky kz w(k)" per k-point (QE k-point weights)
!>   psi_file      psi_{nk}(r) on the n1 x n2 x n3 real-space grid,
!>                 loops: k (outer), band, i1, i2, i3 (inner), "(re,im)"
!>   density_file  "n  |grad n|  lap n" on the same grid (i1, i2, i3)
!>   density_nonloc_file  n(r,r') for every pair of grid points
!> Which of these come straight from QE and which are reconstructed by
!> separate scripts is listed in README.md ("Quantum ESPRESSO interface").
module bee_qe
   use bee_kinds
   use bee_parallel, only: bee_error, ionode, para_bcast
   use bee_io,       only: open_old, to_lower
   implicit none
   private

   !> Real-space grid of the QE unit cell (the FFT grid or a sub-sample).
   type, public :: qe_grid
      integer  :: n1 = 0, n2 = 0, n3 = 0, nr = 0
      real(dp) :: avec(3,3) = 0.0_dp      !< lattice vectors (bohr), columns
      real(dp) :: volume = 0.0_dp         !< cell volume (bohr^3)
      real(dp) :: dv = 0.0_dp             !< volume per grid point
      real(dp), allocatable :: frac(:,:)  !< fractional coordinates (3,nr)
   end type qe_grid

   public :: read_energies, read_weights, grid_setup, grid_index, &
             grid_distance, read_wavefunctions, read_density,       &
             read_density_nonloc

contains

   !> Read nk energies (one per line) and return them in Hartree.
   subroutine read_energies(fname, nk, unit_name, e)
      character(len=*), intent(in)  :: fname, unit_name
      integer,          intent(in)  :: nk
      real(dp),         intent(out) :: e(nk)
      integer :: u, ik, ios
      u = open_old(fname)
      do ik = 1, nk
         read(u, *, iostat=ios) e(ik)
         if (ios /= 0) call bee_error('read_energies', &
                       'file '//trim(fname)//' has fewer than nk lines')
      end do
      close(u)
      select case (to_lower(unit_name))
      case ('hartree', 'ha')
      case ('ev')
         e = e/hartree_ev
      case default
         call bee_error('read_energies', 'energy_unit must be hartree or ev')
      end select
   end subroutine read_energies

   !> Read the k-point weights (4th column of lines "kx ky kz w").
   subroutine read_weights(fname, nk, w)
      character(len=*), intent(in)  :: fname
      integer,          intent(in)  :: nk
      real(dp),         intent(out) :: w(nk)
      real(dp) :: kx, ky, kz
      integer  :: u, ik, ios
      u = open_old(fname)
      do ik = 1, nk
         read(u, *, iostat=ios) kx, ky, kz, w(ik)
         if (ios /= 0) call bee_error('read_weights', &
                       'file '//trim(fname)//' has fewer than nk lines')
      end do
      close(u)
   end subroutine read_weights

   !> Build the grid: volume, dV and fractional coordinates.
   !> Point (i1,i2,i3) sits at (i1/n1, i2/n2, i3/n3), as in the original
   !> code (only differences of positions enter the kernels).
   subroutine grid_setup(n1, n2, n3, a1, a2, a3, g)
      integer,       intent(in)  :: n1, n2, n3
      real(dp),      intent(in)  :: a1(3), a2(3), a3(3)
      type(qe_grid), intent(out) :: g
      integer :: i1, i2, i3, ir
      g%n1 = n1; g%n2 = n2; g%n3 = n3; g%nr = n1*n2*n3
      g%avec(:,1) = a1; g%avec(:,2) = a2; g%avec(:,3) = a3
      g%volume = a1(1)*(a2(2)*a3(3) - a2(3)*a3(2)) &
               - a1(2)*(a2(1)*a3(3) - a2(3)*a3(1)) &
               + a1(3)*(a2(1)*a3(2) - a2(2)*a3(1))
      if (g%volume <= 0.0_dp) call bee_error('grid_setup', &
          'a1, a2, a3 must form a right-handed cell (volume > 0)')
      g%dv = g%volume/real(g%nr, dp)
      allocate(g%frac(3, g%nr))
      do i1 = 1, n1
         do i2 = 1, n2
            do i3 = 1, n3
               ir = grid_index(g, i1, i2, i3)
               g%frac(:,ir) = [real(i1,dp)/n1, real(i2,dp)/n2, real(i3,dp)/n3]
            end do
         end do
      end do
   end subroutine grid_setup

   !> Linear index of (i1,i2,i3), i3 running fastest (file order).
   pure integer function grid_index(g, i1, i2, i3)
      type(qe_grid), intent(in) :: g
      integer,       intent(in) :: i1, i2, i3
      grid_index = ((i1 - 1)*g%n2 + (i2 - 1))*g%n3 + i3
   end function grid_index

   !> |r - r'| in bohr; with min_image the periodic minimum image is used.
   pure real(dp) function grid_distance(g, ir, jr, min_image)
      type(qe_grid), intent(in) :: g
      integer,       intent(in) :: ir, jr
      logical,       intent(in) :: min_image
      real(dp) :: df(3), dr(3)
      df = g%frac(:,ir) - g%frac(:,jr)
      if (min_image) df = df - anint(df)
      dr = matmul(g%avec, df)
      grid_distance = sqrt(dr(1)**2 + dr(2)**2 + dr(3)**2)
   end function grid_distance

   !> Read psi_file and keep only what the kernels need:
   !>   psi_v(r)    = psi_{iv, ik_ref}(r)       (hole)
   !>   psi_c(r,k)  = psi_{ic, k}(r)  for all k (electron)
   !> Read on the root rank and broadcast.
   subroutine read_wavefunctions(fname, g, nk, nbnd, iv, ic, ik_ref, &
                                 psi_v, psi_c)
      character(len=*), intent(in)  :: fname
      type(qe_grid),    intent(in)  :: g
      integer,          intent(in)  :: nk, nbnd, iv, ic, ik_ref
      complex(dp),      intent(out) :: psi_v(g%nr), psi_c(g%nr, nk)
      integer :: u, ik, ib, ir, ios
      complex(dp) :: z
      if (ionode) then
         u = open_old(fname)
         do ik = 1, nk
            do ib = 1, nbnd
               do ir = 1, g%nr
                  read(u, *, iostat=ios) z
                  if (ios /= 0) call bee_error('read_wavefunctions', &
                     'unexpected end of '//trim(fname)// &
                     ' (check nk, nbnd_file, n1, n2, n3)')
                  if (ib == ic) psi_c(ir, ik) = z
                  if (ib == iv .and. ik == ik_ref) psi_v(ir) = z
               end do
            end do
         end do
         close(u)
      end if
      call para_bcast(psi_v)
      call para_bcast(psi_c)
   end subroutine read_wavefunctions

   !> Read n(r), |grad n|(r), lap n(r) on the grid.
   subroutine read_density(fname, g, rho, rho_p, rho_pp)
      character(len=*), intent(in)  :: fname
      type(qe_grid),    intent(in)  :: g
      real(dp),         intent(out) :: rho(g%nr), rho_p(g%nr), rho_pp(g%nr)
      integer :: u, ir, ios
      if (ionode) then
         u = open_old(fname)
         do ir = 1, g%nr
            read(u, *, iostat=ios) rho(ir), rho_p(ir), rho_pp(ir)
            if (ios /= 0) call bee_error('read_density', &
                          'unexpected end of '//trim(fname))
         end do
         close(u)
      end if
      call para_bcast(rho); call para_bcast(rho_p); call para_bcast(rho_pp)
   end subroutine read_density

   !> Read the non-local density n(r,r'), stored as rho_nl(r', r).
   subroutine read_density_nonloc(fname, g, rho_nl)
      character(len=*), intent(in)  :: fname
      type(qe_grid),    intent(in)  :: g
      real(dp),         intent(out) :: rho_nl(g%nr, g%nr)
      integer :: u, ir, jr, ios
      if (ionode) then
         u = open_old(fname)
         do ir = 1, g%nr
            do jr = 1, g%nr
               read(u, *, iostat=ios) rho_nl(jr, ir)
               if (ios /= 0) call bee_error('read_density_nonloc', &
                             'unexpected end of '//trim(fname))
            end do
         end do
         close(u)
      end if
      call para_bcast(rho_nl)
   end subroutine read_density_nonloc

end module bee_qe
