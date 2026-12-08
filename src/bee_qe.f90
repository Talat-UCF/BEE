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
             grid_distance, grid_image_distance, read_psi_bands,    &
             read_density, read_density_nonloc, reciprocal_vectors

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

   !> |r_i - r_j - R| in bohr for the lattice vector R = A*shift
   !> (shift in units of a1, a2, a3).
   pure real(dp) function grid_image_distance(g, ir, jr, shift)
      type(qe_grid), intent(in) :: g
      integer,       intent(in) :: ir, jr, shift(3)
      real(dp) :: dr(3)
      dr = matmul(g%avec, g%frac(:,ir) - g%frac(:,jr) - real(shift, dp))
      grid_image_distance = sqrt(dr(1)**2 + dr(2)**2 + dr(3)**2)
   end function grid_image_distance

   !> Reciprocal vectors without 2 pi: b_i . a_j = delta_ij (columns).
   pure function reciprocal_vectors(g) result(b)
      type(qe_grid), intent(in) :: g
      real(dp) :: b(3,3), a(3,3)
      a = g%avec
      b(:,1) = cross(a(:,2), a(:,3))/g%volume
      b(:,2) = cross(a(:,3), a(:,1))/g%volume
      b(:,3) = cross(a(:,1), a(:,2))/g%volume
   contains
      pure function cross(u, v) result(w)
         real(dp), intent(in) :: u(3), v(3)
         real(dp) :: w(3)
         w = [u(2)*v(3) - u(3)*v(2), u(3)*v(1) - u(1)*v(3), u(1)*v(2) - u(2)*v(1)]
      end function cross
   end function reciprocal_vectors

   !> Read selected bands of psi_file for every k-point:
   !>   psi(r, i, k) = psi_{bands(i), k}(r)
   !> File layout: k (outer), band 1..nbnd, i1, i2, i3 (inner), "(re,im)".
   !> Read on the root rank and broadcast.
   subroutine read_psi_bands(fname, g, nk, nbnd, bands, psi)
      character(len=*), intent(in)  :: fname
      type(qe_grid),    intent(in)  :: g
      integer,          intent(in)  :: nk, nbnd, bands(:)
      complex(dp),      intent(out) :: psi(g%nr, size(bands), nk)
      integer :: u, ik, ib, ir, ios, i
      complex(dp) :: z
      if (ionode) then
         u = open_old(fname)
         do ik = 1, nk
            do ib = 1, nbnd
               do ir = 1, g%nr
                  read(u, *, iostat=ios) z
                  if (ios /= 0) call bee_error('read_psi_bands', &
                     'unexpected end of '//trim(fname)// &
                     ' (check nk, nbnd_file, n1, n2, n3)')
                  do i = 1, size(bands)
                     if (bands(i) == ib) psi(ir, i, ik) = z
                  end do
               end do
            end do
         end do
         close(u)
      end if
      call para_bcast(psi)
   end subroutine read_psi_bands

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
