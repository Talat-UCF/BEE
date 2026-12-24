!> Interface to Quantum ESPRESSO (QE).
!>
!> BEE does not call QE. It reads plain-text files that are produced from
!> a QE plane-wave calculation (pw.x + post-processing). Everything that
!> depends on QE file layouts is kept in this module, so that a future
!> direct reader (e.g. of the QE XML/HDF5 output) only changes this file.
!>
!> The default route reads the QE save directory directly (calculation =
!> 'import', modules bee_qe_save and bee_import); the grid transform and
!> the dipole formulas used there are the ones of this module.
!> pwfn_to_psi converts the formatted file prefix.pwfn.data written by
!> "pw.x -pw2casino" (plane-wave coefficients, G-vectors, k-points and
!> band energies) into psi_file (calculation = 'psi'); pwfn_dipoles
!> computes the interband dipole matrix from the same file
!> (calculation = 'dipole').
!>
!> Files read here (layout as in the original BEE codes):
!>   energy_file   E(k) of the transition / conduction band, one per line
!>   weight_file   "kx ky kz w(k)" per k-point (QE k-point weights)
!>   psi_file      psi_{nk}(r) on the n1 x n2 x n3 real-space grid,
!>                 loops: k (outer), band, i1, i2, i3 (inner), "(re,im)"
!>   density_file  "n  |grad n|  lap n" on the same grid (i1, i2, i3)
!>   density_nonloc_file  n(r,r') for every pair of grid points
!> Which of these come straight from QE and which BEE reconstructs is
!> listed in README.md ("Quantum ESPRESSO interface").
module bee_qe
   use bee_kinds
   use bee_parallel, only: bee_error, ionode, para_bcast
   use bee_io,       only: open_old, open_new, to_lower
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

   !> Work arrays of the exact grid transform of plane-wave states
   !> (psi_on_grid): 1-D transform matrices, fold box, Bloch factor.
   type, public :: grid_dft
      character(len=16) :: phase = 'bloch'
      integer :: sgn = 1
      complex(dp), allocatable :: e1(:,:), e2(:,:), e3(:,:)
      complex(dp), allocatable :: box(:,:,:), tmp(:,:,:), ph(:,:,:)
   end type grid_dft

   !> First 8 bytes of a binary psi_file (psi_format = 'binary').
   character(len=8), parameter :: psi_tag = 'BEEPSI01'

   public :: read_energies, read_weights, grid_setup, grid_index, &
             grid_distance, grid_image_distance, read_psi_bands,    &
             read_density, read_density_nonloc, reciprocal_vectors, &
             pwfn_to_psi, pwfn_dipoles, grid_dft_setup, write_states, &
             report_norms, psi_open, psi_header, dipole_block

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
   !> File layout: k (outer), band 1..nbnd, i1, i2, i3 (inner). Text files
   !> hold one "(re,im)" per line; binary files (psi_format = 'binary',
   !> recognised by their header) hold the same values after a header
   !> that is checked against nk, nbnd and the grid.
   !> Read on the root rank and broadcast.
   subroutine read_psi_bands(fname, g, nk, nbnd, bands, psi)
      character(len=*), intent(in)  :: fname
      type(qe_grid),    intent(in)  :: g
      integer,          intent(in)  :: nk, nbnd, bands(:)
      complex(dp),      intent(out) :: psi(g%nr, size(bands), nk)
      complex(dp), allocatable :: buf(:)
      character(len=8) :: tag
      integer(i4) :: hdr(5)
      integer :: u, ik, ib, ir, ios, i
      complex(dp) :: z
      if (ionode) then
         tag = ' '
         open(newunit=u, file=fname, access='stream', form='unformatted', &
              status='old', action='read', iostat=ios)
         if (ios /= 0) call bee_error('read_psi_bands', 'cannot open '//trim(fname))
         read(u, iostat=ios) tag
         if (tag == psi_tag) then
            read(u, iostat=ios) hdr
            if (ios /= 0 .or. any(hdr /= [nk, nbnd, g%n1, g%n2, g%n3])) &
               call bee_error('read_psi_bands', trim(fname)//' does not match'// &
                  ' nk, nbnd_file, n1, n2, n3 of the input')
            allocate(buf(g%nr))
            do ik = 1, nk
               do ib = 1, nbnd
                  read(u, iostat=ios) buf
                  if (ios /= 0) call bee_error('read_psi_bands', &
                     'unexpected end of '//trim(fname))
                  do i = 1, size(bands)
                     if (bands(i) == ib) psi(:, i, ik) = buf
                  end do
               end do
            end do
            close(u)
         else
            close(u)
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

   !> calculation = 'psi': real-space wavefunctions from QE.
   !> Reads the formatted prefix.pwfn.data of "pw.x -pw2casino"
   !> (lattice vectors in bohr, G-vectors and k-points in 1/bohr including
   !> 2 pi, eigenvalues in Hartree, coefficients c_nk(G) normalised to 1)
   !> and writes, for every k-point and bands 1..nbnd_out, the states on
   !> the grid (see psi_on_grid). Also writes band_energies.dat (one line
   !> per k-point, all band energies in eV: energy_format = 'table' of the
   !> tddft run) and kpoints_pwfn.dat (kx ky kz in 1/bohr).
   !> The same work is done from the QE save directory by calculation =
   !> 'import' (module bee_import).
   subroutine pwfn_to_psi(pwfn, psi_out, n1, n2, n3, phase, ng_max, spin, &
                          nbnd_out, normalize, fmt)
      character(len=*), intent(in) :: pwfn, psi_out, phase, fmt
      integer,          intent(in) :: n1, n2, n3, ng_max, spin, nbnd_out
      logical,          intent(in) :: normalize
      real(dp),    allocatable :: gv(:,:), e(:)
      integer,     allocatable :: mill(:,:)
      complex(dp), allocatable :: c(:), cb(:,:)
      type(qe_grid)   :: g
      type(grid_dft)  :: t
      real(dp) :: a(3,3), kv(3), nmin, nmax
      integer  :: u, uo, ub, uk, ng, nkf, ik, is, ib, ig, j, &
                  nup, ndn, nsp, nb, ngu, kk, jb, ios
      character(len=12) :: c1, c2
      if (.not. ionode) return
      call pwfn_header(pwfn, u, a, gv, mill, ng, nkf)
      call grid_setup(n1, n2, n3, a(:,1), a(:,2), a(:,3), g)
      allocate(c(ng))
      ngu = ng
      if (ng_max > 0) ngu = min(ng, ng_max)
      write(stdout,'(a,i0,a,i0,a,i0,a,f14.6)') ' pwfn: ', nkf, ' k-points, ', &
         ng, ' G-vectors (', ngu, ' used), cell volume (bohr^3) =', g%volume
      write(stdout,'(a)') ' lattice vectors for &kernel (bohr):'
      write(stdout,'(a,3es24.15)') '  a1 = ', a(:,1)
      write(stdout,'(a,3es24.15)') '  a2 = ', a(:,2)
      write(stdout,'(a,3es24.15)') '  a3 = ', a(:,3)
      call grid_dft_setup(g, phase, t)
      uo = psi_open(psi_out, fmt, nkf, 0, g)       ! nb in header set below
      ub = open_new('band_energies.dat')
      uk = open_new('kpoints_pwfn.dat')
      nmin = huge(1.0_dp); nmax = 0.0_dp
      do ik = 1, nkf
         call find_line(u, 'k-point #')
         read(u, *) kk, nup, ndn, kv
         nsp = 1
         if (ndn > 0) nsp = 2
         if (spin > nsp) call bee_error('pwfn_to_psi', 'psi_spin = 2 but '// &
                                        'the run is not spin polarised')
         nb = nup
         if (nbnd_out > 0) nb = nbnd_out
         if (nb > nup) call bee_error('pwfn_to_psi', 'nbnd_file is larger '// &
                                      'than the number of bands in '//trim(pwfn))
         if (ik == 1) call psi_header(uo, fmt, nkf, nb, g)
         if (allocated(e)) deallocate(e, cb)
         allocate(e(nup), cb(ngu, nb))
         write(uk,'(3es24.15)') kv
         do is = 1, nsp
            do ib = 1, nup
               call find_line(u, 'band, spin, eigenvalue')
               read(u, *) jb, j, e(ib)
               call find_line(u, 'eigenvectors coefficients')
               do ig = 1, ng
                  read(u, *, iostat=ios) c(ig)
                  if (ios /= 0) call bee_error('pwfn_to_psi', 'bad coefficient'// &
                                               ' line in '//trim(pwfn))
               end do
               if (is == spin .and. ib <= nb) cb(:,ib) = c(1:ngu)
            end do
            if (is == spin) write(ub,'(10000f16.8)') hartree_ev*e
         end do
         call write_states(uo, fmt, g, t, kv, mill(:,1:ngu), cb, normalize, nmin, nmax)
      end do
      close(uk); close(ub); close(uo); close(u)
      write(c1,'(i0)') nkf; write(c2,'(i0)') nb
      write(stdout,'(a)') ' written '//trim(psi_out)//' ('//trim(c1)// &
         ' k-points x '//trim(c2)//' bands), band_energies.dat, kpoints_pwfn.dat'
      call report_norms(nmin, nmax, normalize)
   end subroutine pwfn_to_psi

   !> Prepare the one-dimensional transforms for states on grid g:
   !> E_j(p, i) = exp(2 pi i p i/n_j), p = 0..n_j-1, and the sign of G.r
   !> for psi_phase.
   subroutine grid_dft_setup(g, phase, t)
      type(qe_grid),    intent(in)  :: g
      character(len=*), intent(in)  :: phase
      type(grid_dft),   intent(out) :: t
      t%phase = phase
      t%sgn = 1
      if (phase == 'legacy') t%sgn = -1
      call dft_matrix(g%n1, t%e1); call dft_matrix(g%n2, t%e2)
      call dft_matrix(g%n3, t%e3)
      allocate(t%box(0:g%n1-1,0:g%n2-1,0:g%n3-1), t%tmp(0:g%n1-1,0:g%n2-1,g%n3), &
               t%ph(g%n3,g%n2,g%n1))
   contains
      subroutine dft_matrix(n, m)
         integer,                  intent(in)  :: n
         complex(dp), allocatable, intent(out) :: m(:,:)
         integer :: p, i
         allocate(m(0:n-1, n))
         do i = 1, n
            do p = 0, n - 1
               m(p,i) = exp(zi*2.0_dp*pi*real(mod(p*i, n), dp)/real(n, dp))
            end do
         end do
      end subroutine dft_matrix
   end subroutine grid_dft_setup

   !> One plane-wave state on the grid points r = (i1/n1) a1 + (i2/n2) a2
   !> + (i3/n3) a3, i = 1..n:
   !>   'bloch'   : psi_nk(r) = Omega^(-1/2) sum_G c_nk(G) exp(i(k+G).r)
   !>   'periodic': u_nk(r)   = Omega^(-1/2) sum_G c_nk(G) exp(iG.r)
   !>   'legacy'  : Omega^(-1/2) sum_G c_nk(G) exp(-iG.r)  (wf_spin.f90)
   !> With G = sum_j m_j b_j (integer Miller indices m_j), exp(iG.r) =
   !> exp(2 pi i sum_j m_j i_j/n_j) depends on m_j mod n_j only, so the
   !> coefficients are folded onto an n1 x n2 x n3 box and summed by three
   !> one-dimensional discrete Fourier transforms: the values on the grid
   !> are exact (no interpolation). t%ph must hold the Bloch factor of k
   !> (bloch_factor). Result psi(i3, i2, i1), i3 fastest (file order).
   subroutine psi_on_grid(g, t, mill, c, psi)
      type(qe_grid),  intent(in)    :: g
      type(grid_dft), intent(inout) :: t
      integer,        intent(in)    :: mill(:,:)
      complex(dp),    intent(in)    :: c(:)
      complex(dp),    intent(out)   :: psi(g%n3, g%n2, g%n1)
      integer :: ig, i1, i2, i3
      t%box = zero
      do ig = 1, size(c)
         i1 = modulo(t%sgn*mill(1,ig), g%n1)
         i2 = modulo(t%sgn*mill(2,ig), g%n2)
         i3 = modulo(t%sgn*mill(3,ig), g%n3)
         t%box(i1,i2,i3) = t%box(i1,i2,i3) + c(ig)
      end do
      ! sum over p3, then p2, then p1
      do i2 = 0, g%n2 - 1
         t%tmp(:,i2,:) = matmul(t%box(:,i2,:), t%e3)
      end do
      do i3 = 1, g%n3
         t%tmp(:,:,i3) = matmul(t%tmp(:,:,i3), t%e2)
      end do
      do i3 = 1, g%n3
         do i2 = 1, g%n2
            psi(i3,i2,:) = matmul(t%tmp(:,i2-1,i3), t%e1)
         end do
      end do
      psi = t%ph*psi/sqrt(g%volume)
   end subroutine psi_on_grid

   !> Bloch factor exp(ik.r) on the grid for psi_phase = 'bloch', else 1
   !> (k in 1/bohr, Cartesian).
   subroutine bloch_factor(g, t, kv)
      type(qe_grid),  intent(in)    :: g
      type(grid_dft), intent(inout) :: t
      real(dp),       intent(in)    :: kv(3)
      real(dp) :: x(3)
      integer  :: i1, i2, i3
      t%ph = (1.0_dp, 0.0_dp)
      if (t%phase /= 'bloch') return
      do i1 = 1, g%n1
         do i2 = 1, g%n2
            do i3 = 1, g%n3
               x = matmul(g%avec, [real(i1,dp)/g%n1, real(i2,dp)/g%n2, real(i3,dp)/g%n3])
               t%ph(i3,i2,i1) = exp(zi*dot_product(kv, x))
            end do
         end do
      end do
   end subroutine bloch_factor

   !> All bands cb(:, 1..nb) of one k-point on the grid, written to unit
   !> uo (text or binary); grid norms dV sum |psi|^2 are tracked in
   !> nmin, nmax (and the states rescaled to 1 if normalize).
   subroutine write_states(uo, fmt, g, t, kv, mill, cb, normalize, nmin, nmax)
      integer,          intent(in)    :: uo
      character(len=*), intent(in)    :: fmt
      type(qe_grid),    intent(in)    :: g
      type(grid_dft),   intent(inout) :: t
      real(dp),         intent(in)    :: kv(3)
      integer,          intent(in)    :: mill(:,:)
      complex(dp),      intent(in)    :: cb(:,:)
      logical,          intent(in)    :: normalize
      real(dp),         intent(inout) :: nmin, nmax
      complex(dp), allocatable :: psi(:,:,:)
      real(dp) :: nrm
      integer  :: ib, i1, i2, i3
      allocate(psi(g%n3, g%n2, g%n1))
      call bloch_factor(g, t, kv)
      do ib = 1, size(cb, 2)
         call psi_on_grid(g, t, mill, cb(:,ib), psi)
         nrm = g%dv*sum(abs(psi)**2)
         nmin = min(nmin, nrm); nmax = max(nmax, nrm)
         if (normalize) psi = psi/sqrt(nrm)
         if (fmt == 'binary') then
            write(uo) psi
         else
            do i1 = 1, g%n1
               do i2 = 1, g%n2
                  do i3 = 1, g%n3
                     write(uo,'("(",es24.15e3,",",es24.15e3,")")') &
                        real(psi(i3,i2,i1)), aimag(psi(i3,i2,i1))
                  end do
               end do
            end do
         end if
      end do
   end subroutine write_states

   subroutine report_norms(nmin, nmax, normalize)
      real(dp), intent(in) :: nmin, nmax
      logical,  intent(in) :: normalize
      write(stdout,'(a,2f16.10)') ' grid norm dV sum |psi|^2: min, max =', nmin, nmax
      if (normalize) write(stdout,'(a)') ' (states rescaled to norm 1)'
   end subroutine report_norms

   !> Open psi_file for writing: 'text' (one "(re,im)" per line) or
   !> 'binary' (stream: header, then the complex values in the same order).
   integer function psi_open(fname, fmt, nk, nb, g) result(u)
      character(len=*), intent(in) :: fname, fmt
      integer,          intent(in) :: nk, nb
      type(qe_grid),    intent(in) :: g
      if (fmt == 'binary') then
         open(newunit=u, file=fname, access='stream', form='unformatted', &
              status='replace', action='write')
         if (nb > 0) call psi_header(u, fmt, nk, nb, g)
      else
         u = open_new(fname)
      end if
   end function psi_open

   !> Header of a binary psi_file: tag, nk, nbnd, n1, n2, n3.
   subroutine psi_header(u, fmt, nk, nb, g)
      integer,          intent(in) :: u, nk, nb
      character(len=*), intent(in) :: fmt
      type(qe_grid),    intent(in) :: g
      if (fmt == 'binary') write(u, pos=1) psi_tag, int(nk, i4), int(nb, i4), &
         int(g%n1, i4), int(g%n2, i4), int(g%n3, i4)
   end subroutine psi_header

   !> Open a pw2casino file and read its header: lattice vectors a (bohr,
   !> columns), the G-vectors gv (1/bohr, factor 2 pi included) with their
   !> Miller indices mill (G = sum_j mill(j) b_j) and the number of
   !> k-points. Unit u is left just after the k-point count.
   subroutine pwfn_header(pwfn, u, a, gv, mill, ng, nkf)
      character(len=*),      intent(in)  :: pwfn
      integer,               intent(out) :: u, ng, nkf
      real(dp),              intent(out) :: a(3,3)
      real(dp), allocatable, intent(out) :: gv(:,:)
      integer,  allocatable, intent(out) :: mill(:,:)
      real(dp) :: x(3)
      integer  :: j, ig
      u = open_old(pwfn)
      call find_line(u, 'primitive lattice vectors')
      do j = 1, 3
         read(u, *) a(:,j)
      end do
      call find_line(u, 'number of g-vectors')
      read(u, *) ng
      if (ng <= 0) call bee_error('pwfn_header', 'no G-vectors in '// &
         trim(pwfn)//' (blip format is not supported; run pw2casino with'// &
         ' blip_convert = .false., see README.md)')
      read(u, '(a)')
      allocate(gv(3,ng), mill(3,ng))
      do ig = 1, ng
         read(u, *) gv(:,ig)
         do j = 1, 3
            x(j) = dot_product(a(:,j), gv(:,ig))/(2.0_dp*pi)
         end do
         mill(:,ig) = nint(x)
         if (maxval(abs(x - mill(:,ig))) > 1.0e-4_dp) call bee_error( &
            'pwfn_header', 'G-vectors are not reciprocal-lattice vectors')
      end do
      call find_line(u, 'number of k-points')
      read(u, *) nkf
   end subroutine pwfn_header

   !> calculation = 'dipole': interband matrix elements from QE's
   !> pwfn.data (see dipole_block for the formulas). Output d_out, read by
   !> tddft with dipole_format = 'blocks': for k = 1..nk, n = 1..nb,
   !> m = 1..nb three lines "(re,im)" for x, y, z.
   !> Also written: band_energies.dat (eV), kpoints_pwfn.dat (1/bohr).
   subroutine pwfn_dipoles(pwfn, d_out, kind, ng_max, spin, nbnd_out, tol)
      character(len=*), intent(in) :: pwfn, d_out, kind
      integer,          intent(in) :: ng_max, spin, nbnd_out
      real(dp),         intent(in) :: tol
      real(dp),    allocatable :: gv(:,:), e(:), es(:), gk(:,:)
      integer,     allocatable :: mill(:,:)
      complex(dp), allocatable :: c(:), cb(:,:)
      real(dp) :: a(3,3), kv(3), pmax
      integer  :: u, uo, ub, uk, ng, ngu, nkf, ik, kk, nup, ndn, nsp, nb, &
                  is, ib, jb, j, ig, ios
      character(len=12) :: c1, c2
      if (.not. ionode) return
      call pwfn_header(pwfn, u, a, gv, mill, ng, nkf)
      ngu = ng
      if (ng_max > 0) ngu = min(ng, ng_max)
      write(stdout,'(a,i0,a,i0,a,i0,a)') ' pwfn: ', nkf, ' k-points, ', &
         ng, ' G-vectors (', ngu, ' used)'
      write(stdout,'(a)') ' dipole matrix: '//trim(kind)
      allocate(c(ng), gk(3,ngu))
      uo = open_new(d_out)
      ub = open_new('band_energies.dat')
      uk = open_new('kpoints_pwfn.dat')
      pmax = 0.0_dp
      do ik = 1, nkf
         call find_line(u, 'k-point #')
         read(u, *) kk, nup, ndn, kv
         nsp = 1
         if (ndn > 0) nsp = 2
         if (spin > nsp) call bee_error('pwfn_dipoles', 'psi_spin = 2 but '// &
                                        'the run is not spin polarised')
         nb = nup
         if (nbnd_out > 0) nb = nbnd_out
         if (nb > nup) call bee_error('pwfn_dipoles', 'nbnd_file is larger '// &
                                      'than the number of bands in '//trim(pwfn))
         if (allocated(cb)) deallocate(cb, e, es)
         allocate(cb(ngu,nb), e(nup), es(nup))
         write(uk,'(3es24.15)') kv
         do is = 1, nsp
            do ib = 1, nup
               call find_line(u, 'band, spin, eigenvalue')
               read(u, *) jb, j, e(ib)
               call find_line(u, 'eigenvectors coefficients')
               do ig = 1, ng
                  read(u, *, iostat=ios) c(ig)
                  if (ios /= 0) call bee_error('pwfn_dipoles', 'bad coefficient'// &
                                               ' line in '//trim(pwfn))
               end do
               if (is /= spin) cycle
               es(ib) = e(ib)
               if (ib <= nb) cb(:,ib) = c(1:ngu)
            end do
         end do
         write(ub,'(10000f16.8)') hartree_ev*es
         do ig = 1, ngu
            gk(:,ig) = gv(:,ig) + kv
         end do
         call dipole_block(uo, kind, tol, gk, gv(:,1:ngu), cb, es(1:nb), pmax)
      end do
      close(uk); close(ub); close(uo); close(u)
      write(c1,'(i0)') nkf; write(c2,'(i0)') nb
      write(stdout,'(a)') ' written '//trim(d_out)//' ('//trim(c1)// &
         ' k-points x '//trim(c2)//'^2 band pairs), band_energies.dat, kpoints_pwfn.dat'
      write(stdout,'(a,es12.4)') ' largest |D| = ', pmax
   end subroutine pwfn_dipoles

   !> Dipole matrix of one k-point, written to unit uo as three lines
   !> "(re,im)" (x, y, z) per pair n = 1..nb (outer), m = 1..nb.
   !> With kg = k + G (1/bohr) and sum_G |C|^2 = 1:
   !>   p_nm(k) = <n k| -i grad |m k> = sum_G conj(C_n(G)) C_m(G) (k + G)
   !> and, according to kind:
   !>   'position': r_nm = -i p_nm / (e_n - e_m)  (bohr; Hartree energies),
   !>               0 for n = m and for |e_n - e_m| < tol (eV)
   !>   'momentum': p_nm                          (1/bohr)
   !>   'nabla'   : <n|grad|m> = i p_nm           (1/bohr)
   !>   'legacy'  : sum_G conj(C_n) C_m G / (e_m - e_n)^2, n /= m
   !>               (the formula of the original BEE_dipoles.f90; uses gv)
   !> [H, r] = -i p (atomic units) holds for a local potential. With vnl, the
   !> matrix elements of i[V_nl, r] (bee_pseudo), p is replaced by the
   !> velocity v = p + i[V_nl, r] in all forms but 'legacy'. uv (> 0): unit
   !> to which v (or p) is written in the layout of dipole_file. uo = 0: no
   !> dipole output.
   subroutine dipole_block(uo, kind, tol, kg, gv, cb, es, pmax, vnl, uv)
      integer,          intent(in)    :: uo
      character(len=*), intent(in)    :: kind
      real(dp),         intent(in)    :: tol, kg(:,:), gv(:,:), es(:)
      complex(dp),      intent(in)    :: cb(:,:)
      real(dp),         intent(inout) :: pmax
      complex(dp), optional, intent(in) :: vnl(:,:,:)
      integer,     optional, intent(in) :: uv
      complex(dp), allocatable :: p(:,:,:), d(:,:,:), c(:)
      real(dp) :: de
      integer  :: nb, n, m, j
      nb = size(cb, 2)
      allocate(p(nb,nb,3), d(nb,nb,3), c(size(cb,1)))
      do j = 1, 3
         do m = 1, nb
            if (kind == 'legacy') then
               c = gv(j,:)*cb(:,m)
            else
               c = kg(j,:)*cb(:,m)
            end if
            do n = 1, nb
               p(n,m,j) = dot_product(cb(:,n), c)   ! conjg(cb) . c
            end do
         end do
      end do
      if (present(vnl) .and. kind /= 'legacy') p = p + vnl
      if (present(uv)) then
         if (uv /= 0) call write_blocks(uv, p)
      end if
      if (uo == 0) return
      d = zero
      do m = 1, nb
         do n = 1, nb
            de = es(n) - es(m)
            select case (kind)
            case ('position')
               if (n /= m .and. abs(de)*hartree_ev > tol) d(n,m,:) = -zi*p(n,m,:)/de
            case ('momentum')
               d(n,m,:) = p(n,m,:)
            case ('nabla')
               d(n,m,:) = zi*p(n,m,:)
            case ('legacy')
               if (n /= m .and. abs(de)*hartree_ev > tol) d(n,m,:) = p(n,m,:)/de**2
            end select
         end do
      end do
      pmax = max(pmax, maxval(abs(d)))
      call write_blocks(uo, d)
   contains
      subroutine write_blocks(u, a)
         integer,     intent(in) :: u
         complex(dp), intent(in) :: a(:,:,:)
         integer :: i1, i2, i3
         do i1 = 1, nb
            do i2 = 1, nb
               do i3 = 1, 3
                  write(u,'("(",es24.15e3,",",es24.15e3,")")') &
                     real(a(i1,i2,i3)), aimag(a(i1,i2,i3))
               end do
            end do
         end do
      end subroutine write_blocks
   end subroutine dipole_block

   !> Advance unit u to just after the next line containing key
   !> (case-insensitive).
   subroutine find_line(u, key)
      integer,          intent(in) :: u
      character(len=*), intent(in) :: key
      character(len=512) :: line
      integer :: ios
      do
         read(u, '(a)', iostat=ios) line
         if (ios /= 0) call bee_error('pwfn', 'line "'//key// &
                                      '" not found')
         if (index(to_lower(line), key) > 0) return
      end do
   end subroutine find_line

end module bee_qe
