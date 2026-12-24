!> Interface to exciting: calculation = 'import_exciting'.
!>
!> Reads the directory of an exciting BSE run (exciting_dir, momentum
!> transfer 0) and writes the same files as calculation = 'import', so
!> that every later BEE step runs as with Quantum ESPRESSO:
!>   weight_file, kpoints_file, band_energies.dat, energy_file,
!>   energy_v_file, dipole_file, velocity_output_file, and with
!>   exciting_file also psi_file and density_file.
!>
!> Files read (all bands are numbered as in exciting, spin unpolarised):
!>   LATTICE.OUT         lattice vectors (bohr)
!>   KPOINTS_QMT001.OUT  k-points of the <xs> run: ngridk shifted by vkloff
!>   EIGVAL_QMT001.OUT   Kohn-Sham energies (Hartree) and occupations
!>   PMAT_XS.OUT         p_nm(k) = <n k|-i nabla|m k>, one record per k:
!>                       vkl(3), nstsv, p(3,nstsv,nstsv). exciting is all
!>                       electron, so p has no non-local correction.
!>   exciting_file       HDF5 file of the task fastBSE_groundstate_properties
!>                       (h5fname of the input), group groundstate_properties:
!>                       u, the periodic part of the states on the grid ngridr
!>                       (norm 1 in the cell), eigen_energies (GW energies if
!>                       the BSE run used them), lattice_vectors, ngridr,
!>                       band_list
!> The BSE k mesh may have any shift. It must be the full mesh (exciting
!> does this by default in <xs>); its order (k1 fastest) is kept, and the
!> column "exciting k" of kpoints_file numbers the k-points as exciting.
!>
!> A left-handed cell (as exciting's fcc examples) is made right-handed by
!> exchanging a2 and a3, together with n2, n3 and the crystal coordinates.
module bee_exciting
   use iso_c_binding, only: c_int, c_int64_t
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io,      only: open_new, open_old
   use bee_hdf5
   use bee_qe,      only: qe_grid, grid_setup, psi_open, report_norms, dipole_block
   use bee_density, only: run_density
   implicit none
   private
   public :: run_import_exciting

   character(len=*), parameter :: grp = 'groundstate_properties/'

contains

   subroutine run_import_exciting()
      real(dp),    allocatable :: xk(:,:), kc(:,:), eks(:,:), occ(:,:), e(:,:)
      complex(dp), allocatable :: p(:,:,:), c0(:,:)
      real(dp) :: a(3,3), kg0(3,1), pmax, nmin, nmax, gap, sync, alat
      integer  :: ax(3), nr(3), mesh(3), nst, nb, b0, ik, i, u, uk, ub, ud, uv, up
      integer(c_int64_t) :: f
      logical  :: with_h5
      type(qe_grid)  :: g
      character(len=64) :: c1

      with_h5 = len_trim(exciting_file) > 0
      call read_kpoints(path('KPOINTS_QMT001.OUT'), xk, kc)
      nk = size(xk, 2)
      call read_eigval(path('EIGVAL_QMT001.OUT'), xk, eks, occ)
      nst = size(eks, 1)
      call read_lattice(path('LATTICE.OUT'), a)

      ! bands b0+1..b0+nb of exciting are bands 1..nb of the BEE files
      b0 = 0
      nb = nst
      nr = 0
      if (with_h5) then
         f = h5_open(path(exciting_file))
         call read_h5_header(f, nst, a, nr, b0, nb, e)
         if (nbnd_file > 0) nb = min(nb, nbnd_file)
         write_density = write_density .and. b0 == 0
      else
         if (nbnd_file > 0) nb = nbnd_file
         call require(nb <= nst, 'nbnd_file is larger than the number of bands'// &
                      ' in EIGVAL_QMT001.OUT')
         allocate(e(nb, nk))
         e = eks(1:nb, :)
         write_psi = .false.
         write_density = .false.
      end if
      write_density = write_density .and. write_psi
      nbnd_file = nb
      call require(ic <= nb .and. iv <= nb, 'iv or ic larger than the number of bands')

      ! occupied bands: the same number at every k-point, two electrons each
      call require(all(abs(occ - 2.0_dp) < 1.0e-6_dp .or. abs(occ) < 1.0e-6_dp), &
         'the occupations of EIGVAL_QMT001.OUT are not 0 or 2: metals,'// &
         ' spin-polarised and spin-orbit runs are not supported yet')
      n_occ = count(occ(:,1) > 1.0_dp)
      do ik = 1, nk
         call require(count(occ(:,ik) > 1.0_dp) == n_occ, &
                      'the number of occupied bands changes with k')
      end do
      n_occ = n_occ - b0
      call require(n_occ >= 1 .and. n_occ < nb, 'the bands of the import must hold'// &
                   ' occupied and empty states')

      ! right-handed cell
      ax = [1, 2, 3]
      if (determinant(a) < 0.0_dp) ax = [1, 3, 2]
      a = a(:, ax); xk = xk(ax, :); nr = nr(ax)
      a1 = a(:,1); a2 = a(:,2); a3 = a(:,3)
      alat = norm2(a1)
      do ik = 1, nk                         ! kc must be the Cartesian xk
         do i = 1, 3
            call require(abs(dot_product(a(:,i), kc(:,ik)) - 2.0_dp*pi*xk(i,ik)) < 1.0e-5_dp, &
               'the k-points do not fit the lattice vectors')
         end do
      end do
      call find_mesh(xk, mesh)
      if (with_h5) then
         n1 = nr(1); n2 = nr(2); n3 = nr(3)
      end if

      if (ionode) then
         write(stdout,'(a)') ' exciting directory: '//trim(exciting_dir)
         write(c1,'(i0," x ",i0," x ",i0)') mesh
         write(stdout,'(a,i0,a,3f10.6)') ' full mesh '//trim(c1)//', ', nk, &
            ' k-points, first k-point (crystal):', xk(:,1)
         if (ax(2) == 3) write(stdout,'(a)') ' left-handed cell: a2 and a3 of'// &
            ' exciting are exchanged (also n2, n3 and the crystal coordinates)'
         write(stdout,'(a,i0,a,i0,a,i0,a)') ' bands 1..', nb, ' = bands ', b0 + 1, &
            '..', b0 + nb, ' of exciting'
         gap = minval(e(n_occ+1,:)) - maxval(e(n_occ,:))
         write(stdout,'(a,i0,a,f10.4,a)') ' gap above band ', n_occ, ' = ', &
            gap*hartree_ev, ' eV'
         if (with_h5) write(stdout,'(a,f10.6,a)') ' largest |E(HDF5) - E(Kohn-Sham)| =', &
            maxval(abs(e(1:nb,:) - eks(b0+1:b0+nb,:)))*hartree_ev, ' eV'

         ! ---- k-points, weights, energies
         u  = open_new(weight_file)
         uk = open_new(kpoints_file)
         ub = open_new('band_energies.dat')
         write(uk,'(a)') '#  ik   k (1/bohr, Cartesian)                 '// &
            '        k (crystal)                     exciting k  symmetry  time rev.'
         do ik = 1, nk
            write(u,'(3f18.10,f20.12)') kc(:,ik)*alat/(2.0_dp*pi), 2.0_dp/nk
            write(uk,'(i6,3f14.8,3x,3f12.8,i10,i8,l8)') ik, kc(:,ik), xk(:,ik), ik, 1, .false.
            write(ub,'(10000f16.8)') hartree_ev*e(1:nb,ik)
         end do
         close(u); close(uk); close(ub)
         if (ic > 0) call write_band(energy_file, e(ic,:))
         if (iv > 0 .and. len_trim(energy_v_file) > 0) call write_band(energy_v_file, e(iv,:))
         write(stdout,'(a)') ' written '//trim(weight_file)//', '//trim(kpoints_file)// &
            ', band_energies.dat'

         ! ---- dipoles and velocities. The Kohn-Sham energies belong to p:
         ! r_nm = -i p_nm/(e_n - e_m) also when the band energies are from GW.
         ud = 0; uv = 0
         if (write_dipole) ud = open_new(dipole_file)
         if (write_velocity) uv = open_new(velocity_output_file)
         if (write_dipole .or. write_velocity) then
            ! no plane waves in dipole_block: all of p comes from PMAT_XS.OUT
            allocate(p(nb, nb, 3), c0(1, nb))
            kg0 = 0.0_dp; c0 = zero
            pmax = 0.0_dp
            do ik = 1, nk
               call read_pmat(path('PMAT_XS.OUT'), ik, nst, xk(ax,ik), b0, p)
               call dipole_block(ud, dipole_kind, dipole_tol, kg0, kg0, c0, &
                                 eks(b0+1:b0+nb,ik), pmax, vnl=p, uv=uv)
            end do
         end if
         if (write_dipole) then
            close(ud)
            write(stdout,'(a,es12.4)') ' written '//trim(dipole_file)//' ('// &
               trim(dipole_kind)//'), largest |D| =', pmax
         end if
         if (write_velocity) then
            close(uv)
            write(stdout,'(a)') ' written '//trim(velocity_output_file)//' (velocity matrix)'
         end if

         ! ---- wavefunctions, one k-point at a time
         if (write_psi) then
            call grid_setup(n1, n2, n3, a1, a2, a3, g)
            up = psi_open(psi_file, psi_format, nk, nb, g)
            nmin = huge(1.0_dp); nmax = 0.0_dp
            do ik = 1, nk
               call write_u(f, up, g, xk(:,ik), ik, nb, ax(2) == 3, nmin, nmax)
            end do
            close(up)
            write(stdout,'(a,i0,a,i0,a)') ' written '//trim(psi_file)//' (', nk, &
               ' k-points x ', nb, ' bands, '//trim(psi_format)//')'
            call report_norms(nmin, nmax, psi_normalize)
            if (.not. psi_normalize .and. max(nmax - 1.0_dp, 1.0_dp - nmin) > 0.01_dp) &
               write(stdout,'(a)') ' WARNING: grid norms differ from 1 by more than 1 %:'// &
                  ' use a denser ngridr in the <fastBSE> element of exciting'
         end if
      end if
      if (with_h5) call h5_close(f)

      ! wait until rank 0 has written the files (an all-reduce is a barrier)
      sync = 0.0_dp
      call para_sum(sync)
      if (write_density) call run_density()

      if (ionode) then
         if (.not. write_psi) write(stdout,'(a)') ' no wavefunctions and no density'// &
            ' (they need exciting_file and write_psi = .true.)'
         if (write_psi .and. b0 > 0) write(stdout,'(a)') ' no density: the HDF5 file'// &
            ' does not hold all occupied bands'
         write(stdout,'(a)') ' ---- values for the inputs of the next steps ----'
         write(stdout,'(a,i0)')  '   nk = ', nk
         if (write_psi) write(stdout,'(a,i0,a,i0,a,i0)') '   n1 = ', n1, ', n2 = ', n2, &
            ', n3 = ', n3
         write(stdout,'(a,i0)') '   nbnd_file = ', nb
         write(stdout,'(a,3(f20.12,","))') '   a1 = ', a1
         write(stdout,'(a,3(f20.12,","))') '   a2 = ', a2
         write(stdout,'(a,3(f20.12,","))') '   a3 = ', a3
         write(stdout,'(a,i0)') '   n_occ = ', n_occ
      end if
   end subroutine run_import_exciting

   function path(name) result(s)
      character(len=*), intent(in)  :: name
      character(len=:), allocatable :: s
      s = trim(exciting_dir)//'/'//trim(name)
   end function path

   subroutine write_band(fname, eb)
      character(len=*), intent(in) :: fname
      real(dp),         intent(in) :: eb(:)
      integer :: u
      u = open_new(fname)
      write(u,'(es24.15)') eb
      close(u)
      write(stdout,'(a)') ' written '//trim(fname)//' (Hartree)'
   end subroutine write_band

   !> KPOINTS_QMT001.OUT: a line with nkpt, then ik, k (crystal), k (1/bohr,
   !> Cartesian), weight, number of plane waves.
   subroutine read_kpoints(fname, xk, kc)
      character(len=*),      intent(in)  :: fname
      real(dp), allocatable, intent(out) :: xk(:,:), kc(:,:)
      real(dp) :: w
      integer  :: u, n, ik, i, ios
      u = open_old(fname)
      read(u, *, iostat=ios) n
      call require(ios == 0, 'cannot read the number of k-points of '//fname)
      allocate(xk(3,n), kc(3,n))
      do ik = 1, n
         read(u, *, iostat=ios) i, xk(:,ik), kc(:,ik), w
         call require(ios == 0 .and. i == ik, 'bad k-point line in '//fname)
         call require(abs(w*n - 1.0_dp) < 1.0e-6_dp, 'the k-points of '//fname// &
            ' have different weights: BEE needs the full mesh (reducek = "false"'// &
            ' in the <xs> element)')
      end do
      close(u)
   end subroutine read_kpoints

   !> EIGVAL_QMT001.OUT: energies (Hartree) and occupations of all states.
   subroutine read_eigval(fname, xk, e, occ)
      character(len=*),      intent(in)  :: fname
      real(dp),              intent(in)  :: xk(:,:)
      real(dp), allocatable, intent(out) :: e(:,:), occ(:,:)
      real(dp) :: x(3)
      integer  :: u, n, nst, ik, i, j, ios
      u = open_old(fname)
      read(u, *, iostat=ios) n
      if (ios == 0) read(u, *, iostat=ios) nst
      call require(ios == 0 .and. n == size(xk, 2), 'the number of k-points of '// &
                   fname//' differs from KPOINTS_QMT001.OUT')
      allocate(e(nst,n), occ(nst,n))
      do ik = 1, n
         read(u, *, iostat=ios) i, x                 ! skips empty lines
         call require(ios == 0 .and. i == ik, 'bad k-point line in '//fname)
         call require(all(abs(x - xk(:,ik)) < 1.0e-6_dp), 'the k-points of '// &
                      fname//' differ from KPOINTS_QMT001.OUT')
         read(u, '(a)')                              ! "(state, eigenvalue ..."
         do j = 1, nst
            read(u, *, iostat=ios) i, e(j,ik), occ(j,ik)
            call require(ios == 0 .and. i == j, 'bad band line in '//fname)
         end do
      end do
      close(u)
   end subroutine read_eigval

   !> The first three lines "vector ai : x y z" of LATTICE.OUT.
   subroutine read_lattice(fname, a)
      character(len=*), intent(in)  :: fname
      real(dp),         intent(out) :: a(3,3)
      character(len=256) :: line
      integer :: u, i, ios
      u = open_old(fname)
      i = 0
      do while (i < 3)
         read(u, '(a)', iostat=ios) line
         call require(ios == 0, 'no lattice vectors in '//fname)
         if (index(line, 'vector a') == 0) cycle
         i = i + 1
         read(line(index(line, ':')+1:), *, iostat=ios) a(:,i)
         call require(ios == 0, 'cannot read a lattice vector of '//fname)
      end do
      close(u)
   end subroutine read_lattice

   !> Grid, bands and energies of the HDF5 file. a (from LATTICE.OUT, ten
   !> digits) is replaced by the stored vectors.
   subroutine read_h5_header(f, nst, a, nr, b0, nb, e)
      integer(c_int64_t),    intent(in)    :: f
      integer,               intent(in)    :: nst
      real(dp),              intent(inout) :: a(3,3)
      integer,               intent(out)   :: nr(3), b0, nb
      real(dp), allocatable, intent(out)   :: e(:,:)
      real(dp), allocatable :: x(:)
      integer,  allocatable :: d(:)
      integer(c_int), allocatable :: iv1(:,:)
      real(dp) :: ah(3,3)
      integer  :: i
      call require(h5_has(f, 'groundstate_properties'), trim(exciting_file)// &
         ' has no group groundstate_properties: add the task'// &
         ' fastBSE_groundstate_properties to the <plan> of exciting')
      call h5_read_real(f, grp//'lattice_vectors', x, d)
      ah = reshape(x, [3, 3])
      call require(all(abs(ah - a) < 1.0e-6_dp), 'the lattice vectors of '// &
                   trim(exciting_file)//' and LATTICE.OUT differ')
      a = ah
      call h5_read_real(f, grp//'eigen_energies', x, d)
      call require(d(2) == nk, trim(exciting_file)//' and KPOINTS_QMT001.OUT hold'// &
                   ' different numbers of k-points')
      nb = d(1)
      e  = reshape(x, d(1:2))
      allocate(iv1(max(3, nb), 1))
      call h5_read_int2(f, grp//'ngridr', iv1)
      nr = iv1(1:3, 1)
      call h5_read_int2(f, grp//'band_list', iv1)
      b0 = iv1(1,1) - 1
      do i = 1, nb
         call require(iv1(i,1) == b0 + i, 'the bands of '//trim(exciting_file)// &
                      ' are not consecutive')
      end do
      call require(b0 + nb <= nst, trim(exciting_file)//' holds more bands than'// &
                   ' EIGVAL_QMT001.OUT')
   end subroutine read_h5_header

   !> p(n,m,:) = <n k|-i nabla|m k> of bands b0+1..b0+size(p,1) from record
   !> ik of PMAT_XS.OUT (direct access file, read as a stream).
   subroutine read_pmat(fname, ik, nst, xk, b0, p)
      character(len=*), intent(in)  :: fname
      integer,          intent(in)  :: ik, nst, b0
      real(dp),         intent(in)  :: xk(3)      !< crystal, axes of exciting
      complex(dp),      intent(out) :: p(:,:,:)
      complex(dp), allocatable :: q(:,:,:)
      real(dp)    :: x(3)
      integer(i4) :: n
      integer(i8) :: rl
      integer     :: u, ios, i, nb
      open(newunit=u, file=fname, access='stream', form='unformatted', &
           status='old', action='read', iostat=ios)
      call require(ios == 0, 'cannot open '//fname//' (task writepmatxs of exciting)')
      rl = 28_i8 + 48_i8*int(nst, i8)**2
      read(u, pos=(ik - 1)*rl + 1, iostat=ios) x, n
      call require(ios == 0 .and. n == nst, fname//' does not hold the bands of'// &
                   ' EIGVAL_QMT001.OUT')
      call require(all(abs(x - xk) < 1.0e-6_dp), 'the k-points of '//fname// &
                   ' differ from KPOINTS_QMT001.OUT')
      allocate(q(3, nst, nst))
      read(u, iostat=ios) q
      call require(ios == 0, fname//' is incomplete')
      close(u)
      nb = size(p, 1)
      do i = 1, 3
         p(:,:,i) = q(i, b0+1:b0+nb, b0+1:b0+nb)
      end do
   end subroutine read_pmat

   !> All bands of k-point ik: psi = exp(ik.r) u, or u for psi_phase =
   !> 'periodic'. In exciting, point (j1,j2,j3), j = 0..n-1,
   !> sits at j/n and j1 runs fastest; in BEE, i = 1..n sits at i/n, i3
   !> fastest. u is periodic, so i = n is j = 0.
   subroutine write_u(f, uo, g, xk, ik, nb, swapped, nmin, nmax)
      integer(c_int64_t), intent(in)    :: f
      integer,            intent(in)    :: uo, ik, nb
      type(qe_grid),      intent(in)    :: g
      real(dp),           intent(in)    :: xk(3)     !< crystal
      logical,            intent(in)    :: swapped   !< a2, a3 exchanged
      real(dp),           intent(inout) :: nmin, nmax
      complex(dp), allocatable :: psi(:,:,:)
      real(dp),    allocatable :: x(:)
      integer,     allocatable :: d(:)
      real(dp)    :: nrm
      complex(dp) :: ph
      integer     :: ib, i1, i2, i3, j1, j2, j3
      integer(i8) :: l
      call h5_read_slice(f, grp//'u', ik, x, d)         ! (re/im, ir, ib) of one k
      call require(size(d) == 4 .and. d(1) == 2 .and. d(2) == g%nr, 'u of '// &
                   trim(exciting_file)//' does not fit the grid ngridr')
      allocate(psi(g%n3, g%n2, g%n1))
      do ib = 1, nb
         do i1 = 1, g%n1
            j1 = mod(i1, g%n1)
            do i2 = 1, g%n2
               j2 = mod(i2, g%n2)
               do i3 = 1, g%n3
                  j3 = mod(i3, g%n3)
                  if (swapped) then
                     l = j1 + g%n1*(j3 + int(g%n3, i8)*j2)
                  else
                     l = j1 + g%n1*(j2 + int(g%n2, i8)*j3)
                  end if
                  l = 2*(l + g%nr*int(ib - 1, i8))
                  ph = (1.0_dp, 0.0_dp)
                  if (psi_phase == 'bloch') ph = exp(zi*2.0_dp*pi*(xk(1)*i1/g%n1 &
                                                    + xk(2)*i2/g%n2 + xk(3)*i3/g%n3))
                  psi(i3,i2,i1) = ph*cmplx(x(l+1), x(l+2), dp)
               end do
            end do
         end do
         nrm = g%dv*sum(abs(psi)**2)
         nmin = min(nmin, nrm); nmax = max(nmax, nrm)
         if (psi_normalize) psi = psi/sqrt(nrm)
         if (psi_format == 'binary') then
            write(uo) psi
         else
            write(uo,'("(",es24.15e3,",",es24.15e3,")")') psi
         end if
      end do
   end subroutine write_u

   !> Number of different coordinates along each axis (modulo 1).
   subroutine find_mesh(xk, mesh)
      real(dp), intent(in)  :: xk(:,:)
      integer,  intent(out) :: mesh(3)
      real(dp) :: s(size(xk,2))
      integer  :: i, k, l
      do i = 1, 3
         mesh(i) = 0
         do k = 1, size(xk, 2)
            do l = 1, mesh(i)
               if (abs(s(l) - xk(i,k) - anint(s(l) - xk(i,k))) < 1.0e-5_dp) exit
            end do
            if (l > mesh(i)) then
               mesh(i) = l
               s(l) = xk(i,k)
            end if
         end do
      end do
      call require(product(mesh) == size(xk, 2), 'the k-points of exciting are not'// &
                   ' a full uniform mesh')
   end subroutine find_mesh

   pure real(dp) function determinant(a)
      real(dp), intent(in) :: a(3,3)
      determinant = a(1,1)*(a(2,2)*a(3,3) - a(3,2)*a(2,3)) &
                  - a(1,2)*(a(2,1)*a(3,3) - a(3,1)*a(2,3)) &
                  + a(1,3)*(a(2,1)*a(3,2) - a(3,1)*a(2,2))
   end function determinant

   subroutine require(ok, msg)
      logical,          intent(in) :: ok
      character(len=*), intent(in) :: msg
      if (.not. ok) call bee_error('import_exciting', msg)
   end subroutine require

end module bee_exciting
