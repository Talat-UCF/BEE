!> Reader of the Quantum ESPRESSO save directory (prefix.save/), the
!> output of pw.x (QE 6.x and 7.x):
!>   data-file-schema.xml   cell, reciprocal lattice, FFT grid, k-points,
!>                          weights and band energies
!>   wfcN.hdf5 or wfcN.dat  plane-wave coefficients and Miller indices of
!>                          k-point N (wfcupN/wfcdwN for lsda)
!> Only the <output> part of the XML file is used. The XML reader is a
!> small tag scanner written for this file (no XML library needed).
!> HDF5 files need BEE built with HDF5=yes (module bee_hdf5).
!>
!> Also the k-point mesh: BEE works on the full uniform Monkhorst-Pack
!> mesh (all nk1 x nk2 x nk3 points, equal weights). kmesh_crystal
!> generates it in the order of QE's automatic grid; check_full_mesh
!> verifies that the save directory holds exactly that mesh.
module bee_qe_save
   use iso_c_binding, only: c_int, c_int64_t, c_double
   use bee_kinds
   use bee_parallel, only: bee_error
   use bee_io,       only: to_lower
   use bee_hdf5
   implicit none
   private
   public :: qe_save_read, qe_read_wfc, kmesh_crystal, check_full_mesh, &
             k_cart_to_crystal

   type, public :: qe_save
      character(len=256) :: dir = ' '
      real(dp) :: alat = 0.0_dp
      real(dp) :: avec(3,3) = 0.0_dp      !< a1, a2, a3 (bohr), columns
      real(dp) :: bvec(3,3) = 0.0_dp      !< b1, b2, b3 (1/bohr, 2 pi incl.)
      integer  :: nr(3) = 0               !< FFT grid of the density
      integer  :: nks = 0, nbnd = 0, nspin = 1
      logical  :: lsda = .false., noncolin = .false., gamma_only = .false.
      real(dp) :: nelec = 0.0_dp
      integer  :: mp(3) = 0, mp_shift(3) = 0  !< Monkhorst-Pack mesh (0 = list)
      integer  :: nsym = 0
      character(len=4) :: wfc_ext = ' '   !< 'hdf5' or 'dat'
      real(dp), allocatable :: xk(:,:)    !< k-points (1/bohr), Cartesian
      real(dp), allocatable :: wk(:)      !< weights as in QE (sum 2 or 1)
      real(dp), allocatable :: et(:,:,:)  !< energies (Hartree): band, k, spin
   end type qe_save

contains

   !> Read data-file-schema.xml of the save directory dir.
   subroutine qe_save_read(dir, s)
      character(len=*), intent(in)  :: dir
      type(qe_save),    intent(out) :: s
      character(len=:), allocatable :: x
      character(len=:), allocatable :: c, open_tag
      integer :: p, p0, ik, nbe, j
      real(dp) :: tpiba
      real(dp), allocatable :: e(:)
      logical :: ex

      s%dir = dir
      call read_whole_file(trim(dir)//'/data-file-schema.xml', x)
      p0 = index(x, '<output>')
      if (p0 == 0) call bee_error('qe_save_read', 'no <output> section in '// &
         trim(dir)//'/data-file-schema.xml (did pw.x finish?)')

      p = p0
      call get_tag(x, 'atomic_structure', p, c, open_tag)
      s%alat = real_attr(open_tag, 'alat')
      do j = 1, 3
         p = p0
         call get_tag(x, 'a'//achar(48 + j), p, c)
         read(c, *) s%avec(:,j)
      end do
      p = p0
      call get_tag(x, 'gamma_only', p, c)
      s%gamma_only = to_lower(adjustl(c)) == 'true'
      p = p0
      call get_tag(x, 'fft_grid', p, c, open_tag)
      s%nr = [int_attr(open_tag, 'nr1'), int_attr(open_tag, 'nr2'), &
              int_attr(open_tag, 'nr3')]
      tpiba = 2.0_dp*pi/s%alat
      do j = 1, 3
         p = index(x(p0:), '<reciprocal_lattice>') + p0 - 1
         call get_tag(x, 'b'//achar(48 + j), p, c)
         read(c, *) s%bvec(:,j)
      end do
      s%bvec = tpiba*s%bvec
      p = p0
      if (find_tag(x, 'nsym', p)) then
         call get_tag(x, 'nsym', p, c)
         read(c, *) s%nsym
      end if

      p = index(x(p0:), '<band_structure>') + p0 - 1
      if (p < p0) call bee_error('qe_save_read', 'no <band_structure> in the XML file')
      p0 = p
      call get_tag(x, 'lsda', p, c)
      s%lsda = to_lower(adjustl(c)) == 'true'
      p = p0
      call get_tag(x, 'noncolin', p, c)
      s%noncolin = to_lower(adjustl(c)) == 'true'
      s%nspin = 1
      if (s%lsda) s%nspin = 2
      p = p0
      if (s%lsda) then
         call get_tag(x, 'nbnd_up', p, c)
      else
         call get_tag(x, 'nbnd', p, c)
      end if
      read(c, *) s%nbnd
      p = p0
      call get_tag(x, 'nelec', p, c)
      read(c, *) s%nelec
      p = p0
      if (find_tag(x, 'monkhorst_pack', p)) then
         call get_tag(x, 'monkhorst_pack', p, c, open_tag)
         s%mp = [int_attr(open_tag, 'nk1'), int_attr(open_tag, 'nk2'), &
                 int_attr(open_tag, 'nk3')]
         s%mp_shift = [int_attr(open_tag, 'k1'), int_attr(open_tag, 'k2'), &
                       int_attr(open_tag, 'k3')]
      end if
      p = p0
      call get_tag(x, 'nks', p, c)
      read(c, *) s%nks

      nbe = s%nbnd*s%nspin
      allocate(s%xk(3,s%nks), s%wk(s%nks), s%et(s%nbnd,s%nks,s%nspin), e(nbe))
      do ik = 1, s%nks
         call get_tag(x, 'k_point', p, c, open_tag)
         s%wk(ik) = real_attr(open_tag, 'weight')
         read(c, *) s%xk(:,ik)
         call get_tag(x, 'eigenvalues', p, c)
         read(c, *) e
         s%et(:,ik,1) = e(1:s%nbnd)
         if (s%lsda) s%et(:,ik,2) = e(s%nbnd+1:nbe)
      end do
      s%xk = tpiba*s%xk

      inquire(file=trim(dir)//'/'//wfc_name(s, 1, 1)//'.hdf5', exist=ex)
      if (ex) then
         s%wfc_ext = 'hdf5'
         if (.not. h5_available()) call bee_error('qe_save_read', 'the '// &
            'wavefunctions in '//trim(dir)//' are HDF5 files (QE built with'// &
            ' HDF5) but BEE was built without HDF5: rebuild with'// &
            ' "make HDF5=yes" (see INSTALL.md)')
      else
         inquire(file=trim(dir)//'/'//wfc_name(s, 1, 1)//'.dat', exist=ex)
         if (.not. ex) call bee_error('qe_save_read', 'no wavefunction files '// &
            '(wfc1.hdf5 or wfc1.dat) in '//trim(dir))
         s%wfc_ext = 'dat'
      end if
   end subroutine qe_save_read

   !> File name (without extension) of the wavefunctions of k-point ik.
   function wfc_name(s, ik, ispin) result(name)
      type(qe_save), intent(in) :: s
      integer,       intent(in) :: ik, ispin
      character(len=:), allocatable :: name
      character(len=12) :: c
      write(c,'(i0)') ik
      if (s%lsda) then
         if (ispin == 1) then
            name = 'wfcup'//trim(c)
         else
            name = 'wfcdw'//trim(c)
         end if
      else
         name = 'wfc'//trim(c)
      end if
   end function wfc_name

   !> Bands 1..nb of k-point ik (spin channel ispin): Miller indices
   !> mill(3, ngw) (G = sum_j mill(j) b_j) and coefficients c(ngw*npol, nb),
   !> normalised as in QE (sum_G |c|^2 = 1).
   subroutine qe_read_wfc(s, ik, ispin, nb, mill, c, npol)
      type(qe_save),            intent(in)  :: s
      integer,                  intent(in)  :: ik, ispin, nb
      integer,     allocatable, intent(out) :: mill(:,:)
      complex(dp), allocatable, intent(out) :: c(:,:)
      integer,                  intent(out) :: npol
      character(len=:), allocatable :: fname
      integer(c_int64_t) :: f
      integer(c_int), allocatable :: m4(:,:)
      real(c_double), allocatable :: r(:,:)
      integer :: igwx, nbf, dims(2), ig, ib, u, ios, ik_, ispin_, ngw
      real(dp) :: xk(3), scalef, b(3,3)
      logical :: gam

      fname = trim(s%dir)//'/'//wfc_name(s, ik, ispin)//'.'//trim(s%wfc_ext)
      if (s%wfc_ext == 'hdf5') then
         f = h5_open(fname)
         igwx = h5_attr_int(f, 'igwx')
         npol = h5_attr_int(f, 'npol')
         nbf  = h5_attr_int(f, 'nbnd')
         if (nb > nbf) call bee_error('qe_read_wfc', 'more bands requested than in '//fname)
         call h5_dims(f, 'MillerIndices', dims)
         if (any(dims /= [3, igwx])) call bee_error('qe_read_wfc', 'unexpected '// &
            'MillerIndices shape in '//fname)
         allocate(m4(3, igwx), r(2*npol*igwx, nb))
         call h5_read_int2(f, 'MillerIndices', m4)
         call h5_read_real2(f, 'evc', r)
         call h5_close(f)
         allocate(mill(3, igwx), c(npol*igwx, nb))
         mill = int(m4)
         do ib = 1, nb
            do ig = 1, npol*igwx
               c(ig, ib) = cmplx(r(2*ig-1, ib), r(2*ig, ib), dp)
            end do
         end do
      else
         open(newunit=u, file=fname, form='unformatted', access='sequential', &
              status='old', action='read', iostat=ios)
         if (ios /= 0) call bee_error('qe_read_wfc', 'cannot open '//fname)
         read(u, iostat=ios) ik_, xk, ispin_, gam, scalef
         if (ios == 0) read(u, iostat=ios) ngw, igwx, npol, nbf
         if (ios == 0) read(u, iostat=ios) b
         if (ios /= 0) call bee_error('qe_read_wfc', 'cannot read the header of '//fname)
         if (nb > nbf) call bee_error('qe_read_wfc', 'more bands requested than in '//fname)
         allocate(mill(3, igwx), c(npol*igwx, nb))
         read(u, iostat=ios) mill
         do ib = 1, nb
            if (ios == 0) read(u, iostat=ios) c(:, ib)
         end do
         if (ios /= 0) call bee_error('qe_read_wfc', 'cannot read '//fname)
         close(u)
         if (abs(scalef - 1.0_dp) > 1.0e-12_dp) c = c*scalef
      end if
   end subroutine qe_read_wfc

   !> Crystal coordinates (units of b1, b2, b3) of a Cartesian k (1/bohr).
   pure function k_cart_to_crystal(s, kv) result(kc)
      type(qe_save), intent(in) :: s
      real(dp),      intent(in) :: kv(3)
      real(dp) :: kc(3)
      integer  :: j
      do j = 1, 3
         kc(j) = dot_product(kv, s%avec(:,j))/(2.0_dp*pi)
      end do
   end function k_cart_to_crystal

   !> Full Monkhorst-Pack mesh in crystal coordinates, in the order of
   !> QE's automatic grid (k3 fastest): k = (i-1)/n + shift/(2n).
   subroutine kmesh_crystal(mesh, shift, kc)
      integer,               intent(in)  :: mesh(3), shift(3)
      real(dp), allocatable, intent(out) :: kc(:,:)
      integer :: i, j, k, n
      allocate(kc(3, product(mesh)))
      n = 0
      do i = 1, mesh(1)
         do j = 1, mesh(2)
            do k = 1, mesh(3)
               n = n + 1
               kc(:,n) = (real([i, j, k] - 1, dp) + 0.5_dp*real(shift, dp)) &
                         /real(mesh, dp)
            end do
         end do
      end do
   end subroutine kmesh_crystal

   !> Check that the k-points of the save directory are exactly the full
   !> mesh (each mesh point once, modulo reciprocal-lattice vectors, equal
   !> weights). imesh(ik) is the position of save k-point ik in the
   !> kmesh_crystal order. Stops with an explanation otherwise.
   subroutine check_full_mesh(s, mesh, shift, imesh)
      type(qe_save),        intent(in)  :: s
      integer,              intent(in)  :: mesh(3), shift(3)
      integer, allocatable, intent(out) :: imesh(:)
      real(dp), parameter :: tol = 1.0e-5_dp
      real(dp) :: kc(3), x(3)
      integer  :: ik, n(3), nfull
      integer, allocatable :: seen(:)
      character(len=64) :: c1, c2
      nfull = product(mesh)
      write(c1,'(i0," x ",i0," x ",i0)') mesh
      write(c2,'(i0)') s%nks
      if (s%nks /= nfull) call bee_error('check_full_mesh', 'the save '// &
         'directory has '//trim(c2)//' k-points, the full '//trim(c1)//' mesh'// &
         ' needs all of them. QE reduced the mesh by symmetry: run the nscf'// &
         ' with nosym = .true. and noinv = .true. (or use the K_POINTS card'// &
         ' written by calculation = ''kmesh'')')
      allocate(imesh(s%nks), seen(nfull))
      seen = 0
      do ik = 1, s%nks
         kc = k_cart_to_crystal(s, s%xk(:,ik))
         x = kc*mesh - 0.5_dp*shift
         n = nint(x)
         if (maxval(abs(x - n)) > tol) then
            write(c2,'(i0)') ik
            call bee_error('check_full_mesh', 'k-point '//trim(c2)//' of the'// &
               ' save directory is not on the '//trim(c1)//' mesh (check k_mesh'// &
               ' and k_shift)')
         end if
         n = modulo(n, mesh)
         imesh(ik) = (n(1)*mesh(2) + n(2))*mesh(3) + n(3) + 1
         seen(imesh(ik)) = seen(imesh(ik)) + 1
      end do
      if (any(seen /= 1)) call bee_error('check_full_mesh', 'some mesh points'// &
         ' appear twice in the save directory and others are missing')
      if (maxval(s%wk) - minval(s%wk) > 1.0e-8_dp*maxval(s%wk)) &
         call bee_error('check_full_mesh', 'the k-point weights are not all'// &
         ' equal: the mesh was reduced by symmetry')
   end subroutine check_full_mesh

   ! ---------------------------------------------------------------- XML

   !> Whole file into one string; line breaks and tabs become blanks.
   subroutine read_whole_file(fname, x)
      character(len=*),              intent(in)  :: fname
      character(len=:), allocatable, intent(out) :: x
      integer :: u, n, ios, i
      open(newunit=u, file=fname, access='stream', form='unformatted', &
           status='old', action='read', iostat=ios)
      if (ios /= 0) call bee_error('qe_save_read', 'cannot open '//trim(fname))
      inquire(unit=u, size=n)
      allocate(character(len=n) :: x)
      read(u, iostat=ios) x
      close(u)
      if (ios /= 0) call bee_error('qe_save_read', 'cannot read '//trim(fname))
      do i = 1, n
         if (iachar(x(i:i)) < 32) x(i:i) = ' '
      end do
   end subroutine read_whole_file

   !> .true. if <tag ...> occurs at or after position p.
   logical function find_tag(x, tag, p)
      character(len=*), intent(in) :: x, tag
      integer,          intent(in) :: p
      find_tag = tag_start(x, tag, p) > 0
   end function find_tag

   !> Position of the next "<tag" followed by blank, '>' or '/', or 0.
   integer function tag_start(x, tag, p) result(q)
      character(len=*), intent(in) :: x, tag
      integer,          intent(in) :: p
      integer :: i
      character :: nx
      q = 0
      i = p
      do
         if (i > len(x)) return
         q = index(x(i:), '<'//tag)
         if (q == 0) return
         q = q + i - 1
         nx = x(q+len(tag)+1:q+len(tag)+1)
         if (nx == ' ' .or. nx == '>' .or. nx == '/') return
         i = q + 1
         q = 0
      end do
   end function tag_start

   !> Next element <tag ...>content</tag> at or after position p: its
   !> content and opening tag; p moves past the element.
   subroutine get_tag(x, tag, p, content, open_tag)
      character(len=*),                        intent(in)    :: x, tag
      integer,                                 intent(inout) :: p
      character(len=:), allocatable,           intent(out)   :: content
      character(len=:), allocatable, optional, intent(out)   :: open_tag
      integer :: q, gt, cl
      q = tag_start(x, tag, p)
      if (q == 0) call bee_error('qe_save_read', '<'//tag//'> not found in'// &
                                 ' data-file-schema.xml')
      gt = index(x(q:), '>') + q - 1
      if (present(open_tag)) open_tag = x(q:gt)
      if (x(gt-1:gt-1) == '/') then          ! <tag .../>
         content = ''
         p = gt + 1
         return
      end if
      cl = index(x(gt+1:), '</'//tag//'>')
      if (cl == 0) call bee_error('qe_save_read', '</'//tag//'> not found')
      cl = cl + gt
      content = x(gt+1:cl-1)
      p = cl + len(tag) + 3
   end subroutine get_tag

   !> Value of attribute name="..." in an opening tag.
   function attr_text(open_tag, name) result(v)
      character(len=*), intent(in) :: open_tag, name
      character(len=:), allocatable :: v
      integer :: q, e
      q = index(open_tag, ' '//name//'="')
      if (q == 0) call bee_error('qe_save_read', 'attribute '//name// &
                                 ' missing in '//open_tag)
      q = q + len(name) + 3
      e = index(open_tag(q:), '"') + q - 2
      v = open_tag(q:e)
   end function attr_text

   real(dp) function real_attr(open_tag, name)
      character(len=*), intent(in) :: open_tag, name
      character(len=:), allocatable :: v
      v = attr_text(open_tag, name)
      read(v, *) real_attr
   end function real_attr

   integer function int_attr(open_tag, name)
      character(len=*), intent(in) :: open_tag, name
      character(len=:), allocatable :: v
      v = attr_text(open_tag, name)
      read(v, *) int_attr
   end function int_attr

end module bee_qe_save
