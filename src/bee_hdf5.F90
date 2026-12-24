!> Minimal reader for HDF5 files: Quantum ESPRESSO (wfcN.hdf5) and Yambo
!> (its databases are netCDF-4 files, which are HDF5 files).
!>
!> BEE calls the HDF5 C library directly through ISO_C_BINDING, so it
!> needs only libhdf5 (version 1.10 or newer), not the HDF5 Fortran
!> modules: the same library works with gfortran and ifx. Compiled with
!> -DBEE_HDF5 (make HDF5=yes); without it every routine stops with a
!> message that explains how to enable HDF5.
module bee_hdf5
   use iso_c_binding
   use bee_kinds
   use bee_parallel, only: bee_error
   implicit none
   private
   public :: h5_available, h5_open, h5_close, h5_attr_int, h5_dims, &
             h5_read_int2, h5_read_real2, h5_has, h5_read_real

   integer, parameter :: hid = c_int64_t     !< hid_t (HDF5 >= 1.10)

#ifdef BEE_HDF5
   ! Data are read in the type stored in the file (QE writes 32-bit
   ! integers and 64-bit reals, little-endian); the size is checked.
   ! This avoids the library's global type ids, which Fortran cannot
   ! import portably.
   interface
      integer(c_int64_t) function H5Aget_type(a) bind(C, name='H5Aget_type')
         import :: c_int64_t
         integer(c_int64_t), value :: a
      end function
      integer(c_int64_t) function H5Dget_type(d) bind(C, name='H5Dget_type')
         import :: c_int64_t
         integer(c_int64_t), value :: d
      end function
      integer(c_size_t) function H5Tget_size(t) bind(C, name='H5Tget_size')
         import :: c_size_t, c_int64_t
         integer(c_int64_t), value :: t
      end function
      integer(c_int) function H5Tget_class(t) bind(C, name='H5Tget_class')
         import :: c_int, c_int64_t
         integer(c_int64_t), value :: t
      end function
      integer(c_int) function H5Lexists(loc, name, lapl) bind(C, name='H5Lexists')
         import :: c_int, c_int64_t, c_char
         integer(c_int64_t), value :: loc
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int64_t), value :: lapl
      end function
      integer(c_int) function H5Tclose(t) bind(C, name='H5Tclose')
         import :: c_int, c_int64_t
         integer(c_int64_t), value :: t
      end function
      ! C99 <fenv.h>: save the floating-point environment and stop
      ! trapping (feholdexcept), restore it (fesetenv); see h5_open
      integer(c_int) function feholdexcept(env) bind(C, name='feholdexcept')
         import :: c_int64_t, c_int
         integer(c_int64_t) :: env(*)
      end function
      integer(c_int) function fesetenv(env) bind(C, name='fesetenv')
         import :: c_int64_t, c_int
         integer(c_int64_t) :: env(*)
      end function
      integer(c_int) function H5open() bind(C, name='H5open')
         import :: c_int
      end function
      integer(c_int) function H5Eset_auto2(estack, func, data) bind(C, name='H5Eset_auto2')
         import :: c_int, c_int64_t, c_ptr, c_funptr
         integer(c_int64_t), value :: estack
         type(c_funptr),     value :: func
         type(c_ptr),        value :: data
      end function
      integer(c_int64_t) function H5Fopen(name, flags, fapl) bind(C, name='H5Fopen')
         import :: c_int64_t, c_char, c_int
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int),     value :: flags
         integer(c_int64_t), value :: fapl
      end function
      integer(c_int) function H5Fclose(f) bind(C, name='H5Fclose')
         import :: c_int, c_int64_t
         integer(c_int64_t), value :: f
      end function
      integer(c_int64_t) function H5Aopen(obj, name, aapl) bind(C, name='H5Aopen')
         import :: c_int64_t, c_char
         integer(c_int64_t), value :: obj
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int64_t), value :: aapl
      end function
      integer(c_int) function H5Aread(a, mtype, buf) bind(C, name='H5Aread')
         import :: c_int, c_int64_t, c_ptr
         integer(c_int64_t), value :: a, mtype
         type(c_ptr),        value :: buf
      end function
      integer(c_int) function H5Aclose(a) bind(C, name='H5Aclose')
         import :: c_int, c_int64_t
         integer(c_int64_t), value :: a
      end function
      integer(c_int64_t) function H5Dopen2(f, name, dapl) bind(C, name='H5Dopen2')
         import :: c_int64_t, c_char
         integer(c_int64_t), value :: f
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int64_t), value :: dapl
      end function
      integer(c_int64_t) function H5Dget_space(d) bind(C, name='H5Dget_space')
         import :: c_int64_t
         integer(c_int64_t), value :: d
      end function
      integer(c_int) function H5Dread(d, mtype, mspace, fspace, xfer, buf) &
            bind(C, name='H5Dread')
         import :: c_int, c_int64_t, c_ptr
         integer(c_int64_t), value :: d, mtype, mspace, fspace, xfer
         type(c_ptr),        value :: buf
      end function
      integer(c_int) function H5Dclose(d) bind(C, name='H5Dclose')
         import :: c_int, c_int64_t
         integer(c_int64_t), value :: d
      end function
      integer(c_int) function H5Sget_simple_extent_ndims(s) &
            bind(C, name='H5Sget_simple_extent_ndims')
         import :: c_int, c_int64_t
         integer(c_int64_t), value :: s
      end function
      integer(c_int) function H5Sget_simple_extent_dims(s, dims, maxdims) &
            bind(C, name='H5Sget_simple_extent_dims')
         import :: c_int, c_int64_t, c_ptr
         integer(c_int64_t), value :: s
         type(c_ptr),        value :: dims, maxdims
      end function
      integer(c_int64_t) function H5Screate_simple(rank, dims, maxdims) &
            bind(C, name='H5Screate_simple')
         import :: c_int, c_int64_t, c_ptr
         integer(c_int),     value :: rank
         type(c_ptr),        value :: dims, maxdims
      end function
      integer(c_int) function H5Sselect_hyperslab(s, op, start, stride, count, block) &
            bind(C, name='H5Sselect_hyperslab')
         import :: c_int, c_int64_t, c_ptr
         integer(c_int64_t), value :: s
         integer(c_int),     value :: op
         type(c_ptr),        value :: start, stride, count, block
      end function
      integer(c_int) function H5Sclose(s) bind(C, name='H5Sclose')
         import :: c_int, c_int64_t
         integer(c_int64_t), value :: s
      end function
   end interface

   logical, save :: initialised = .false.
#endif

   public :: h5_read_slice

contains

   !> .true. if BEE was built with HDF5 support.
   logical function h5_available()
#ifdef BEE_HDF5
      h5_available = .true.
#else
      h5_available = .false.
#endif
   end function h5_available

   !> Open an HDF5 file read-only; returns its id.
   integer(c_int64_t) function h5_open(fname) result(f)
      character(len=*), intent(in) :: fname
#ifdef BEE_HDF5
      integer(c_int64_t) :: fenv(16)     ! holds a C fenv_t (<= 128 bytes)
      integer(c_int) :: ierr, i0
      if (.not. initialised) then
         ! HDF5 1.14.0-1.14.3 probes the floating-point formats when it
         ! starts and raises 'invalid' on purpose (fixed in 1.14.4); with
         ! trapping builds (BUILD=debug: -fpe0, -ffpe-trap) that stops BEE.
         ! Traps are off during H5open; then the previous floating-point
         ! environment (traps and flags, x87 and SSE) is restored.
         i0 = feholdexcept(fenv)
         ierr = H5open()
         if (i0 == 0) i0 = fesetenv(fenv)
         if (ierr < 0) call bee_error('h5_open', 'H5open failed')
         ! silence the library's own error stack printout
         if (H5Eset_auto2(0_c_int64_t, c_null_funptr, c_null_ptr) < 0) continue
         initialised = .true.
      end if
      f = H5Fopen(trim(fname)//c_null_char, 0_c_int, 0_c_int64_t)
      if (f < 0) call bee_error('h5_open', 'cannot open '//trim(fname))
#else
      f = -1
      call no_hdf5(fname)
#endif
   end function h5_open

   subroutine h5_close(f)
      integer(c_int64_t), intent(in) :: f
#ifdef BEE_HDF5
      if (H5Fclose(f) < 0) call bee_error('h5_close', 'H5Fclose failed')
#else
      call no_hdf5('')
#endif
   end subroutine h5_close

   !> Scalar integer attribute of the root group.
   integer function h5_attr_int(f, name) result(v)
      integer(c_int64_t), intent(in) :: f
      character(len=*),   intent(in) :: name
#ifdef BEE_HDF5
      integer(c_int64_t) :: a, ty
      integer(c_int), target :: buf
      a = H5Aopen(f, trim(name)//c_null_char, 0_c_int64_t)
      if (a < 0) call bee_error('h5_attr_int', 'no attribute '//trim(name))
      ty = H5Aget_type(a)
      if (H5Tget_size(ty) /= 4) call bee_error('h5_attr_int', 'attribute '// &
         trim(name)//' is not a 32-bit integer')
      if (H5Aread(a, ty, c_loc(buf)) < 0) &
         call bee_error('h5_attr_int', 'cannot read attribute '//trim(name))
      if (H5Tclose(ty) < 0) continue
      if (H5Aclose(a) < 0) continue
      v = int(buf)
#else
      v = 0
      call no_hdf5(name)
#endif
   end function h5_attr_int

   !> Slice i of the last (Fortran) dimension of a dataset of 64-bit reals,
   !> as a list; dims are the dimensions of the whole dataset. Only the slice
   !> is read from the file.
   subroutine h5_read_slice(f, name, i, x, dims)
      integer(c_int64_t),    intent(in)  :: f
      character(len=*),      intent(in)  :: name
      integer,               intent(in)  :: i
      real(dp), allocatable, target, intent(out) :: x(:)
      integer,  allocatable, intent(out) :: dims(:)
#ifdef BEE_HDF5
      integer(c_int64_t) :: d, fs, ms, ty
      integer(c_int64_t), target :: cd(32), start(32)
      integer :: nd, j
      d = H5Dopen2(f, trim(name)//c_null_char, 0_c_int64_t)
      if (d < 0) call bee_error('h5_read_slice', 'no dataset '//trim(name))
      ty = H5Dget_type(d)
      if (H5Tget_size(ty) /= 8) call bee_error('h5_read_slice', 'dataset '// &
         trim(name)//' is not 64-bit real')
      fs = H5Dget_space(d)
      nd = H5Sget_simple_extent_ndims(fs)
      if (nd < 1 .or. nd > 32) call bee_error('h5_read_slice', &
         'dataset '//trim(name)//' has no dimensions')
      if (H5Sget_simple_extent_dims(fs, c_loc(cd), c_null_ptr) < 0) &
         call bee_error('h5_read_slice', 'cannot read the shape of '//trim(name))
      allocate(dims(nd))
      dims = [(int(cd(nd + 1 - j)), j = 1, nd)]
      if (i < 1 .or. i > dims(nd)) call bee_error('h5_read_slice', &
         'index out of range in '//trim(name))
      start = 0
      start(1) = i - 1
      cd(1) = 1
      if (H5Sselect_hyperslab(fs, 0_c_int, c_loc(start), c_null_ptr, &
                              c_loc(cd), c_null_ptr) < 0) &
         call bee_error('h5_read_slice', 'bad selection in '//trim(name))
      ms = H5Screate_simple(int(nd, c_int), c_loc(cd), c_null_ptr)
      allocate(x(product(cd(1:nd))))
      if (H5Dread(d, ty, ms, fs, 0_c_int64_t, c_loc(x)) < 0) &
         call bee_error('h5_read_slice', 'cannot read '//trim(name))
      if (H5Tclose(ty) < 0) continue
      if (H5Sclose(ms) < 0) continue
      if (H5Sclose(fs) < 0) continue
      if (H5Dclose(d) < 0) continue
#else
      allocate(x(0), dims(0))
      call no_hdf5(name)
#endif
   end subroutine h5_read_slice

   !> Dimensions of a 2-D dataset in Fortran order (fastest first).
   subroutine h5_dims(f, name, dims)
      integer(c_int64_t), intent(in)  :: f
      character(len=*),   intent(in)  :: name
      integer,            intent(out) :: dims(2)
#ifdef BEE_HDF5
      integer(c_int64_t) :: d, s
      integer(c_int64_t), target :: cd(2)
      d = H5Dopen2(f, trim(name)//c_null_char, 0_c_int64_t)
      if (d < 0) call bee_error('h5_dims', 'no dataset '//trim(name))
      s = H5Dget_space(d)
      if (H5Sget_simple_extent_ndims(s) /= 2) &
         call bee_error('h5_dims', 'dataset '//trim(name)//' is not 2-D')
      if (H5Sget_simple_extent_dims(s, c_loc(cd), c_null_ptr) < 0) &
         call bee_error('h5_dims', 'cannot read the shape of '//trim(name))
      dims = int([cd(2), cd(1)])          ! C order -> Fortran order
      if (H5Sclose(s) < 0) continue
      if (H5Dclose(d) < 0) continue
#else
      dims = 0
      call no_hdf5(name)
#endif
   end subroutine h5_dims

   !> Whole 2-D integer dataset into a(n1, n2) (Fortran order).
   subroutine h5_read_int2(f, name, a)
      integer(c_int64_t),     intent(in)  :: f
      character(len=*),       intent(in)  :: name
      integer(c_int), target, intent(out) :: a(:,:)
#ifdef BEE_HDF5
      integer(c_int64_t) :: d, ty
      d = H5Dopen2(f, trim(name)//c_null_char, 0_c_int64_t)
      if (d < 0) call bee_error('h5_read_int2', 'no dataset '//trim(name))
      ty = H5Dget_type(d)
      if (H5Tget_size(ty) /= 4) call bee_error('h5_read_int2', 'dataset '// &
         trim(name)//' is not 32-bit integer')
      if (H5Dread(d, ty, 0_c_int64_t, 0_c_int64_t, 0_c_int64_t, &
                  c_loc(a)) < 0) call bee_error('h5_read_int2', &
                  'cannot read '//trim(name))
      if (H5Tclose(ty) < 0) continue
      if (H5Dclose(d) < 0) continue
#else
      a = 0
      call no_hdf5(name)
#endif
   end subroutine h5_read_int2

   !> Columns 1..size(a,2) of a 2-D real dataset (Fortran order) into a.
   !> Only these columns are read from the file (hyperslab).
   subroutine h5_read_real2(f, name, a)
      integer(c_int64_t),       intent(in)  :: f
      character(len=*),         intent(in)  :: name
      real(c_double), target,   intent(out) :: a(:,:)
#ifdef BEE_HDF5
      integer(c_int64_t) :: d, fs, ms, ty
      integer(c_int64_t), target :: start(2), cnt(2)
      d = H5Dopen2(f, trim(name)//c_null_char, 0_c_int64_t)
      if (d < 0) call bee_error('h5_read_real2', 'no dataset '//trim(name))
      ty = H5Dget_type(d)
      if (H5Tget_size(ty) /= 8) call bee_error('h5_read_real2', 'dataset '// &
         trim(name)//' is not 64-bit real')
      fs = H5Dget_space(d)
      start = 0
      cnt = [int(size(a,2), c_int64_t), int(size(a,1), c_int64_t)]   ! C order
      if (H5Sselect_hyperslab(fs, 0_c_int, c_loc(start), c_null_ptr, &
                              c_loc(cnt), c_null_ptr) < 0) &
         call bee_error('h5_read_real2', 'bad selection in '//trim(name))
      ms = H5Screate_simple(2_c_int, c_loc(cnt), c_null_ptr)
      if (H5Dread(d, ty, ms, fs, 0_c_int64_t, c_loc(a)) < 0) &
         call bee_error('h5_read_real2', 'cannot read '//trim(name))
      if (H5Tclose(ty) < 0) continue
      if (H5Sclose(ms) < 0) continue
      if (H5Sclose(fs) < 0) continue
      if (H5Dclose(d) < 0) continue
#else
      a = 0.0_dp
      call no_hdf5(name)
#endif
   end subroutine h5_read_real2

   !> .true. if the root group holds a dataset of this name.
   logical function h5_has(f, name)
      integer(c_int64_t), intent(in) :: f
      character(len=*),   intent(in) :: name
#ifdef BEE_HDF5
      h5_has = H5Lexists(f, trim(name)//c_null_char, 0_c_int64_t) > 0
#else
      h5_has = .false.
      call no_hdf5(name)
#endif
   end function h5_has

   !> Whole dataset of 32- or 64-bit reals, any number of dimensions, as a
   !> list in double precision. dims are the dimensions in Fortran order
   !> (fastest first), so reshape(x, dims) is the array as Fortran wrote it.
   subroutine h5_read_real(f, name, x, dims)
      integer(c_int64_t),    intent(in)  :: f
      character(len=*),      intent(in)  :: name
      real(dp), allocatable, intent(out) :: x(:)
      integer,  allocatable, intent(out) :: dims(:)
#ifdef BEE_HDF5
      integer(c_int64_t) :: d, s, ty
      integer(c_int64_t), target :: cd(32)
      real(c_float),  allocatable, target :: x4(:)
      real(c_double), allocatable, target :: x8(:)
      integer :: nd, i
      integer(i8) :: n
      d = H5Dopen2(f, trim(name)//c_null_char, 0_c_int64_t)
      if (d < 0) call bee_error('h5_read_real', 'no dataset '//trim(name))
      s = H5Dget_space(d)
      nd = H5Sget_simple_extent_ndims(s)
      if (nd < 1) call bee_error('h5_read_real', 'dataset '//trim(name)//' has no dimensions')
      if (H5Sget_simple_extent_dims(s, c_loc(cd), c_null_ptr) < 0) &
         call bee_error('h5_read_real', 'cannot read the shape of '//trim(name))
      allocate(dims(nd))
      dims = [(int(cd(nd + 1 - i)), i = 1, nd)]
      n = product(cd(1:nd))
      ty = H5Dget_type(d)
      if (H5Tget_class(ty) /= 1) call bee_error('h5_read_real', 'dataset '// &
         trim(name)//' is not real')
      allocate(x(n))
      if (H5Tget_size(ty) == 4) then
         allocate(x4(n))
         i = H5Dread(d, ty, 0_c_int64_t, 0_c_int64_t, 0_c_int64_t, c_loc(x4))
         if (i >= 0) x = real(x4, dp)
      else
         allocate(x8(n))
         i = H5Dread(d, ty, 0_c_int64_t, 0_c_int64_t, 0_c_int64_t, c_loc(x8))
         if (i >= 0) x = x8
      end if
      if (i < 0) call bee_error('h5_read_real', 'cannot read '//trim(name))
      if (H5Tclose(ty) < 0) continue
      if (H5Sclose(s) < 0) continue
      if (H5Dclose(d) < 0) continue
#else
      allocate(x(0), dims(0))
      call no_hdf5(name)
#endif
   end subroutine h5_read_real

#ifndef BEE_HDF5
   subroutine no_hdf5(what)
      character(len=*), intent(in) :: what
      call bee_error('bee_hdf5', 'the data are in HDF5 format ('//trim(what)// &
         ') but BEE was built without HDF5: rebuild with "make HDF5=yes"'// &
         ' (see INSTALL.md)')
   end subroutine no_hdf5
#endif

end module bee_hdf5
