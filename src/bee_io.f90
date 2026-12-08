!> @file bee_io.f90
!> Generic file handling and the k-space kernel matrix format of BEE.
!> Quantities coming from Quantum ESPRESSO are read in bee_qe.f90.
module bee_io
   use bee_kinds
   use bee_parallel, only: bee_error, ionode
   implicit none
   private
   public :: open_old, open_new, read_kmatrix, write_kmatrix, to_lower

contains

   !> Open an existing formatted file for reading; stop with a clear
   !> message if it does not exist.
   function open_old(fname) result(unit)
      character(len=*), intent(in) :: fname
      integer :: unit, ios
      character(len=256) :: msg
      open(newunit=unit, file=trim(fname), status='old', action='read', &
           iostat=ios, iomsg=msg)
      if (ios /= 0) call bee_error('open_old', 'cannot open "'// &
                                   trim(fname)//'": '//trim(msg))
   end function open_old

   !> Open (replace) a formatted file for writing.
   function open_new(fname) result(unit)
      character(len=*), intent(in) :: fname
      integer :: unit, ios
      character(len=256) :: msg
      open(newunit=unit, file=trim(fname), status='replace', &
           action='write', iostat=ios, iomsg=msg)
      if (ios /= 0) call bee_error('open_new', 'cannot create "'// &
                                   trim(fname)//'": '//trim(msg))
   end function open_new

   !> Read an nk x nk complex matrix stored as lines "i j (re,im)".
   !> List-directed input, so the old two-line layout "i j" / "(re,im)"
   !> is read as well.
   subroutine read_kmatrix(fname, nk, m)
      character(len=*), intent(in)  :: fname
      integer,          intent(in)  :: nk
      complex(dp),      intent(out) :: m(nk,nk)
      integer :: u, i, j, l, ios
      complex(dp) :: z
      u = open_old(fname)
      m = zero
      do l = 1, nk*nk
         read(u, *, iostat=ios) i, j, z
         if (ios /= 0) call bee_error('read_kmatrix', &
                       'file '//trim(fname)//' has fewer than nk*nk entries')
         if (i < 1 .or. i > nk .or. j < 1 .or. j > nk) call bee_error( &
             'read_kmatrix', 'index out of range in '//trim(fname))
         m(i,j) = z
      end do
      close(u)
   end subroutine read_kmatrix

   !> Write an nk x nk complex matrix as lines "i j (re,im)" (root only).
   subroutine write_kmatrix(fname, m)
      character(len=*), intent(in) :: fname
      complex(dp),      intent(in) :: m(:,:)
      integer :: u, i, j
      if (.not. ionode) return
      u = open_new(fname)
      do i = 1, size(m,1)
         do j = 1, size(m,2)
            write(u,'(2i8,1x,"(",es24.15e3,",",es24.15e3,")")') &
                 i, j, real(m(i,j)), aimag(m(i,j))
         end do
      end do
      close(u)
   end subroutine write_kmatrix

   !> Lower-case copy of a string.
   pure function to_lower(s) result(t)
      character(len=*), intent(in) :: s
      character(len=len(s)) :: t
      integer :: k, c
      t = s
      do k = 1, len(s)
         c = iachar(s(k:k))
         if (c >= iachar('A') .and. c <= iachar('Z')) t(k:k) = achar(c+32)
      end do
   end function to_lower

end module bee_io
