!> Thin MPI layer. Compiled with -DBEE_MPI it uses MPI; without it every
!> routine falls back to a serial no-op, so the rest of BEE never calls MPI
!> directly.
module bee_parallel
#ifdef BEE_MPI
   use mpi
#endif
   use bee_kinds
   implicit none
   private

   integer, public, protected :: nproc  = 1        !< number of MPI ranks
   integer, public, protected :: rank   = 0        !< rank of this process
   logical, public, protected :: ionode = .true.   !< .true. only on rank 0

   public :: para_init, para_end, para_range, para_sum, para_bcast, bee_error
   public :: para_sum_raw, para_bcast_raw

   interface para_sum
      module procedure sum_d0, sum_d1, sum_d2, sum_z1, sum_z2, sum_z3
   end interface para_sum

   interface para_bcast
      module procedure bcast_d1, bcast_d2, bcast_z1, bcast_z2, bcast_z3
   end interface para_bcast

contains

   !> Start MPI (if enabled) and set rank/nproc/ionode.
   subroutine para_init()
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Init(ierr)
      call MPI_Comm_size(MPI_COMM_WORLD, nproc, ierr)
      call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
#endif
      ionode = (rank == 0)
   end subroutine para_init

   !> Finalize MPI (if enabled).
   subroutine para_end()
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Finalize(ierr)
#endif
   end subroutine para_end

   !> Print an error message and stop all ranks.
   subroutine bee_error(where, msg)
      character(len=*), intent(in) :: where, msg
#ifdef BEE_MPI
      integer :: ierr
#endif
      write(stderr,'(a)') ' *** BEE error in '//trim(where)//': '//trim(msg)
      flush(stderr)
#ifdef BEE_MPI
      call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
#endif
      error stop 1
   end subroutine bee_error

   !> Block distribution of the index range n1..n2 over the ranks.
   !> On return this rank owns ifirst..ilast (empty if ilast < ifirst).
   subroutine para_range(n1, n2, ifirst, ilast)
      integer, intent(in)  :: n1, n2
      integer, intent(out) :: ifirst, ilast
      integer :: n, chunk, rest
      n     = n2 - n1 + 1
      chunk = n / nproc
      rest  = mod(n, nproc)
      ifirst = n1 + rank*chunk + min(rank, rest)
      ilast  = ifirst + chunk - 1
      if (rank < rest) ilast = ilast + 1
   end subroutine para_range

   ! ---------------------------------------------------------------- sums
   subroutine sum_d0(a)
      real(dp), intent(inout) :: a
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Allreduce(MPI_IN_PLACE, a, 1, MPI_DOUBLE_PRECISION, MPI_SUM, &
                         MPI_COMM_WORLD, ierr)
#endif
   end subroutine sum_d0

   subroutine sum_d1(a)
      real(dp), contiguous, intent(inout) :: a(:)
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Allreduce(MPI_IN_PLACE, a, size(a), MPI_DOUBLE_PRECISION, &
                         MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
   end subroutine sum_d1

   subroutine sum_z1(a)
      complex(dp), contiguous, intent(inout) :: a(:)
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Allreduce(MPI_IN_PLACE, a, size(a), MPI_DOUBLE_COMPLEX, &
                         MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
   end subroutine sum_z1

   subroutine sum_z2(a)
      complex(dp), contiguous, intent(inout) :: a(:,:)
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Allreduce(MPI_IN_PLACE, a, size(a), MPI_DOUBLE_COMPLEX, &
                         MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
   end subroutine sum_z2

   subroutine sum_z3(a)
      complex(dp), contiguous, intent(inout) :: a(:,:,:)
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Allreduce(MPI_IN_PLACE, a, size(a), MPI_DOUBLE_COMPLEX, &
                         MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
   end subroutine sum_z3

   subroutine sum_d2(a)
      real(dp), contiguous, intent(inout) :: a(:,:)
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Allreduce(MPI_IN_PLACE, a, size(a), MPI_DOUBLE_PRECISION, &
                         MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
   end subroutine sum_d2

   !> Sum over ranks of n complex numbers (any array, by sequence
   !> association), e.g. call para_sum_raw(g, size(g)).
   subroutine para_sum_raw(a, n)
      integer,     intent(in)    :: n
      complex(dp), intent(inout) :: a(n)
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Allreduce(MPI_IN_PLACE, a, n, MPI_DOUBLE_COMPLEX, &
                         MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
   end subroutine para_sum_raw

   ! ---------------------------------------------------------- broadcasts
   !> Broadcast n complex numbers from rank 0 (any array shape).
   subroutine para_bcast_raw(a, n)
      integer,     intent(in)    :: n
      complex(dp), intent(inout) :: a(n)
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Bcast(a, n, MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr)
#endif
   end subroutine para_bcast_raw

   subroutine bcast_z3(a)
      complex(dp), contiguous, intent(inout) :: a(:,:,:)
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Bcast(a, size(a), MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr)
#endif
   end subroutine bcast_z3

   subroutine bcast_d1(a)
      real(dp), contiguous, intent(inout) :: a(:)
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Bcast(a, size(a), MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
#endif
   end subroutine bcast_d1

   subroutine bcast_d2(a)
      real(dp), contiguous, intent(inout) :: a(:,:)
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Bcast(a, size(a), MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
#endif
   end subroutine bcast_d2

   subroutine bcast_z1(a)
      complex(dp), contiguous, intent(inout) :: a(:)
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Bcast(a, size(a), MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr)
#endif
   end subroutine bcast_z1

   subroutine bcast_z2(a)
      complex(dp), contiguous, intent(inout) :: a(:,:)
#ifdef BEE_MPI
      integer :: ierr
      call MPI_Bcast(a, size(a), MPI_DOUBLE_COMPLEX, 0, MPI_COMM_WORLD, ierr)
#endif
   end subroutine bcast_z2

end module bee_parallel
