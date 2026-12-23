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
   public :: block_range, block_owner, para_reduce, para_bcast_from, para_transfer, &
             para_exchange, para_alltoallv

   !> MPI counts are 32-bit integers: longer messages are cut in pieces of
   !> this many complex numbers.
   integer(i8), parameter :: mpi_piece = 2_i8**26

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
      call sum_pieces(a, size(a, kind=i8))
   end subroutine sum_z1

   subroutine sum_z2(a)
      complex(dp), contiguous, intent(inout) :: a(:,:)
      call sum_pieces(a, size(a, kind=i8))
   end subroutine sum_z2

   subroutine sum_z3(a)
      complex(dp), contiguous, intent(inout) :: a(:,:,:)
      call sum_pieces(a, size(a, kind=i8))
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
      call para_bcast_from(a, size(a, kind=i8), 0)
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
      call para_bcast_from(a, size(a, kind=i8), 0)
   end subroutine bcast_z1

   subroutine bcast_z2(a)
      complex(dp), contiguous, intent(inout) :: a(:,:)
      call para_bcast_from(a, size(a, kind=i8), 0)
   end subroutine bcast_z2

   !> Sum over ranks of n complex numbers, on every rank.
   subroutine sum_pieces(a, n)
      integer(i8), intent(in)    :: n
      complex(dp), intent(inout) :: a(*)
#ifdef BEE_MPI
      integer(i8) :: i
      integer     :: m, ierr
      do i = 1, n, mpi_piece
         m = int(min(mpi_piece, n - i + 1))
         call MPI_Allreduce(MPI_IN_PLACE, a(i), m, MPI_DOUBLE_COMPLEX, MPI_SUM, &
                            MPI_COMM_WORLD, ierr)
      end do
#endif
   end subroutine sum_pieces

   ! ------------------------------------------------- distributed matrices
   !> Columns c0..c1 (of n) owned by rank ir: blocks of ceiling(n/nproc)
   !> columns, the 1 x nproc block-cyclic layout of ScaLAPACK. The last ranks
   !> can be empty (c1 < c0).
   pure subroutine block_range(n, ir, c0, c1)
      integer, intent(in)  :: n, ir
      integer, intent(out) :: c0, c1
      integer :: nb
      nb = max(1, (n + nproc - 1)/nproc)
      c0 = min(ir*nb, n) + 1
      c1 = min((ir + 1)*nb, n)
   end subroutine block_range

   !> Rank that owns column i of n (see block_range).
   pure integer function block_owner(n, i)
      integer, intent(in) :: n, i
      block_owner = (i - 1)/max(1, (n + nproc - 1)/nproc)
   end function block_owner

   !> Sum over ranks of n complex numbers, on rank root only (the other
   !> ranks keep their own values).
   subroutine para_reduce(a, n, root)
      integer(i8), intent(in)    :: n
      complex(dp), intent(inout) :: a(*)
      integer,     intent(in)    :: root
#ifdef BEE_MPI
      integer(i8) :: i
      integer     :: m, ierr
      complex(dp) :: dum(1)
      do i = 1, n, mpi_piece
         m = int(min(mpi_piece, n - i + 1))
         if (rank == root) then
            call MPI_Reduce(MPI_IN_PLACE, a(i), m, MPI_DOUBLE_COMPLEX, MPI_SUM, root, &
                            MPI_COMM_WORLD, ierr)
         else
            call MPI_Reduce(a(i), dum, m, MPI_DOUBLE_COMPLEX, MPI_SUM, root, &
                            MPI_COMM_WORLD, ierr)
         end if
      end do
#endif
   end subroutine para_reduce

   !> Broadcast n complex numbers from rank root.
   subroutine para_bcast_from(a, n, root)
      integer(i8), intent(in)    :: n
      complex(dp), intent(inout) :: a(*)
      integer,     intent(in)    :: root
#ifdef BEE_MPI
      integer(i8) :: i
      integer     :: m, ierr
      do i = 1, n, mpi_piece
         m = int(min(mpi_piece, n - i + 1))
         call MPI_Bcast(a(i), m, MPI_DOUBLE_COMPLEX, root, MPI_COMM_WORLD, ierr)
      end do
#endif
   end subroutine para_bcast_from

   !> Copy n complex numbers from s on rank from to r on rank to (called by
   !> all ranks; the others do nothing).
   subroutine para_transfer(s, r, n, from, to)
      integer(i8), intent(in)    :: n
      complex(dp), intent(in)    :: s(*)
      complex(dp), intent(inout) :: r(*)
      integer,     intent(in)    :: from, to
      integer(i8) :: i
#ifdef BEE_MPI
      integer     :: m, ierr
#endif
      if (from == to) then
         if (rank == from) then
            do i = 1, n
               r(i) = s(i)
            end do
         end if
         return
      end if
#ifdef BEE_MPI
      do i = 1, n, mpi_piece
         m = int(min(mpi_piece, n - i + 1))
         if (rank == from) call MPI_Send(s(i), m, MPI_DOUBLE_COMPLEX, to, 1, &
                                         MPI_COMM_WORLD, ierr)
         if (rank == to) call MPI_Recv(r(i), m, MPI_DOUBLE_COMPLEX, from, 1, &
                                       MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
      end do
#endif
   end subroutine para_transfer

   !> Send n complex numbers to rank other and receive n from it (n is the
   !> same on both; other = this rank: copy).
   subroutine para_exchange(s, r, n, other)
      integer(i8), intent(in)    :: n
      complex(dp), intent(in)    :: s(*)
      complex(dp), intent(inout) :: r(*)
      integer,     intent(in)    :: other
      integer(i8) :: i
#ifdef BEE_MPI
      integer     :: m, ierr
#endif
      if (other == rank) then
         do i = 1, n
            r(i) = s(i)
         end do
         return
      end if
#ifdef BEE_MPI
      do i = 1, n, mpi_piece
         m = int(min(mpi_piece, n - i + 1))
         call MPI_Sendrecv(s(i), m, MPI_DOUBLE_COMPLEX, other, 2, r(i), m, &
                           MPI_DOUBLE_COMPLEX, other, 2, MPI_COMM_WORLD, &
                           MPI_STATUS_IGNORE, ierr)
      end do
#endif
   end subroutine para_exchange

   !> All-to-all of complex blocks: ns(i), nr(i) numbers to and from rank i,
   !> stored one rank after the other.
   subroutine para_alltoallv(s, ns, r, nr)
      complex(dp), intent(in)    :: s(*)
      complex(dp), intent(inout) :: r(*)
      integer,     intent(in)    :: ns(0:nproc-1), nr(0:nproc-1)
#ifdef BEE_MPI
      integer :: ds(0:nproc-1), dr(0:nproc-1), i, ierr
      ds(0) = 0; dr(0) = 0
      do i = 1, nproc - 1
         ds(i) = ds(i-1) + ns(i-1)
         dr(i) = dr(i-1) + nr(i-1)
      end do
      call MPI_Alltoallv(s, ns, ds, MPI_DOUBLE_COMPLEX, r, nr, dr, &
                         MPI_DOUBLE_COMPLEX, MPI_COMM_WORLD, ierr)
#else
      r(1:nr(0)) = s(1:ns(0))
#endif
   end subroutine para_alltoallv

end module bee_parallel
