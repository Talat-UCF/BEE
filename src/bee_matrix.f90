!> Kernel matrices F(p,q) distributed by columns over the MPI ranks, and
!> their files:
!>   text      lines "p q (re,im)" (bee_io), for small matrices
!>   binary    'BEEMAT01', int32 n, then F(1:n,1), F(1:n,2), ... (complex128)
!>   factored  'BEEFAC01', int32 n, int32 ng, M(ng,ng), y(ng,n) with
!>             F = y^H M y; ng is the number of G vectors, so the file is
!>             much smaller than the matrix when ng << n
!> read_kernel recognises the format from the first bytes. Only rank 0 reads
!> and writes files.
module bee_matrix
   use bee_kinds
   use bee_parallel
   use bee_io, only: read_kmatrix, write_kmatrix
   implicit none
   private
   public :: kernel_factors, write_matrix, write_factors, read_kernel, &
             factors_to_matrix, gather_matrix, hermitian_part

   character(len=8), parameter :: tag_mat = 'BEEMAT01', tag_fac = 'BEEFAC01'

   !> One factored kernel y^H M y; y holds the pairs of this rank.
   type :: kernel_factors
      integer :: ng = 0
      complex(dp), allocatable :: m(:,:), y(:,:)
   end type kernel_factors

   interface
      subroutine zgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
         import :: dp
         character, intent(in) :: ta, tb
         integer, intent(in) :: m, n, k, lda, ldb, ldc
         complex(dp), intent(in) :: alpha, beta, a(lda,*), b(ldb,*)
         complex(dp), intent(inout) :: c(ldc,*)
      end subroutine zgemm
   end interface

contains

   !> Columns of rank ir for a matrix of order n whose columns are dealt as
   !> those of a matrix of order nt >= n (the extra rows of f_xc poles).
   pure subroutine col_range(n, nt, ir, c0, c1)
      integer, intent(in)  :: n, nt, ir
      integer, intent(out) :: c0, c1
      call block_range(nt, ir, c0, c1)
      c0 = min(c0, n + 1)
      c1 = min(c1, n)
   end subroutine col_range

   !> Full matrix on rank 0 (size 1 x 1 on the others).
   subroutine gather_matrix(n, nt, f, full)
      integer,                  intent(in)  :: n, nt
      complex(dp),              intent(in)  :: f(:,:)
      complex(dp), allocatable, intent(out) :: full(:,:)
      complex(dp) :: dum(1)
      integer :: ir, c0, c1
      if (ionode) then
         allocate(full(n, n))
      else
         allocate(full(1, 1))
      end if
      do ir = 0, nproc - 1
         call col_range(n, nt, ir, c0, c1)
         if (c1 < c0) cycle
         if (ionode) then
            call para_transfer(f, full(1,c0), int(n, i8)*(c1-c0+1), ir, 0)
         else
            call para_transfer(f, dum, int(n, i8)*(c1-c0+1), ir, 0)
         end if
      end do
   end subroutine gather_matrix

   subroutine write_matrix(fname, n, f, text)
      character(len=*), intent(in) :: fname
      integer,          intent(in) :: n
      complex(dp), contiguous, intent(in) :: f(:,:)       !< (n, columns of this rank)
      logical,          intent(in) :: text
      complex(dp), allocatable :: full(:,:)
      integer :: u
      if (text) then
         call gather_matrix(n, n, f, full)
         call write_kmatrix(fname, full)
         return
      end if
      u = 0
      if (ionode) then
         call open_stream(fname, u)
         write(u) tag_mat, int(n, i4)
      end if
      call write_columns(u, n, n, f)
      if (ionode) close(u)
   end subroutine write_matrix

   subroutine write_factors(fname, n, m, y)
      character(len=*), intent(in) :: fname
      integer,          intent(in) :: n
      complex(dp),      intent(in) :: m(:,:), y(:,:)
      integer :: u
      u = 0
      if (ionode) then
         call open_stream(fname, u)
         write(u) tag_fac, int(n, i4), int(size(m,1), i4)
         write(u) m
      end if
      call write_columns(u, size(m,1), n, y)
      if (ionode) close(u)
   end subroutine write_factors

   subroutine open_stream(fname, u)
      character(len=*), intent(in)  :: fname
      integer,          intent(out) :: u
      integer :: ios
      open(newunit=u, file=trim(fname), access='stream', form='unformatted', &
           status='replace', action='write', iostat=ios)
      if (ios /= 0) call bee_error('open_stream', 'cannot create '//trim(fname))
   end subroutine open_stream

   !> Append the n distributed columns of length nrow to unit u of rank 0.
   subroutine write_columns(u, nrow, n, f)
      integer,     intent(in) :: u, nrow, n
      complex(dp), contiguous, intent(in) :: f(:,:)
      complex(dp), allocatable :: buf(:,:)
      complex(dp) :: none(1)
      integer :: ir, c0, c1, q, q1, nq, ios, me0, me1
      nq = max(1, min(n, int(2_i8**24/nrow)))          ! at most 256 MB at a time
      allocate(buf(nrow, merge(nq, 1, ionode)))
      call block_range(n, rank, me0, me1)
      do ir = 0, nproc - 1
         call block_range(n, ir, c0, c1)
         do q = c0, c1, nq
            q1 = min(q + nq - 1, c1)
            if (rank == ir) then
               call para_transfer(f(:,q-c0+1:q1-c0+1), buf, int(nrow, i8)*(q1-q+1), ir, 0)
            else
               call para_transfer(none, buf, int(nrow, i8)*(q1-q+1), ir, 0)
            end if
            if (ionode) then
               write(u, iostat=ios) buf(:, 1:q1-q+1)
               if (ios /= 0) call bee_error('write_columns', 'write error (disk full?)')
            end if
         end do
      end do
   end subroutine write_columns

   !> Read fname (order n) and add fac times it to the distributed matrix f
   !> (allocated here if needed, zero before) or, if it is factored, append
   !> it to the list fs. nt: see col_range.
   subroutine read_kernel(fname, n, nt, fac, f, fs)
      character(len=*),                  intent(in)    :: fname
      integer,                           intent(in)    :: n, nt
      real(dp),                          intent(in)    :: fac
      complex(dp),          allocatable, intent(inout) :: f(:,:)
      type(kernel_factors), allocatable, intent(inout) :: fs(:)
      type(kernel_factors), allocatable :: old(:)
      complex(dp), allocatable :: full(:,:), sumf(:,:)
      character(len=8) :: tag
      complex(dp) :: head(3)
      integer(i4) :: n4, ng4
      integer :: u, ios, c0, c1, kind, ng, nf, i
      u = 0; kind = 0; n4 = int(n, i4); ng4 = 0
      if (ionode) then
         tag = ' '
         open(newunit=u, file=trim(fname), access='stream', form='unformatted', &
              status='old', action='read', iostat=ios)
         if (ios /= 0) call bee_error('read_kernel', 'cannot open '//trim(fname))
         read(u, iostat=ios) tag
         if (tag == tag_mat) then
            kind = 1
            read(u, iostat=ios) n4
         else if (tag == tag_fac) then
            kind = 2
            read(u, iostat=ios) n4, ng4
         else
            close(u)
         end if
         if (kind > 0 .and. ios /= 0) call bee_error('read_kernel', trim(fname)//' is empty')
      end if
      head = [cmplx(kind, 0, dp), cmplx(n4, 0, dp), cmplx(ng4, 0, dp)]
      call para_bcast(head)
      kind = nint(real(head(1))); ng = nint(real(head(3)))
      if (nint(real(head(2))) /= n) call bee_error('read_kernel', trim(fname)// &
         ' was written for another number of pairs')
      call col_range(n, nt, rank, c0, c1)

      if (kind == 2) then
         nf = 0
         if (allocated(fs)) then
            nf = size(fs)
            call move_alloc(fs, old)
         end if
         allocate(fs(nf+1))
         do i = 1, nf
            fs(i)%ng = old(i)%ng
            call move_alloc(old(i)%m, fs(i)%m)
            call move_alloc(old(i)%y, fs(i)%y)
         end do
         fs(nf+1)%ng = ng
         allocate(fs(nf+1)%m(ng, ng), fs(nf+1)%y(ng, max(1, c1-c0+1)))
         if (ionode) then
            read(u, iostat=ios) fs(nf+1)%m
            if (ios /= 0) call bee_error('read_kernel', trim(fname)//' is incomplete')
         end if
         call para_bcast(fs(nf+1)%m)
         fs(nf+1)%m = fac*fs(nf+1)%m
         call read_columns(u, fname, ng, n, nt, fs(nf+1)%y)
         if (ionode) close(u)
         return
      end if

      ! the first matrix is read into f itself, the sum so far is kept in sumf
      if (allocated(f)) then
         call move_alloc(f, sumf)
      end if
      allocate(f(n, max(1, c1-c0+1)))
      f = zero
      if (kind == 1) then
         call read_columns(u, fname, n, n, nt, f)
         if (ionode) close(u)
      else
         if (ionode) then
            allocate(full(n, n))
            call read_kmatrix(fname, n, full)
         else
            allocate(full(1, 1))
         end if
         do i = 0, nproc - 1
            call col_range(n, nt, i, c0, c1)
            if (c1 < c0) cycle
            if (ionode) then
               call para_transfer(full(1,c0), f, int(n, i8)*(c1-c0+1), 0, i)
            else
               call para_transfer(full, f, int(n, i8)*(c1-c0+1), 0, i)
            end if
         end do
      end if
      f = fac*f
      if (allocated(sumf)) f = f + sumf
   end subroutine read_kernel

   subroutine read_columns(u, fname, nrow, n, nt, f)
      integer,          intent(in)    :: u, nrow, n, nt
      character(len=*), intent(in)    :: fname
      complex(dp), contiguous, intent(inout) :: f(:,:)
      complex(dp), allocatable :: buf(:,:)
      complex(dp) :: none(1)
      integer :: ir, c0, c1, q, q1, nq, ios
      nq = max(1, min(n, int(2_i8**24/nrow)))
      allocate(buf(nrow, merge(nq, 1, ionode)))
      do ir = 0, nproc - 1
         call col_range(n, nt, ir, c0, c1)
         do q = c0, c1, nq
            q1 = min(q + nq - 1, c1)
            if (ionode) then
               read(u, iostat=ios) buf(:, 1:q1-q+1)
               if (ios /= 0) call bee_error('read_columns', trim(fname)//' is incomplete')
            end if
            if (rank == ir) then
               call para_transfer(buf, f(:,q-c0+1:q1-c0+1), int(nrow, i8)*(q1-q+1), &
                                  0, ir)
            else
               call para_transfer(buf, none, int(nrow, i8)*(q1-q+1), 0, ir)
            end if
         end do
      end do
   end subroutine read_columns

   !> f <- f + y^H M y (columns of this rank).
   subroutine factors_to_matrix(n, nt, m, y, f)
      integer,     intent(in)    :: n, nt
      complex(dp), contiguous, intent(in)    :: m(:,:), y(:,:)
      complex(dp), contiguous, intent(inout) :: f(:,:)
      complex(dp), allocatable :: t(:,:), b(:,:), fb(:,:)
      integer :: ng, nc, c0, c1, ir, r0, r1
      ng = size(m, 1)
      call col_range(n, nt, rank, c0, c1)
      nc = c1 - c0 + 1
      allocate(t(ng, max(1, nc)))
      if (nc > 0) call zgemm('N', 'N', ng, nc, ng, (1.0_dp, 0.0_dp), m, ng, y, ng, &
                             zero, t, ng)
      do ir = 0, nproc - 1
         call col_range(n, nt, ir, r0, r1)
         if (r1 < r0) cycle
         allocate(b(ng, r1-r0+1))
         if (ir == rank) b = y(:, 1:nc)
         call para_bcast_from(b, int(ng, i8)*(r1-r0+1), ir)
         if (nc > 0) then
            allocate(fb(r1-r0+1, nc))
            call zgemm('C', 'N', r1-r0+1, nc, ng, (1.0_dp, 0.0_dp), b, ng, t, ng, zero, &
                       fb, r1-r0+1)
            f(r0:r1, 1:nc) = f(r0:r1, 1:nc) + fb
            deallocate(fb)
         end if
         deallocate(b)
      end do
   end subroutine factors_to_matrix

   !> dev = |F - F^H| / |F| (Frobenius norms) of a distributed matrix; with
   !> replace, F <- (F + F^H)/2.
   subroutine hermitian_part(n, nt, f, dev, replace)
      integer,     intent(in)    :: n, nt
      complex(dp), intent(inout) :: f(:,:)
      real(dp),    intent(out)   :: dev
      logical,     intent(in)    :: replace
      complex(dp), allocatable :: s(:,:), r(:,:)
      real(dp) :: x(2)
      integer  :: t, q, c0, c1, r0, r1, nc, nr, i, j
      call col_range(n, nt, rank, c0, c1)
      nc = max(0, c1 - c0 + 1)
      x = 0.0_dp
      do t = 0, nproc - 1                    ! ranks q and t - q exchange blocks
         q = modulo(t - rank, nproc)
         call col_range(n, nt, q, r0, r1)
         nr = max(0, r1 - r0 + 1)
         if (nr == 0 .or. nc == 0) cycle
         allocate(s(nc, nr), r(nr, nc))
         do i = 1, nr
            do j = 1, nc
               s(j, i) = conjg(f(r0+i-1, j))   ! rows of the partner, transposed
            end do
         end do
         call para_exchange(s, r, int(nc, i8)*nr, q)
         do j = 1, nc
            x(1) = x(1) + sum(abs(f(r0:r1, j) - r(:, j))**2)
            x(2) = x(2) + sum(abs(f(r0:r1, j))**2)
            if (replace) f(r0:r1, j) = 0.5_dp*(f(r0:r1, j) + r(:, j))
         end do
         deallocate(s, r)
      end do
      call para_sum(x)
      dev = 0.0_dp
      if (x(2) > 0.0_dp) dev = sqrt(x(1)/x(2))
   end subroutine hermitian_part

end module bee_matrix
