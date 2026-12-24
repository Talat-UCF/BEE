!> The static screened interaction W(q,G,G') of a Yambo run (ndb.em1s, read by
!> bee_yambo) between the electrons and holes of the trion and biexciton runs,
!> instead of the model W = v/[epsilon_ee (1 + r0 q)] of bee_trion.
!>
!>   <c1 k1, c2 k2|W|c1' k1+q, c2' k2-q> = 1/(Nk V) sum_ij rho1(g_i) m(i,j) conj(rho2(g_j)),
!>   rho(g) = <n k|exp(-i(q+g).r)|m k+q>
!>
!> Yambo stores W at the irreducible q. With q' = S p + g0, p irreducible, S a
!> symmetry of the crystal, W(S(p+G),S(p+G')) = W(p,G,G'), transposed if S goes
!> with time reversal. The interaction is needed at q' = -q, so g = -(S G + g0).
!>
!> The finite list of G is in general not the same around q and around -q, and H
!> would not be exactly Hermitian. W(r,r') = W(r',r) gives a second, equivalent
!> expression from the star of +q; the mean of the two is used. Without a cut in
!> G they are equal.
!>
!> q = 0: the elements with G = 0 or G' = 0 are those of bee_yambo, averages over
!> the small cell around q = 0 (RIM of v; with yambo_bse_dir also RIM-W of W,
!> which a layer needs).
module bee_yambo_w
   use bee_kinds
   use bee_variables, only: yambo_save, yambo_w_dir, yambo_bse_dir, w_ng, nk
   use bee_parallel
   use bee_qe,    only: qe_grid
   use bee_yambo, only: ya_db1, ya_w, ya_read_db1, ya_read_w
   implicit none
   private
   public :: yambo_w_setup, yambo_w_matrix, gram_w

   type(ya_db1) :: d                  !< rank 0 only
   type(ya_w)   :: w                  !< rank 0 only
   integer, public, protected :: ngw = 0     !< G vectors of W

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

   !> Read W on rank 0 and check that it belongs to the crystal of this run.
   subroutine yambo_w_setup(g)
      type(qe_grid), intent(in) :: g
      character(len=*), parameter :: sub = 'yambo_w_setup'
      complex(dp), allocatable :: t(:,:,:)
      real(dp) :: x(1), dev
      integer  :: i
      x = 0.0_dp
      if (ionode) then
         call ya_read_db1(yambo_save, d)
         if (maxval(abs(d%avec - g%avec)) > 1.0e-3_dp) call bee_error(sub, &
            'a1, a2, a3 are not the lattice vectors of '//trim(yambo_save))
         call ya_read_w(d, yambo_w_dir, yambo_bse_dir, w)
         if (w%bz%n /= nk) call bee_error(sub, 'the q mesh of '//trim(yambo_w_dir)// &
            ' is not the k mesh of this run: W is needed at every k - k''')
         x(1) = w%ng
         if (w%ng_w > 0) x(1) = min(w%ng_w, w%ng)
         if (w_ng > 0) x(1) = w_ng
         if (nint(x(1)) > w%ng) call bee_error(sub, 'w_ng is larger than the list of ndb.em1s')
         if (nint(x(1)) < w%ng) then
            t = w%w(1:nint(x(1)), 1:nint(x(1)), :)
            call move_alloc(t, w%w)
         end if
         ! W(q) is Hermitian; the files keep rounding errors of the inversion
         dev = 0.0_dp
         do i = 1, w%nq
            dev = max(dev, maxval(abs(w%w(:,:,i) - conjg(transpose(w%w(:,:,i)))))/ &
                           maxval(abs(w%w(:,:,i))))
            w%w(:,:,i) = 0.5_dp*(w%w(:,:,i) + conjg(transpose(w%w(:,:,i))))
         end do
         write(stdout,'(a,i0,a,i0,a,i0,a)') ' W from Yambo ('//trim(yambo_w_dir)//'): ', &
            nint(x(1)), ' of ', w%ng, ' G vectors, ', w%nq, ' irreducible q'
         write(stdout,'(a,es9.2,a)') ' largest |W - W^H|/|W| in the files: ', dev, ' (removed)'
         if (w%rim_w) then
            write(stdout,'(a)') ' average of W around q = 0 (RIM-W) from '//trim(yambo_bse_dir)
         else
            write(stdout,'(a)') ' no yambo_bse_dir: around q = 0 v is averaged (RIM), W is not (RIM-W)'
         end if
      end if
      call para_bcast(x)
      ngw = nint(x(1))
      if (ionode) write(stdout,'(a,es12.4,a)') ' W(q=0, G=G''=0) =', real(w%w(1,1,1)), ' Ha bohr^3'
   end subroutine yambo_w_setup

   !> The vectors g (crystal) and m, here only on rank own, for the momentum
   !> transfer q (crystal). g and m hold the two expressions one after the other:
   !> sum_ij = 1/2 sum_s sum_ij with g(:,(s-1) ngw + i), m(i,j,s).
   subroutine yambo_w_matrix(g, q, own, mill, m)
      type(qe_grid),            intent(in)  :: g
      real(dp),                 intent(in)  :: q(3)
      integer,                  intent(in)  :: own
      integer,     allocatable, intent(out) :: mill(:,:)
      complex(dp), allocatable, intent(out) :: m(:,:,:)
      real(dp) :: x(3, 2*ngw)
      integer  :: s, i, iq, sy, g0(3), sg
      logical  :: tr
      allocate(mill(3, 2*ngw), m(ngw, ngw, 2))
      if (ionode) then
         do s = 1, 2
            sg = merge(-1, 1, s == 1)                ! q' = sg q
            iq = star_point(sg*q)
            sy = w%bz%sym(iq)
            g0 = nint(w%bz%x(:,iq) - sg*q)
            do i = 1, ngw
               x(:, (s-1)*ngw + i) = sg*(matmul(d%s(:,:,sy), d%g(:,i)) + g0)
            end do
            tr = d%conj(sy) .neqv. s == 2
            m(:,:,s) = w%w(:,:,w%bz%ibz(iq))
            if (tr) m(:,:,s) = transpose(m(:,:,s))
         end do
      end if
      call para_bcast(x)
      mill = nint(x)
      do i = 1, 3
         if (2*maxval(abs(mill(i,:))) >= merge(g%n1, merge(g%n2, g%n3, i == 2), i == 1)) &
            call bee_error('yambo_w_matrix', 'the grid n1 n2 n3 is too coarse for the G'// &
                           ' vectors of W: lower w_ng')
      end do
      if (own /= 0) call para_bcast(m)
      if (rank /= own) deallocate(m)
   end subroutine yambo_w_matrix

   integer function star_point(q) result(iq)
      real(dp), intent(in) :: q(3)
      real(dp) :: x(3)
      do iq = 1, w%bz%n
         x = w%bz%x(:,iq) - q
         if (all(abs(x - anint(x)) < 1.0e-4_dp)) return
      end do
      call bee_error('yambo_w_matrix', 'a difference of two k-points is not on the q mesh of '// &
                     trim(yambo_w_dir))
   end function star_point

   !> 1/2 sum_s a_s^T m_s conj(b_s), a_s and b_s the rows of the expression s.
   function gram_w(a, m, b) result(c)
      complex(dp), contiguous, intent(in) :: a(:,:), m(:,:,:), b(:,:)
      complex(dp), allocatable :: c(:,:), t(:,:), bc(:,:)
      integer :: s, n, na, nb
      complex(dp), parameter :: half = (0.5_dp, 0.0_dp), one = (1.0_dp, 0.0_dp)
      n = size(m, 1); na = size(a, 2); nb = size(b, 2)
      allocate(c(na, nb), t(n, nb))
      c = zero
      bc = conjg(b)
      do s = 1, 2
         call zgemm('N', 'N', n, nb, n, one, m(:,:,s), n, bc((s-1)*n+1:s*n, :), n, zero, t, n)
         call zgemm('T', 'N', na, nb, n, half, a((s-1)*n+1:s*n, :), n, t, n, one, c, na)
      end do
   end function gram_w

end module bee_yambo_w
