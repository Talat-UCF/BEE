!> calculation = 'fxc_static': the static kernel f_xc(G,G') (q -> 0) with which
!> TDDFT gives back the excitons of the BSE, from the files of
!> calculation = 'import_yambo'.
!>
!> 1. Screened term of the BSE between exciton pairs p = (k,v,c), p' = (k',v',c'):
!>      F_W(p,p') = -1/(2V) [ sum_GG' rho_cc'(q+G) W(G,G',q) rho_vv'(q+G')^* ]^*,
!>      rho_ij(q+G) = <i k|exp(i(q+G).r)|j k'>,  q = k - k'
!>    (K_correlation_kernel_std.F of Yambo). With the weights w = 2/nk of the
!>    exciton step, F_W w is minus the screened term of Yambo's BSE matrix. The
!>    complex conjugate is the convention of BEE's kernels (F(p,q) with
!>    conj(B_p) on the left). At q = 0 the elements G = 0 are delta_ij.
!>    Only p <= p' is computed. The other triangle is the same except for the
!>    cut of the G list of W, not the same around q and -q; Yambo cuts in its
!>    own order of the pairs (bands before the k of a star), so with several
!>    bands the two matrices differ a little (WS2 6x6, 2 x 2 bands, 53 G: up to
!>    1 meV in an element, 0.03 meV in the exciton energies).
!> 2. Pair functions rho_p(G) = <c k|exp(iG.r)|v k>, with rho_p(0) =
!>    i q0 . <c|r|v>, as in the kernel fxcG (bee_kernels.f90).
!> 3. f_xc is the solution of  (1/V) rho^H f_xc rho = F_W  through the singular
!>    values of rho = U s Z^H:
!>      f_xc = V U s^-1 (Z^H F_W Z) s^-1 U^H,
!>    without those below fxc_tol times the largest. Exact if none is dropped;
!>    otherwise the part of F_W that is lost is printed.
!>
!> Writes
!>   <kernel_prefix>W.dat   F_W: kernel_file of the exciton step for the BSE itself
!>   fxcg_file              f_xc, layout of tools/fxc_to_bee.py: read by the
!>                          kernels fxcG and vbar
!>   pair_file              the pairs
!> BSE:   kernel_file = F_W,  corr_file = vbar (exchange), x_corr = 1
!> TDDFT: kernel_file = fxcG, corr_file = vbar,            x_corr = 1
!>
!> Python version, checked against Yambo: tools/yambo_db.py (screened_matrix,
!> nanoquanta).
!>
!> Written by Adolfo Partida, with AI assistance (Claude Code).
module bee_fxc_static
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_qe,      only: qe_grid, grid_setup, read_psi_bands
   use bee_kernels, only: require_bands, pair_index, write_pairs, write_kernel, &
                          pair_densities
   implicit none
   private
   public :: run_fxc_static

   !> w_screened_file (bee_import_yambo.f90, write_w)
   type :: w_data
      integer :: ng = 0, nq = 0, nqbz = 0, ng0 = 0, ng_x = 0, ng_w = 0
      integer,     allocatable :: mill(:,:), star(:,:), mill0(:,:)
      real(dp),    allocatable :: q(:,:), qpg0(:), k(:,:)
      complex(dp), allocatable :: w(:,:,:)
   end type w_data

   interface
      subroutine zgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
         import :: dp
         character, intent(in) :: ta, tb
         integer, intent(in) :: m, n, k, lda, ldb, ldc
         complex(dp), intent(in) :: alpha, beta, a(lda,*), b(ldb,*)
         complex(dp), intent(inout) :: c(ldc,*)
      end subroutine zgemm
      subroutine zgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, &
                        lwork, rwork, info)
         import :: dp
         character, intent(in) :: jobu, jobvt
         integer, intent(in) :: m, n, lda, ldu, ldvt, lwork
         complex(dp), intent(inout) :: a(lda,*), work(*)
         real(dp), intent(out) :: s(*), rwork(*)
         complex(dp), intent(out) :: u(ldu,*), vt(ldvt,*)
         integer, intent(out) :: info
      end subroutine zgesvd
   end interface

contains

   subroutine run_fxc_static()
      type(qe_grid) :: g
      type(w_data)  :: w
      complex(dp), allocatable :: psib(:,:,:), b(:,:), y(:,:), fw(:,:), fx(:,:)
      integer :: np, ng, ngw, i, k, jv, jc, mmax(3)
      character(len=16) :: cm

      call require_bands(.false.)
      call grid_setup(n1, n2, n3, a1, a2, a3, g)
      call read_w(w)
      ng  = fxc_ng; if (ng == 0) ng = w%ng_x
      ngw = w_ng;   if (ngw == 0) ngw = w%ng_w
      if (ngw == 0) ngw = w%ng
      if (ng == 0) call bee_error('fxc_static', 'set fxc_ng: '//trim(w_screened_file)// &
         ' does not tell the number of G vectors of the exchange')
      if (ng > w%ng0 .or. ngw > w%ng) call bee_error('fxc_static', &
         'fxc_ng or w_ng is larger than the lists of '//trim(w_screened_file))
      mmax = maxval(abs(w%mill0(:,1:ng)), dim=2)
      if (any(2*mmax >= [n1, n2, n3])) then
         write(cm,'(3i5)') 2*mmax + 1
         call bee_error('fxc_static', 'the grid n1 n2 n3 is too coarse for fxc_ng:'// &
                        ' use n_i >='//trim(cm))
      end if

      np = nk*n_val*n_cond
      if (ionode) write(stdout,'(a,i0,a,i0,a,i0,a)') ' pairs: ', np, '; G vectors: ', &
         ng, ' in f_xc, ', ngw, ' in W'
      allocate(psib(g%nr, n_val+n_cond, nk), b(g%nr, np))
      call read_psi_bands(psi_file, g, nk, nbnd_file, &
                          [(iv-n_val+i, i = 1, n_val), (ic+i-1, i = 1, n_cond)], psib)
      do k = 1, nk
         do jv = 1, n_val
            do jc = 1, n_cond
               b(:,pair_index(k,jv,jc)) = psib(:,n_val+jc,k)*conjg(psib(:,jv,k))
            end do
         end do
      end do
      call write_pairs(g)
      allocate(y(ng, np))
      call pair_densities(g, np, b, w%mill0(:,1:ng), optical_q, y)
      deallocate(b)

      allocate(fw(np, np), fx(ng, ng))
      call screened_term(g, w, ngw, np, psib, fw)
      deallocate(psib)
      call write_kernel('W', fw)
      if (ionode) then
         call invert_pairs(g, ng, np, y, fw, fx)
         call write_fxc(w, ng, fx)
      end if
   end subroutine run_fxc_static

   !> F_W (top of the module). psi: Bloch states, valence bands first; on
   !> exit their periodic parts. The pairs of k-points are split over ranks.
   subroutine screened_term(g, w, ng, np, psi, f)
      type(qe_grid), intent(in)    :: g
      type(w_data),  intent(in)    :: w
      integer,       intent(in)    :: ng, np
      complex(dp),   intent(inout) :: psi(g%nr, n_val+n_cond, nk)
      complex(dp),   intent(out)   :: f(np, np)
      complex(dp), allocatable :: rv(:,:,:), rc(:,:,:), wm(:,:), wr(:,:), e1(:,:), &
                                  e2(:,:), e3(:,:)
      real(dp) :: q(3), dq(3)
      integer  :: s(3,3), gg(3,ng), g0(3), m(3)
      integer  :: k, kp, i, j, ir, iq, ig, p, pp, jv, jc, jvp, jcp, npair
      logical  :: gamma

      do k = 1, nk
         do ir = 1, g%nr
            psi(ir,:,k) = psi(ir,:,k)*phase(-dot_product(w%k(:,k), g%frac(:,ir)))
         end do
      end do
      ! exp(i 2 pi m x) on each axis, for every index S G + g0 can take
      m = 0
      do iq = 1, w%nqbz
         s = reshape(w%star(3:11,iq), [3,3])
         m = max(m, maxval(abs(matmul(s, w%mill(:,1:ng))), dim=2))
      end do
      m = m + ceiling(maxval(abs(w%k), dim=2))*2 + 1 + max_q(w)
      call axis_phases(g%n1, m(1), e1)
      call axis_phases(g%n2, m(2), e2)
      call axis_phases(g%n3, m(3), e3)

      allocate(rv(ng,n_val,n_val), rc(ng,n_cond,n_cond), wm(ng,ng), wr(ng,n_val*n_val))
      f = zero
      npair = 0
      do k = 1, nk
         do kp = k, nk
            npair = npair + 1
            if (mod(npair, nproc) /= rank) cycle
            q = w%k(:,k) - w%k(:,kp)
            ! the q of the grid equal to k - k' up to a G vector
            do iq = 1, w%nqbz
               s = reshape(w%star(3:11,iq), [3,3])
               dq = matmul(real(s, dp), w%q(:,w%star(1,iq))) - q
               if (all(abs(dq - anint(dq)) < 1.0e-4_dp)) exit
            end do
            if (iq > w%nqbz) call bee_error('fxc_static', 'k - k'' is not on the q grid of '// &
                                            trim(w_screened_file))
            g0 = nint(dq)
            gamma = all(abs(w%q(:,w%star(1,iq))) < 1.0e-6_dp)
            do ig = 1, ng
               gg(:,ig) = matmul(s, w%mill(:,ig)) + g0          ! S(q+G) - (k-k')
            end do
            wm = w%w(1:ng,1:ng,w%star(1,iq))
            if (w%star(2,iq) == 1) wm = transpose(wm)
            do j = 1, n_val
               do i = 1, n_val
                  call density(psi(:,i,k), psi(:,j,kp), rv(:,i,j))
                  if (gamma) rv(1,i,j) = merge(1.0_dp, 0.0_dp, i == j)
               end do
            end do
            do j = 1, n_cond
               do i = 1, n_cond
                  call density(psi(:,n_val+i,k), psi(:,n_val+j,kp), rc(:,i,j))
                  if (gamma) rc(1,i,j) = merge(1.0_dp, 0.0_dp, i == j)
               end do
            end do
            rv = conjg(rv)
            call zgemm('N', 'N', ng, n_val*n_val, ng, (1.0_dp, 0.0_dp), wm, ng, rv, ng, &
                       zero, wr, ng)
            do jv = 1, n_val
               do jc = 1, n_cond
                  p = pair_index(k, jv, jc)
                  do jvp = 1, n_val
                     do jcp = 1, n_cond
                        pp = pair_index(kp, jvp, jcp)
                        if (pp < p) cycle
                        f(p,pp) = -conjg(sum(rc(:,jc,jcp)*wr(:,jv + (jvp-1)*n_val))) &
                                  /(2.0_dp*g%volume)
                        if (pp == p) f(p,p) = real(f(p,p), dp)
                        f(pp,p) = conjg(f(p,pp))
                     end do
                  end do
               end do
            end do
         end do
      end do
      call para_sum(f)

   contains

      !> rho(ig) = <a|exp(i(q+G).r)|b> of two periodic parts: one axis after
      !> the other, i3 (fastest) first
      subroutine density(a, b, rho)
         complex(dp), intent(in)  :: a(g%nr), b(g%nr)
         complex(dp), intent(out) :: rho(ng)
         complex(dp), allocatable :: t0(:), t1(:,:), t2(:,:,:)
         integer :: top2, top3, low3, low2, i1, ig
         top3 = maxval(gg(3,:)); low3 = minval(gg(3,:))
         top2 = maxval(gg(2,:)); low2 = minval(gg(2,:))
         allocate(t0(g%nr), t1(low3:top3, g%n2*g%n1), t2(low3:top3, low2:top2, g%n1))
         t0 = conjg(a)*b
         call zgemm('T', 'N', top3-low3+1, g%n1*g%n2, g%n3, cmplx(g%dv, 0.0_dp, dp), &
                    e3(1,low3), g%n3, t0, g%n3, zero, t1, top3-low3+1)
         do i1 = 1, g%n1
            call zgemm('N', 'N', top3-low3+1, top2-low2+1, g%n2, (1.0_dp, 0.0_dp), &
                       t1(low3,(i1-1)*g%n2+1), top3-low3+1, e2(1,low2), g%n2, zero, &
                       t2(low3,low2,i1), top3-low3+1)
         end do
         rho = zero
         do i1 = 1, g%n1
            do ig = 1, ng
               rho(ig) = rho(ig) + e1(i1,gg(1,ig))*t2(gg(3,ig),gg(2,ig),i1)
            end do
         end do
      end subroutine density
   end subroutine screened_term

   !> f_xc from the pair functions y(G,p) and F_W, by singular values.
   subroutine invert_pairs(g, ng, np, y, fw, fx)
      type(qe_grid), intent(in)  :: g
      integer,       intent(in)  :: ng, np
      complex(dp),   intent(in)  :: y(ng,np), fw(np,np)
      complex(dp),   intent(out) :: fx(ng,ng)
      complex(dp), allocatable :: a(:,:), u(:,:), zh(:,:), t(:,:), h(:,:), work(:)
      real(dp),    allocatable :: sv(:), rwork(:)
      complex(dp) :: wq(1)
      real(dp) :: lost
      integer  :: n, info, r, i, near
      complex(dp), parameter :: one = (1.0_dp, 0.0_dp)
      n = min(ng, np)
      allocate(a(ng,np), u(ng,n), zh(n,np), sv(n), rwork(5*n))
      a = y
      call zgesvd('S', 'S', ng, np, a, ng, sv, u, ng, zh, n, wq, -1, rwork, info)
      allocate(work(int(real(wq(1)))))
      call zgesvd('S', 'S', ng, np, a, ng, sv, u, ng, zh, n, work, size(work), rwork, info)
      if (info /= 0 .or. sv(1) <= 0.0_dp) call bee_error('fxc_static', &
         'singular values of the pair functions: zgesvd failed')
      r = count(sv > fxc_tol*sv(1))
      near = count(abs(sv/(fxc_tol*sv(1)) - 1.0_dp) < 0.2_dp)
      write(stdout,'(a,i0,a,i0,a,es10.3)') ' independent pair functions (rank): ', r, ' of ', &
         np, '; smallest singular value kept (relative):', sv(r)/sv(1)
      if (near > 0) write(stdout,'(a,i0,a)') ' NOTE: ', near, &
         ' singular value(s) within 20% of fxc_tol: rounding can change the rank'

      ! h = Z^H F_W Z in the space that is kept
      allocate(t(r,np), h(r,r))
      call zgemm('N', 'N', r, np, np, one, zh, n, fw, np, zero, t, r)
      call zgemm('N', 'C', r, r, np, one, t, r, zh, n, zero, h, r)
      ! F_W is Hermitian: |F_W - P F_W P|^2 = |F_W|^2 - |P F_W P|^2
      lost = sqrt(max(sum(abs(fw)**2) - sum(abs(h)**2), 0.0_dp)/sum(abs(fw)**2))
      write(stdout,'(a,es10.3)') ' part of the screened term that f_xc misses:', lost
      do i = 1, r
         h(:,i) = h(:,i)/(sv(1:r)*sv(i))
      end do
      deallocate(t); allocate(t(ng,r))
      call zgemm('N', 'N', ng, r, r, one, u, ng, h, r, zero, t, ng)
      call zgemm('N', 'C', ng, ng, r, cmplx(g%volume, 0.0_dp, dp), t, ng, u, ng, &
                 zero, fx, ng)
   end subroutine invert_pairs

   !> fxcg_file, the layout of tools/fxc_to_bee.py with one q (q -> 0).
   subroutine write_fxc(w, ng, fx)
      type(w_data), intent(in) :: w
      integer,      intent(in) :: ng
      complex(dp),  intent(in) :: fx(ng,ng)
      integer :: u
      open(newunit=u, file=fxcg_file, access='stream', form='unformatted', &
           status='replace', action='write')
      write(u) 'BEEFXC01', int([ng, 1, 1], i4), int(w%mill0(:,1:ng), i4)
      write(u) optical_q, [0.0_dp, 0.0_dp, 0.0_dp], w%qpg0(1:ng), fx
      close(u)
      write(stdout,'(a)') ' written '//trim(fxcg_file)//' (f_xc(G,G'') at q -> 0)'
   end subroutine write_fxc

   !> Every rank reads the file.
   subroutine read_w(w)
      type(w_data), intent(out) :: w
      character(len=8) :: tag
      integer(i4) :: h(4)
      integer(i4), allocatable :: i2(:,:)
      real(dp),    allocatable :: qpg(:,:)
      integer :: u, ios
      open(newunit=u, file=w_screened_file, access='stream', form='unformatted', &
           status='old', action='read', iostat=ios)
      if (ios /= 0) call bee_error('fxc_static', 'cannot open w_screened_file '// &
                                   trim(w_screened_file))
      read(u, iostat=ios) tag
      if (ios /= 0 .or. tag /= 'BEEW0001') call bee_error('fxc_static', &
         trim(w_screened_file)//' was not written by calculation = ''import_yambo''')
      read(u) h(1:3)
      w%ng = h(1); w%nq = h(2); w%nqbz = h(3)
      allocate(i2(3,w%ng), w%q(3,w%nq), qpg(w%ng,w%nq), w%w(w%ng,w%ng,w%nq))
      read(u) i2
      w%mill = i2
      read(u) w%q
      read(u) qpg
      deallocate(i2); allocate(i2(11,w%nqbz))
      read(u) i2
      w%star = i2
      read(u) w%w
      read(u, iostat=ios) tag
      if (ios /= 0 .or. tag /= 'PAIRDATA') call bee_error('fxc_static', &
         trim(w_screened_file)//' comes from an older version: run import_yambo again')
      read(u) h
      if (h(1) /= nk) call bee_error('fxc_static', 'nk of the input is not that of '// &
                                     trim(w_screened_file))
      w%ng0 = h(2); w%ng_x = h(3); w%ng_w = h(4)
      deallocate(i2)
      allocate(w%k(3,nk), i2(3,w%ng0), w%qpg0(w%ng0))
      read(u) w%k
      read(u) i2
      w%mill0 = i2
      read(u, iostat=ios) w%qpg0
      if (ios /= 0) call bee_error('fxc_static', trim(w_screened_file)//' is incomplete')
      close(u)
   end subroutine read_w

   !> Largest |component| of the q points, rounded up.
   pure function max_q(w) result(m)
      type(w_data), intent(in) :: w
      integer :: m(3), iq
      m = 0
      do iq = 1, w%nqbz
         m = max(m, ceiling(abs(matmul(real(reshape(w%star(3:11,iq), [3,3]), dp), &
                                       w%q(:,w%star(1,iq))))))
      end do
   end function max_q

   !> e(i,j) = exp(2 pi i j i/n), j = -m..m
   subroutine axis_phases(n, m, e)
      integer, intent(in) :: n, m
      complex(dp), allocatable, intent(out) :: e(:,:)
      integer :: i, j
      allocate(e(n,-m:m))
      do j = -m, m
         do i = 1, n
            e(i,j) = phase(real(modulo(i*j, n), dp)/n)
         end do
      end do
   end subroutine axis_phases

   elemental complex(dp) function phase(x)
      real(dp), intent(in) :: x
      phase = cmplx(cos(2.0_dp*pi*x), sin(2.0_dp*pi*x), dp)
   end function phase

end module bee_fxc_static
