!> Pair kernels F(p,q) = <B_p| K |B_q> of many pairs, distributed over the
!> MPI ranks (used by calculation = 'kernel', see bee_kernels).
!>
!>  - Every rank keeps the wavefunctions of the bands of the pair basis only
!>    on its own part of the real-space grid (psi_grid), never the pair
!>    amplitudes B(r,p) of all pairs: these are built in blocks of columns.
!>  - Every rank owns a block of columns of F (block_range), so that no
!>    rank holds the full matrix.
!>  - 1/|r - r'| is applied with fast Fourier transforms on a grid of twice
!>    the size in each direction (zero padding), which gives the same double
!>    sum over grid points as the direct evaluation, for the home cell,
!>    the minimum image and the sum over images. The Coulomb interaction of
!>    the crystal (periodic, or cut off for a layer) uses the same transform
!>    with K(d) = (1/V) sum_G v(G) exp(iG.d).
module bee_pairs
   use bee_kinds
   use bee_parallel
   use bee_io,  only: open_old
   use bee_qe,  only: qe_grid, grid_index, reciprocal_vectors
   use bee_fft, only: next_pow2, fft_many
   implicit none
   private
   public :: psi_grid, read_psi_grid, pair_block, coulomb_fft, coulomb_setup, &
             coulomb_periodic, coulomb_g, g_list, &
             coulomb_apply, coulomb_potential, assemble_kernel, pair_densities

   integer, parameter, public :: k_local = 1, k_coulomb = 2, k_matrix = 3

   !> Wavefunctions psi(r, spin, band, k) on the grid points r0..r1 of this
   !> rank; bands: n_val valence bands, then n_cond conduction bands.
   type :: psi_grid
      integer :: r0 = 1, r1 = 0, npol = 1, nv = 0, nc = 0, nk = 0
      integer :: k_hole = 0        !< > 0: hole fixed at this k-point (trion)
      complex(dp), allocatable :: psi(:,:,:,:)
      !> pairs of momentum q: the electron at k is taken at kmap(k) = k + q;
      !> phase = exp(-iq.r) on r0..r1 leaves the cell-periodic part of B
      integer,     allocatable :: kmap(:)
      complex(dp), allocatable :: phase(:)
   end type psi_grid

   !> Fourier transform of K(r - r') on the doubled grid m(1) x m(2) x m(3)
   !> (index order m3, m2, m1; m3 along the fastest grid direction).
   type :: coulomb_fft
      integer :: m(3) = 0
      real(dp), allocatable :: kg(:,:,:)
   end type coulomb_fft

   interface
      subroutine zgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
         import :: dp
         character, intent(in) :: ta, tb
         integer, intent(in) :: m, n, k, lda, ldb, ldc
         complex(dp), intent(in) :: alpha, beta, a(lda,*), b(ldb,*)
         complex(dp), intent(inout) :: c(ldc,*)
      end subroutine zgemm
      subroutine dgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
         import :: dp
         character, intent(in) :: ta, tb
         integer, intent(in) :: m, n, k, lda, ldb, ldc
         real(dp), intent(in) :: alpha, beta, a(lda,*), b(ldb,*)
         real(dp), intent(inout) :: c(ldc,*)
      end subroutine dgemm
   end interface

contains

   !> Read the given bands of psi_file (text or binary, see bee_qe): rank 0
   !> reads one state at a time and sends every rank its grid points.
   subroutine read_psi_grid(fname, g, nk, nbnd, bands, w)
      character(len=*), intent(in)    :: fname
      type(qe_grid),    intent(in)    :: g
      integer,          intent(in)    :: nk, nbnd, bands(:)
      type(psi_grid),   intent(inout) :: w
      complex(dp), allocatable :: buf(:), sb(:), rb(:)
      character(len=8) :: tag
      complex(dp) :: z, head(1)
      integer(i4) :: hdr(5)
      integer :: u, ios, ik, ib, ir, i, j, is, n, r0, r1
      integer :: ns(0:nproc-1), nr(0:nproc-1), first(0:nproc-1), last(0:nproc-1)
      logical :: binary

      call para_range(1, g%nr, w%r0, w%r1)
      do i = 0, nproc - 1
         n = g%nr/nproc; j = mod(g%nr, nproc)          ! as para_range
         first(i) = 1 + i*n + min(i, j)
         last(i)  = first(i) + n - 1
         if (i < j) last(i) = last(i) + 1
      end do
      binary = .false.; u = 0
      if (ionode) then
         tag = ' '
         open(newunit=u, file=fname, access='stream', form='unformatted', &
              status='old', action='read', iostat=ios)
         if (ios /= 0) call bee_error('read_psi_grid', 'cannot open '//trim(fname))
         read(u, iostat=ios) tag
         binary = (tag == 'BEEPSI01' .or. tag == 'BEEPSI02')
         if (tag == 'BEEPSI02') w%npol = 2             ! spinors: up grid, down grid
         if (binary) then
            read(u, iostat=ios) hdr
            if (ios /= 0 .or. any(hdr /= [nk, nbnd, g%n1, g%n2, g%n3])) &
               call bee_error('read_psi_grid', trim(fname)//' does not match'// &
                  ' nk, nbnd_file, n1, n2, n3 of the input')
         else
            close(u)
            u = open_old(fname)
         end if
      end if
      head(1) = real(w%npol, dp)
      call para_bcast(head)
      w%npol = nint(real(head(1)))
      w%nk = nk
      n = w%r1 - w%r0 + 1
      allocate(w%psi(w%r0:w%r1, w%npol, size(bands), nk))
      allocate(buf(merge(g%nr*w%npol, 1, ionode)), sb(merge(g%nr*w%npol, 1, ionode)), &
               rb(max(1, n*w%npol)))
      ns = 0; nr = 0
      nr(0) = n*w%npol
      if (ionode) ns = (last - first + 1)*w%npol
      do ik = 1, nk
         do ib = 1, nbnd
            if (ionode) then
               if (binary) then
                  read(u, iostat=ios) buf
               else
                  do ir = 1, g%nr
                     read(u, *, iostat=ios) z
                     if (ios /= 0) exit
                     buf(ir) = z
                  end do
               end if
               if (ios /= 0) call bee_error('read_psi_grid', 'unexpected end of '// &
                  trim(fname)//' (check nk, nbnd_file, n1, n2, n3)')
            end if
            if (.not. any(bands == ib)) cycle
            if (ionode) then
               j = 0
               do i = 0, nproc - 1
                  r0 = first(i); r1 = last(i)
                  do is = 1, w%npol
                     sb(j+1:j+r1-r0+1) = buf((is-1)*g%nr+r0:(is-1)*g%nr+r1)
                     j = j + r1 - r0 + 1
                  end do
               end do
            end if
            call para_alltoallv(sb, ns, rb, nr)
            do i = 1, size(bands)
               if (bands(i) == ib) then
                  do is = 1, w%npol
                     w%psi(:, is, i, ik) = rb((is-1)*n+1:is*n)
                  end do
               end if
            end do
         end do
      end do
      if (ionode) close(u)
   end subroutine read_psi_grid

   !> Columns p0..p1 of B(r,p) = sum_spin psi_c conj(psi_v), or, with
   !> electron = .true., of the conduction states psi_c themselves (the spin
   !> components one after the other), on the grid points of this rank.
   subroutine pair_block(w, electron, p0, p1, b)
      type(psi_grid), intent(in)  :: w
      logical,        intent(in)  :: electron
      integer,        intent(in)  :: p0, p1
      complex(dp),    intent(out) :: b(:,:)
      integer :: p, k, kc, kv, jv, jc, is, n
      n = w%r1 - w%r0 + 1
      do p = p0, p1
         jc = mod(p - 1, w%nc) + 1
         if (electron) then
            k = (p - 1)/w%nc + 1
            do is = 1, w%npol
               b((is-1)*n+1:is*n, p-p0+1) = w%psi(:, is, w%nv+jc, k)
            end do
            cycle
         end if
         jv = mod((p - 1)/w%nc, w%nv) + 1
         k  = (p - 1)/(w%nc*w%nv) + 1
         kv = k; kc = k
         if (w%k_hole > 0) kv = w%k_hole
         if (allocated(w%kmap)) kc = w%kmap(k)
         b(1:n, p-p0+1) = w%psi(:, 1, w%nv+jc, kc)*conjg(w%psi(:, 1, jv, kv))
         do is = 2, w%npol
            b(1:n, p-p0+1) = b(1:n, p-p0+1) &
                             + w%psi(:, is, w%nv+jc, kc)*conjg(w%psi(:, is, jv, kv))
         end do
         if (allocated(w%phase)) b(1:n, p-p0+1) = w%phase*b(1:n, p-p0+1)
      end do
   end subroutine pair_block

   ! ----------------------------------------------------------- 1/|r - r'|
   !> Kernel of coulomb_apply: K(d) = sum_R 1/|d - R| for the grid
   !> differences d (without the term d = R = 0), or 1/|d| of the nearest
   !> image of d (minimum_image).
   subroutine coulomb_setup(g, shifts, minimum_image, c)
      type(qe_grid),     intent(in)  :: g
      integer,           intent(in)  :: shifts(:,:)
      logical,           intent(in)  :: minimum_image
      type(coulomb_fft), intent(out) :: c
      complex(dp), allocatable :: z(:,:,:)
      real(dp) :: df(3), dr(3), x
      integer  :: j1, j2, j3, d(3), n(3), is, m1, m2, m3
      n = [g%n1, g%n2, g%n3]
      c%m = [next_pow2(2*n(1)), next_pow2(2*n(2)), next_pow2(2*n(3))]
      where (n == 1) c%m = 1
      m1 = c%m(1); m2 = c%m(2); m3 = c%m(3)
      allocate(z(m3, m2, m1), c%kg(m3, m2, m1))
      z = zero
      do j1 = 0, m1 - 1
         d(1) = j1; if (2*j1 > m1) d(1) = j1 - m1
         if (abs(d(1)) >= n(1)) cycle
         do j2 = 0, m2 - 1
            d(2) = j2; if (2*j2 > m2) d(2) = j2 - m2
            if (abs(d(2)) >= n(2)) cycle
            do j3 = 0, m3 - 1
               d(3) = j3; if (2*j3 > m3) d(3) = j3 - m3
               if (abs(d(3)) >= n(3)) cycle
               df = real(d, dp)/real(n, dp)
               x = 0.0_dp
               if (minimum_image) then
                  if (any(d /= 0)) then
                     dr = matmul(g%avec, df - anint(df))
                     x = 1.0_dp/sqrt(sum(dr**2))
                  end if
               else
                  do is = 1, size(shifts, 2)
                     if (all(d == 0) .and. all(shifts(:,is) == 0)) cycle
                     dr = matmul(g%avec, df - real(shifts(:,is), dp))
                     x = x + 1.0_dp/sqrt(sum(dr**2))
                  end do
               end if
               z(j3+1, j2+1, j1+1) = x
            end do
         end do
      end do
      call fft3(z, c%m, c%m, -1)
      c%kg = real(z)/(real(m1, dp)*m2*m3)      ! with the 1/N of the inverse transform
   end subroutine coulomb_setup

   !> v(G) of 1/|r - r'| (bohr^2): 4 pi/G^2 in a crystal; for a layer (slab)
   !> with the interaction cut off at |z - z'| = |a3|/2,
   !>   4 pi/G^2 [1 - exp(-G_xy |a3|/2) cos(G_z |a3|/2)],
   !> so that the periodic images along a3 do not interact. 0 for G = 0.
   !> With q (crystal coordinates): v(q + G).
   real(dp) function coulomb_g(g, b, mill, slab, q) result(vg)
      type(qe_grid), intent(in) :: g
      real(dp),      intent(in) :: b(3,3)          !< reciprocal vectors (columns)
      integer,       intent(in) :: mill(3)
      logical,       intent(in) :: slab
      real(dp), optional, intent(in) :: q(3)
      real(dp) :: gv(3), g2, gz, gxy, l
      vg = 0.0_dp
      gv = real(mill, dp)
      if (present(q)) gv = gv + q
      if (all(abs(gv) < 1.0e-9_dp)) return
      gv = matmul(b, gv)
      g2 = sum(gv**2)
      vg = 4.0_dp*pi/g2
      if (.not. slab) return
      l  = sqrt(sum(g%avec(:,3)**2))
      gz = sum(gv*g%avec(:,3))/l
      gxy = sqrt(max(0.0_dp, g2 - gz**2))
      vg = vg*(1.0_dp - exp(-0.5_dp*gxy*l)*cos(0.5_dp*gz*l))
   end function coulomb_g

   !> Kernel of coulomb_apply for the crystal: K(d) = (1/V) sum_G v(G) exp(iG.d)
   !> over the G vectors of the grid (G /= 0, without the Nyquist planes).
   subroutine coulomb_periodic(g, slab, c)
      type(qe_grid),     intent(in)  :: g
      logical,           intent(in)  :: slab
      type(coulomb_fft), intent(out) :: c
      complex(dp), allocatable :: v(:,:,:), t(:,:,:), z(:,:,:)
      real(dp) :: b(3,3)
      integer  :: n(3), m1, m2, m3, j1, j2, j3, d1, d2, d3, l
      n = [g%n1, g%n2, g%n3]
      b = 2.0_dp*pi*reciprocal_vectors(g)
      if (slab) then
         if (abs(sum(g%avec(:,1)*g%avec(:,3))) + abs(sum(g%avec(:,2)*g%avec(:,3))) &
             > 1.0e-6_dp*sum(g%avec(:,3)**2)) call bee_error('coulomb_periodic', &
            'coulomb_sum = ''slab'' needs a3 perpendicular to the layer (a1, a2)')
      end if
      allocate(v(0:n(1)-1, 0:n(2)-1, 0:n(3)-1))
      do j3 = 0, n(3) - 1
         do j2 = 0, n(2) - 1
            do j1 = 0, n(1) - 1
               v(j1,j2,j3) = 0.0_dp
               if (2*j1 == n(1) .or. 2*j2 == n(2) .or. 2*j3 == n(3)) cycle
               v(j1,j2,j3) = coulomb_g(g, b, [miller(j1, n(1)), miller(j2, n(2)), &
                                             miller(j3, n(3))], slab)/g%volume
            end do
         end do
      end do
      ! G -> d, one direction after the other
      allocate(t, mold=v)
      t = zero
      do l = 0, n(1) - 1
         do j1 = 0, n(1) - 1
            t(j1,:,:) = t(j1,:,:) + phase(j1*l, n(1))*v(l,:,:)
         end do
      end do
      v = zero
      do l = 0, n(2) - 1
         do j2 = 0, n(2) - 1
            v(:,j2,:) = v(:,j2,:) + phase(j2*l, n(2))*t(:,l,:)
         end do
      end do
      t = zero
      do l = 0, n(3) - 1
         do j3 = 0, n(3) - 1
            t(:,:,j3) = t(:,:,j3) + phase(j3*l, n(3))*v(:,:,l)
         end do
      end do
      c%m = [next_pow2(2*n(1)), next_pow2(2*n(2)), next_pow2(2*n(3))]
      where (n == 1) c%m = 1
      m1 = c%m(1); m2 = c%m(2); m3 = c%m(3)
      allocate(z(m3, m2, m1), c%kg(m3, m2, m1))
      z = zero
      do j1 = 0, m1 - 1
         d1 = j1; if (2*j1 > m1) d1 = j1 - m1
         if (abs(d1) >= n(1)) cycle
         do j2 = 0, m2 - 1
            d2 = j2; if (2*j2 > m2) d2 = j2 - m2
            if (abs(d2) >= n(2)) cycle
            do j3 = 0, m3 - 1
               d3 = j3; if (2*j3 > m3) d3 = j3 - m3
               if (abs(d3) >= n(3)) cycle
               z(j3+1, j2+1, j1+1) = real(t(modulo(d1, n(1)), modulo(d2, n(2)), &
                                            modulo(d3, n(3))))
            end do
         end do
      end do
      call fft3(z, c%m, c%m, -1)
      c%kg = real(z)/(real(m1, dp)*m2*m3)
   contains
      pure integer function miller(j, m)
         integer, intent(in) :: j, m
         miller = j
         if (2*j > m) miller = j - m
      end function miller
      pure complex(dp) function phase(j, m)
         integer, intent(in) :: j, m
         real(dp) :: x
         x = 2.0_dp*pi*mod(j, m)/real(m, dp)
         phase = cmplx(cos(x), sin(x), dp)
      end function phase
   end subroutine coulomb_periodic

   !> Miller indices of the G vectors with |G|^2 < ecut (Ry) that the grid
   !> can represent; G = 0 is the first one. With q (crystal coordinates):
   !> |q + G|^2 < ecut, and G = 0 in any case.
   subroutine g_list(g, ecut, mill, q)
      type(qe_grid),        intent(in)  :: g
      real(dp),             intent(in)  :: ecut
      integer, allocatable, intent(out) :: mill(:,:)
      real(dp), optional,   intent(in)  :: q(3)
      real(dp) :: b(3,3), q0(3)
      integer  :: h(3), i, j, k, n, pass
      q0 = 0.0_dp
      if (present(q)) q0 = q
      b = 2.0_dp*pi*reciprocal_vectors(g)
      h = ([g%n1, g%n2, g%n3] - 1)/2
      do pass = 1, 2
         n = 1
         do i = -h(1), h(1)
            do j = -h(2), h(2)
               do k = -h(3), h(3)
                  if (i == 0 .and. j == 0 .and. k == 0) cycle
                  if (sum(matmul(b, q0 + real([i,j,k], dp))**2) >= ecut) cycle
                  n = n + 1
                  if (pass == 2) mill(:,n) = [i, j, k]
               end do
            end do
         end do
         if (pass == 1) allocate(mill(3,n))
      end do
      mill(:,1) = 0
   end subroutine g_list

   !> v(r) <- sum_r' K(r - r') v(r') on the full grid (one function).
   subroutine coulomb_apply(g, c, v, z)
      type(qe_grid),     intent(in)    :: g
      type(coulomb_fft), intent(in)    :: c
      complex(dp),       intent(inout) :: v(g%nr)
      complex(dp),       intent(inout) :: z(c%m(3), c%m(2), c%m(1))   !< work
      integer :: i1, i2, i, n(3)
      n = [g%n1, g%n2, g%n3]
      z(:, :, 1:n(1)) = zero
      do i1 = 1, n(1)
         do i2 = 1, n(2)
            i = grid_index(g, i1, i2, 1)
            z(1:n(3), i2, i1) = v(i:i+n(3)-1)
         end do
      end do
      call fft3(z, c%m, n, -1, c%kg)
      do i1 = 1, n(1)
         do i2 = 1, n(2)
            i = grid_index(g, i1, i2, 1)
            v(i:i+n(3)-1) = z(1:n(3), i2, i1)
         end do
      end do
   end subroutine coulomb_apply

   !> 3-D transform of z(m3,m2,m1). Without kg: the forward transform. With
   !> kg: forward transform of a function that is zero outside the first
   !> n(1) x n(2) x n(3) points, product with kg, and inverse transform,
   !> of which only those points are valid on return.
   subroutine fft3(z, m, n, isign, kg)
      integer,     intent(in)    :: m(3), n(3), isign
      complex(dp), intent(inout) :: z(m(3), m(2), m(1))
      real(dp), optional, intent(in) :: kg(m(3), m(2), m(1))
      complex(dp), allocatable :: t(:,:), wk(:,:), p(:,:), wp(:,:)
      integer :: j1, j2, j3, dir, l
      integer, parameter :: lb = 32
      integer :: i0, i1
      allocate(t(n(2), m(3)), wk(n(2), m(3)), p(m(3), m(2)), wp(m(3), m(2)))
      do j1 = 1, n(1)                          ! along 3 (lines j2 <= n2), then 2
         t = transpose(z(:, 1:n(2), j1))
         call fft_many(t, wk, n(2), m(3), isign)
         p(:, 1:n(2)) = transpose(t)
         p(:, n(2)+1:) = zero
         call fft_many(p, wp, m(3), m(2), isign)
         z(:, :, j1) = p
      end do
      deallocate(t, wk)
      allocate(t(lb, m(1)), wk(lb, m(1)))
      do j2 = 1, m(2)                          ! along 1, in blocks of lb lines
         do i0 = 1, m(3), lb
            i1 = min(i0 + lb - 1, m(3))
            l = i1 - i0 + 1
            t = zero
            do j1 = 1, n(1)
               t(1:l, j1) = z(i0:i1, j2, j1)
            end do
            call fft_many(t, wk, lb, m(1), isign)
            if (present(kg)) then
               do j1 = 1, m(1)
                  t(1:l, j1) = t(1:l, j1)*kg(i0:i1, j2, j1)
               end do
               call fft_many(t, wk, lb, m(1), -isign)
               do j1 = 1, n(1)
                  z(i0:i1, j2, j1) = t(1:l, j1)
               end do
            else
               do j1 = 1, m(1)
                  z(i0:i1, j2, j1) = t(1:l, j1)
               end do
            end if
         end do
      end do
      if (.not. present(kg)) return
      dir = -isign
      deallocate(t, wk)
      allocate(t(n(2), m(3)), wk(n(2), m(3)))
      do j1 = 1, n(1)
         p = z(:, :, j1)
         call fft_many(p, wp, m(3), m(2), dir)
         t = transpose(p(:, 1:n(2)))
         call fft_many(t, wk, n(2), m(3), dir)
         do j3 = 1, n(3)
            z(j3, 1:n(2), j1) = t(:, j3)
         end do
      end do
   end subroutine fft3

   !> v(r) = sum_r' K(r - r') n(r') for a real function on the full grid.
   subroutine coulomb_potential(g, c, n, v)
      type(qe_grid),     intent(in)  :: g
      type(coulomb_fft), intent(in)  :: c
      real(dp),          intent(in)  :: n(g%nr)
      real(dp),          intent(out) :: v(g%nr)
      complex(dp), allocatable :: x(:), z(:,:,:)
      allocate(x(g%nr), z(c%m(3), c%m(2), c%m(1)))
      x = n
      call coulomb_apply(g, c, x, z)
      v = real(x)
   end subroutine coulomb_potential

   !> kb <- kb + fac K b for a block of nq functions distributed over the
   !> grid: each rank gets whole functions, applies K and sends them back.
   subroutine coulomb_block(g, c, w, nq, fac, b, kb)
      type(qe_grid),     intent(in)    :: g
      type(coulomb_fft), intent(in)    :: c
      type(psi_grid),    intent(in)    :: w
      integer,           intent(in)    :: nq
      real(dp),          intent(in)    :: fac
      complex(dp),       intent(in)    :: b(:,:)
      complex(dp),       intent(inout) :: kb(:,:)
      complex(dp), allocatable :: s(:), r(:), f(:,:), z(:,:,:)
      integer :: ns(0:nproc-1), nr(0:nproc-1), q0, q1, i, iq, n, c0, c1, j, nmine
      integer :: first(0:nproc-1), last(0:nproc-1)
      n = w%r1 - w%r0 + 1
      do i = 0, nproc - 1
         j = mod(g%nr, nproc)
         first(i) = 1 + i*(g%nr/nproc) + min(i, j)
         last(i)  = first(i) + g%nr/nproc - 1
         if (i < j) last(i) = last(i) + 1
      end do
      call block_range(nq, rank, q0, q1)
      nmine = q1 - q0 + 1
      do i = 0, nproc - 1
         call block_range(nq, i, c0, c1)
         ns(i) = n*(c1 - c0 + 1)
         nr(i) = (last(i) - first(i) + 1)*nmine
      end do
      allocate(s(max(1, n*nq)), r(max(1, g%nr*nmine)), f(g%nr, nmine))
      do iq = 1, nq                          ! block_range: functions in rank order
         s((iq-1)*n+1:iq*n) = b(1:n, iq)
      end do
      call para_alltoallv(s, ns, r, nr)
      j = 0
      do i = 0, nproc - 1
         do iq = 1, nmine
            f(first(i):last(i), iq) = r(j+1:j+last(i)-first(i)+1)
            j = j + last(i) - first(i) + 1
         end do
      end do
      allocate(z(c%m(3), c%m(2), c%m(1)))
      do iq = 1, nmine
         call coulomb_apply(g, c, f(:, iq), z)
      end do
      j = 0
      do i = 0, nproc - 1
         do iq = 1, nmine
            r(j+1:j+last(i)-first(i)+1) = f(first(i):last(i), iq)
            j = j + last(i) - first(i) + 1
         end do
      end do
      call para_alltoallv(r, nr, s, ns)
      do iq = 1, nq
         kb(1:n, iq) = kb(1:n, iq) + fac*s((iq-1)*n+1:iq*n)
      end do
   end subroutine coulomb_block

   ! ------------------------------------------------------------- kernels
   !> The columns of this rank of
   !>   F(p,q) = sum_r conj(B(r,p)) [ fr(r) B(r,q) + fac (K B_q)(r) ]
   !> kind = k_local: no K; k_coulomb: K of coul (FFT); k_matrix: the rows
   !> r0..r1 of the real symmetric matrix K(r',r) in kmat(:, r0:r1).
   !> nblock: pairs handled at a time.
   subroutine assemble_kernel(g, w, electron, np, kind, fr, fac, nblock, f, coul, kmat)
      type(qe_grid),  intent(in)  :: g
      type(psi_grid), intent(in)  :: w
      logical,        intent(in)  :: electron
      integer,        intent(in)  :: np, kind, nblock
      real(dp),       intent(in)  :: fr(g%nr), fac
      complex(dp),    intent(out) :: f(:,:)          !< (np, columns of this rank)
      type(coulomb_fft), optional, intent(in) :: coul
      real(dp),          optional, intent(in) :: kmat(:,:)
      complex(dp), allocatable :: bq(:,:), kb(:,:), bp(:,:), t(:,:), full(:,:)
      real(dp),    allocatable :: re(:,:), im(:,:), kre(:,:), kim(:,:)
      integer :: nloc, nrow, npol, ir, c0, c1, q0, q1, nq, p0, p1, i, is
      npol = 1
      if (electron) npol = w%npol
      nloc = w%r1 - w%r0 + 1
      nrow = nloc*npol
      allocate(bq(max(1,nrow), nblock), kb(max(1,nrow), nblock), bp(max(1,nrow), nblock), &
               t(np, nblock))
      if (kind == k_matrix) allocate(full(g%nr, nblock), re(g%nr, nblock), &
         im(g%nr, nblock), kre(max(1,nloc), nblock), kim(max(1,nloc), nblock))
      do ir = 0, nproc - 1
         call block_range(np, ir, c0, c1)
         do q0 = c0, c1, nblock
            q1 = min(q0 + nblock - 1, c1)
            nq = q1 - q0 + 1
            call pair_block(w, electron, q0, q1, bq)
            do i = 1, nq
               do is = 1, npol
                  kb((is-1)*nloc+1:is*nloc, i) = fr(w%r0:w%r1)*bq((is-1)*nloc+1:is*nloc, i)
               end do
            end do
            if (kind == k_coulomb) call coulomb_block(g, coul, w, nq, fac, bq, kb)
            if (kind == k_matrix) then
               full = zero
               full(w%r0:w%r1, 1:nq) = bq(1:nloc, 1:nq)
               call para_sum(full)
               re = real(full); im = aimag(full)
               if (nloc > 0) then
                  call dgemm('T', 'N', nloc, nq, g%nr, fac, kmat, g%nr, re, g%nr, &
                             0.0_dp, kre, max(1,nloc))
                  call dgemm('T', 'N', nloc, nq, g%nr, fac, kmat, g%nr, im, g%nr, &
                             0.0_dp, kim, max(1,nloc))
                  kb(1:nloc, 1:nq) = kb(1:nloc, 1:nq) + cmplx(kre(1:nloc, 1:nq), &
                                                              kim(1:nloc, 1:nq), dp)
               end if
            end if
            t = zero
            if (nrow > 0) then
               do p0 = 1, np, nblock
                  p1 = min(p0 + nblock - 1, np)
                  call pair_block(w, electron, p0, p1, bp)
                  call zgemm('C', 'N', p1-p0+1, nq, nrow, (1.0_dp, 0.0_dp), bp, &
                             max(1,nrow), kb, max(1,nrow), zero, t(p0,1), np)
               end do
            end if
            call para_reduce(t, int(np, i8)*nq, ir)
            if (rank == ir) f(:, q0-c0+1:q1-c0+1) = t(:, 1:nq)
         end do
      end do
   end subroutine assemble_kernel

   !> Plane-wave pair densities y(G,p) = dV sum_r exp(-iG.r) B(r,p) for the
   !> pairs p of this rank (Miller indices mill(3,ng)).
   subroutine pair_densities(g, w, np, mill, nblock, y)
      type(qe_grid),  intent(in)  :: g
      type(psi_grid), intent(in)  :: w
      integer,        intent(in)  :: np, mill(:,:), nblock
      complex(dp),    intent(out) :: y(:,:)
      complex(dp), allocatable :: e(:,:), b(:,:), t(:,:)
      real(dp) :: ph
      integer  :: ng, nloc, ig, ir, c0, c1, q0, q1, r
      ng = size(mill, 2)
      nloc = w%r1 - w%r0 + 1
      allocate(e(max(1,nloc), ng), b(max(1,nloc), nblock), t(ng, nblock))
      do ig = 1, ng
         do r = w%r0, w%r1
            ph = 2.0_dp*pi*dot_product(real(mill(:,ig), dp), g%frac(:,r))
            e(r-w%r0+1, ig) = cmplx(cos(ph), -sin(ph), dp)
         end do
      end do
      do ir = 0, nproc - 1
         call block_range(np, ir, c0, c1)
         do q0 = c0, c1, nblock
            q1 = min(q0 + nblock - 1, c1)
            t = zero
            if (nloc > 0) then
               call pair_block(w, .false., q0, q1, b)
               call zgemm('T', 'N', ng, q1-q0+1, nloc, cmplx(g%dv, 0.0_dp, dp), e, &
                          nloc, b, nloc, zero, t, ng)
            end if
            call para_reduce(t, int(ng, i8)*(q1-q0+1), ir)
            if (rank == ir) y(:, q0-c0+1:q1-c0+1) = t(:, 1:q1-q0+1)
         end do
      end do
   end subroutine pair_densities

end module bee_pairs
