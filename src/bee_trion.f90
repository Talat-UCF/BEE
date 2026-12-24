!> calculation = 'trion' with trion_model = 'three_particle' (default):
!> two electrons and one hole on the k mesh of the crystal,
!>
!>   |c1 k1, c2 k2, v k3>,   k3 = k1 + k2 - K,
!>
!> K = total momentum (k-point ik_trion). The Hamiltonian (docs, trions) is
!>
!>   H = eps_c1(k1) + eps_c2(k2) - eps_v(k3) + W(1,2) + U(1,h) + U(2,h)
!>
!> W: repulsion of the two electrons, with momentum transfer q,
!>   <c1 k1, c2 k2|W|c1' k1+q, c2' k2-q> = 1/(Nk V) sum_G w(q+G)
!>       rho[c1 k1, c1' k1+q](G) conj(rho[c2' k2-q, c2 k2](G))
!>   rho[n k, m k'](G) = <n k|exp(-i(q+G).r)|m k'>,  k' = k + q
!>   w(q+G) = v(q+G)/[epsilon_ee (1 + r0 |q+G|_xy)], v as coulomb_sum
!> U: electron-hole attraction, for each electron with the hole,
!>   eh_kernel = 'direct': the screened attraction of the same w,
!>       -1/(Nk V) sum_G w(q+G) rho[c1 k1, c1' k1+q](G) conj(rho[v k3, v' k3+q](G))
!>   eh_kernel = 'LR': the TDDFT kernel LR of the exciton run for pairs of
!>       momentum Q = k1 - k3 = K - k2 (the other electron does not move)
!>
!> The orbital part is symmetric (electron spins paired, 'singlet') or
!> antisymmetric ('triplet') in the two electrons; the two cases are solved one
!> after the other in the basis a <= b, a = (c,k). With spinor wavefunctions
!> only antisymmetric states exist. The exciton energies E_X(Q) of the same U
!> are found for every Q of the mesh; the trion is bound if its energy is below
!> min_k2 [E_X(K - k2) + eps_c(k2)].
!>
!> Parallel: rank i keeps W and U of its q (3 Nk^3 numbers in total for one
!> valence and one conduction band) and its rows of the eigenvectors.
module bee_trion
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io,      only: open_new
   use bee_qe,      only: qe_grid, grid_setup, reciprocal_vectors, read_weights
   use bee_pairs,   only: psi_grid, read_psi_grid, g_list, coulomb_g
   use bee_solver,  only: two_particle_h, lowest_states
   use bee_kernels, only: read_kpoints, lap_time
   use bee_casida,  only: read_band_energies
   use bee_yambo_w, only: yambo_w_setup, yambo_w_matrix, gram_w
   implicit none
   private
   public :: run_trion, pair_ft, gram, screened, write_w_model

   type :: block4                             !< single precision: half the memory,
      complex(sp), allocatable :: a(:,:)      !< errors of about 1e-7 eV
   end type block4
   type :: factor
      complex(dp), allocatable :: a(:,:)
   end type factor

   integer :: nel = 0                         !< one-electron states (c,k)
   integer :: j0 = 1, j1 = 0                  !< q-points of this rank
   integer :: sym = 1                         !< +1 singlet, -1 triplet
   logical :: spinors = .false.
   real(dp) :: spin = 2.0_dp                  !< sum of the k weights (1: spinors)
   integer,      allocatable :: kpq(:,:)      !< (k,j): k + q_j
   integer,      allocatable :: kmq(:,:)      !< (k,j): k - q_j
   integer,      allocatable :: kh(:,:)       !< (k1,k2): k1 + k2 - K
   integer,      allocatable :: jq(:)         !< (k2): q_j = K - k2
   type(block4), allocatable :: wee(:), weh(:)
   type(factor), allocatable :: ylr(:)
   integer,      allocatable :: ba(:), bb(:), bv(:)   !< basis of this rank
   real(dp),     allocatable :: ec(:,:), ev(:,:)      !< (band, k), Hartree

   interface
      subroutine zgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
         import :: dp
         character, intent(in) :: ta, tb
         integer, intent(in) :: m, n, k, lda, ldb, ldc
         complex(dp), intent(in) :: alpha, beta, a(lda,*), b(ldb,*)
         complex(dp), intent(inout) :: c(ldc,*)
      end subroutine zgemm
      subroutine zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
         import :: dp
         character, intent(in) :: jobz, uplo
         integer, intent(in) :: n, lda, lwork
         complex(dp), intent(inout) :: a(lda,*)
         real(dp), intent(out) :: w(*), rwork(*)
         complex(dp), intent(inout) :: work(*)
         integer, intent(out) :: info
      end subroutine zheev
   end interface
   complex(dp), parameter :: one = (1.0_dp, 0.0_dp)

contains

   subroutine run_trion()
      type(qe_grid)  :: g
      type(psi_grid) :: w
      real(dp), allocatable :: xk(:,:), ex(:), eb(:,:), en(:), wk(:), wmax(:)
      integer,  allocatable :: comp(:,:)
      real(dp) :: eref, thr
      integer  :: i, u, k, kthr
      if (nk < 1 .or. iv < 1 .or. ic < 1) call bee_error('run_trion', &
         'set nk, iv and ic (&system, &kernel)')
      if (nbnd_file < max(iv, ic + n_cond - 1)) nbnd_file = max(iv, ic + n_cond - 1)
      if (ik_trion == 0) ik_trion = ik_ref
      call grid_setup(n1, n2, n3, a1, a2, a3, g)
      allocate(wk(nk))
      call read_weights(weight_file, nk, wk)
      spin = sum(wk)
      allocate(xk(3, nk))
      call read_kpoints(xk)
      call momentum_tables(xk)
      call read_band_energies(eb)
      allocate(ec(n_cond, nk), ev(n_val, nk))
      ec = (eb(ic:ic+n_cond-1, :) + scissor)/hartree_ev
      ev = eb(iv-n_val+1:iv, :)/hartree_ev
      eref = 2.0_dp*ec(1, ik_ref) - ev(n_val, ik_ref)
      nel = nk*n_cond
      if (ionode) then
         write(stdout,'(a,i0,a,i0,a,i0,a)') ' trion: two electrons and a hole, ', nk, &
            ' k-points, ', n_val, ' valence x ', n_cond, ' conduction bands'
         write(stdout,'(a,i0,a,3f10.6)') ' total momentum: k-point ', ik_trion, ',', &
            xk(:, ik_trion)
         call write_w_model()
         write(stdout,'(a)') ' electron-hole interaction: '//trim(eh_kernel)
         write(stdout,'(a,f10.3,a)') ' memory of the interactions, all ranks: ', &
            8.0e-9_dp*real(nk, dp)**3*(real(n_cond, dp)**4 + &
            merge(1, 0, eh_kernel == 'direct')*real(n_cond*n_val, dp)**2), ' GB'
      end if
      call read_psi_grid(psi_file, g, nk, nbnd_file, &
                         [(iv-n_val+i, i = 1, n_val), (ic+i-1, i = 1, n_cond)], w)
      call lap_time('wavefunctions read')
      spinors = w%npol == 2
      call interactions(g, w, xk)
      deallocate(w%psi)
      call lap_time('interactions')

      ! excitons of every momentum with the same electron-hole interaction
      allocate(ex(nk))
      call exciton_dispersion(ex)
      call lap_time('excitons of all momenta')
      thr = huge(1.0_dp); kthr = 0
      do k = 1, nk
         if (ex(jq(k)) + minval(ec(:,k)) < thr) then
            thr = ex(jq(k)) + minval(ec(:,k)); kthr = k
         end if
      end do
      if (ionode) then
         u = open_new('exciton_dispersion.dat')
         write(u,'(a)') '# q (crystal), lowest exciton energy (eV) from the gap at ik_ref'
         do i = 1, nk
            write(u,'(3f12.6,f16.8)') modulo(xk(:,i) - xk(:,1) + 1.0e-9_dp, 1.0_dp) - 1.0e-9_dp, &
               hartree_ev*(ex(i) - ec(1,ik_ref) + ev(n_val,ik_ref))
         end do
         close(u)
         write(stdout,'(a,f12.6,a)') ' lowest exciton, q = 0:   ', &
            hartree_ev*(ex(1) - ec(1,ik_ref) + ev(n_val,ik_ref)), ' eV from the gap at ik_ref'
         write(stdout,'(a,f12.6,a,i0,a)') ' exciton + free electron: ', &
            hartree_ev*(thr - eref), ' eV (electron at k-point ', kthr, '), the trion threshold'
         u = open_new('Eq0')
         write(u,'(a)') '# state, energy (eV) from 2 eps_c - eps_v at ik_ref, binding energy'// &
                        ' (eV, > 0: bound), spins of the electrons,'
         write(u,'(a)') '# largest component: k1 c1 (electron), k2 c2 (electron), k3 v (hole),'// &
                        ' weight'
      end if
      do i = 1, -1, -2
         if (spinors) then
            if (i == 1) cycle            ! only antisymmetric states exist
         else if ((trion_spin == 'singlet' .and. i == -1) .or. &
                  (trion_spin == 'triplet' .and. i ==  1)) then
            cycle
         end if
         sym = i
         if (ionode) write(stdout,'(a)') ' electron spins: '//spin_name()
         call solve(en, comp, wmax)
         if (ionode) then
            do k = 1, size(en)
               write(u,'(i6,2f16.8,2x,a,3(i7,i4),f9.4)') k, hartree_ev*(en(k) - eref), &
                  hartree_ev*(thr - en(k)), spin_name(), comp(:,k), wmax(k)
            end do
            write(stdout,'(a,f12.6,a,f12.6,a)') ' lowest trion:            ', &
               hartree_ev*(en(1) - eref), ' eV, binding energy ', hartree_ev*(thr - en(1)), ' eV'
         end if
      end do
      if (ionode) then
         close(u)
         write(stdout,'(a)') ' written Eq0, exciton_dispersion.dat'
      end if
   end subroutine run_trion

   function spin_name() result(s)
      character(len=7) :: s
      s = merge('singlet', 'triplet', sym == 1)
      if (spinors) s = 'spinors'
   end function spin_name

   !> kpq, kmq, kh, jq; q_j = k_j - k_1.
   subroutine momentum_tables(xk)
      real(dp), intent(in) :: xk(:,:)
      integer :: k, j
      call block_range(nk, rank, j0, j1)
      allocate(kpq(nk,nk), kmq(nk,nk), kh(nk,nk), jq(nk))
      do j = 1, nk
         do k = 1, nk
            kpq(k,j) = find(xk(:,k) + xk(:,j) - xk(:,1))
            kh(k,j)  = find(xk(:,k) + xk(:,j) - xk(:,ik_trion))
         end do
         do k = 1, nk
            kmq(kpq(k,j), j) = k
         end do
         jq(j) = find(xk(:,ik_trion) - xk(:,j) + xk(:,1))
      end do
   contains
      integer function find(x) result(p)
         real(dp), intent(in) :: x(3)
         real(dp) :: d(3)
         do p = 1, nk
            d = xk(:,p) - x
            if (all(abs(d - anint(d)) < 1.0e-5_dp)) return
         end do
         call bee_error('momentum_tables', 'the k-points of '//trim(kpoints_file)// &
            ' are not a full uniform mesh')
      end function find
   end subroutine momentum_tables

   ! ------------------------------------------------------- interactions
   !> wee(j), weh(j) (or ylr(j)) of the q_j of this rank. All ranks take part
   !> in every q, because each holds a part of the grid only.
   subroutine interactions(g, w, xk)
      type(qe_grid),  intent(in) :: g
      type(psi_grid), intent(in) :: w
      real(dp),       intent(in) :: xk(:,:)
      integer,     allocatable :: mill(:,:), milw(:,:)
      complex(dp), allocatable :: rc(:,:), rv(:,:), rx(:,:), wm(:,:,:)
      real(dp),    allocatable :: v(:)
      real(dp) :: q(3), b(3,3)
      integer  :: j, own, ng, nw, ig, i
      logical  :: slab, direct, yambo
      slab = coulomb_sum == 'slab'
      yambo = len_trim(yambo_w_dir) > 0
      if (yambo) call yambo_w_setup(g)
      direct = eh_kernel == 'direct'
      b = 2.0_dp*pi*reciprocal_vectors(g)
      allocate(wee(j0:j1), weh(j0:j1), ylr(j0:j1))
      do j = 1, nk
         own = block_owner(nk, j)
         q = xk(:,j) - xk(:,1)
         q = q - anint(q)
         if (slab .and. abs(q(3)) > 1.0e-8_dp) call bee_error('interactions', &
            'coulomb_sum = ''slab'' needs a k mesh in the plane of the layer')
         call g_list(g, g_cutoff, mill, q)
         ng = size(mill, 2)
         if (ionode .and. j == 1 .and. .not. (yambo .and. direct)) &
            write(stdout,'(a,i0,a)') ' plane waves: ', ng, &
            ' (|q+G|^2 < g_cutoff)'
         if (yambo) then
            call yambo_w_matrix(g, q, own, milw, wm)
         else
            milw = mill
         end if
         nw = size(milw, 2)
         allocate(rc(nw, n_cond**2*nk), rv(nw, merge(n_val**2*nk, 0, direct)), &
                  rx(ng, merge(0, n_val*n_cond*nk, direct)), v(ng))
         call pair_ft(g, w, q, kpq(:,j), milw, n_val, n_cond, n_val, n_cond, own, rc)
         if (direct) then
            call pair_ft(g, w, q, kpq(:,j), milw, 0, n_val, 0, n_val, own, rv)
         else
            call pair_ft(g, w, q, kpq(:,j), mill, 0, n_val, n_val, n_cond, own, rx)
         end if
         if (rank == own) then
            if (yambo) then
               wm = wm/(nk*g%volume)
               wee(j)%a = cmplx(gram_w(rc, wm, rc), kind=sp)
               if (direct) weh(j)%a = cmplx(-gram_w(rc, wm, rv), kind=sp)
            else
               do ig = 1, ng
                  v(ig) = screened(g, b, q, mill(:,ig), slab)/(nk*g%volume)
               end do
               wee(j)%a = cmplx(gram(rc, v, rc), kind=sp)
               if (direct) weh(j)%a = cmplx(-gram(rc, v, rv), kind=sp)
            end if
            if (.not. direct) then
               do ig = 1, ng          ! F = y^H y with the sign put back in h_eh
                  v(ig) = coulomb_g(g, b, mill(:,ig), slab, q)*abs(alpha_lr)/(4.0_dp*pi) &
                          /epsilon*spin/(nk*g%volume)
               end do
               ylr(j)%a = rx
               do i = 1, size(rx, 2)
                  ylr(j)%a(:,i) = sqrt(v)*rx(:,i)
               end do
            end if
         end if
         deallocate(rc, rv, rx, v)
      end do
   end subroutine interactions

   subroutine write_w_model()
      if (len_trim(yambo_w_dir) > 0) then
         write(stdout,'(a)') ' W: static W(q,G,G'') of the Yambo run '//trim(yambo_w_dir)// &
            ' (epsilon_ee and screening_length are not used)'
      else
         write(stdout,'(a,f8.4,a,f10.4,a)') ' W: v/[epsilon_ee (1 + r0 q)], epsilon_ee =', &
            epsilon_ee, ', r0 =', screening_length, ' bohr, Coulomb sum '''// &
            trim(coulomb_sum)//''''
      end if
   end subroutine write_w_model

   !> a^T diag(v) conj(b)
   function gram(a, v, b) result(c)
      complex(dp), intent(in) :: a(:,:), b(:,:)
      real(dp),    intent(in) :: v(:)
      complex(dp), allocatable :: c(:,:), t(:,:)
      integer :: i
      allocate(c(size(a,2), size(b,2)), t(size(b,1), size(b,2)))
      do i = 1, size(b, 2)
         t(:,i) = v*conjg(b(:,i))
      end do
      call zgemm('T', 'N', size(a,2), size(b,2), size(a,1), one, a, size(a,1), t, size(t,1), &
                 zero, c, size(c,1))
   end function gram

   !> w(q+G). The divergence at q + G = 0 is replaced by the average of w over
   !> the cell of the k mesh around q = 0 (a sphere, or for a layer a disc, of
   !> the same size).
   real(dp) function screened(g, b, q, m, slab) result(v)
      type(qe_grid), intent(in) :: g
      real(dp),      intent(in) :: b(3,3), q(3)
      integer,       intent(in) :: m(3)
      logical,       intent(in) :: slab
      integer, parameter :: np = 2000
      real(dp) :: k(3), qs, x, l, s
      integer  :: i
      k = matmul(b, q + m)
      if (sum(k**2) < 1.0e-14_dp) then
         if (slab) then
            l  = sqrt(sum(g%avec(:,3)**2))
            qs = sqrt(4.0_dp*pi*l/(nk*g%volume))
            s = 0.0_dp
            do i = 1, np
               x = (i - 0.5_dp)*qs/np
               s = s + (1.0_dp - exp(-0.5_dp*x*l))/(x*(1.0_dp + screening_length*x))
            end do
            v = 4.0_dp*pi*s*(qs/np)*2.0_dp/qs**2/epsilon_ee
         else
            qs = (6.0_dp*pi**2/(nk*g%volume))**(1.0_dp/3.0_dp)
            v = 12.0_dp*pi/(qs**2*epsilon_ee)
         end if
         return
      end if
      v = coulomb_g(g, b, m, slab, q)/epsilon_ee
      if (slab) then
         k = k - g%avec(:,3)*sum(k*g%avec(:,3))/sum(g%avec(:,3)**2)
         v = v/(1.0_dp + screening_length*sqrt(sum(k**2)))
      end if
   end function screened

   !> r(G, (n,m,k)) = dV sum_r conj(psi_nk) psi_m,k+q exp(-i(q+G).r), on rank own:
   !> n = bands o1+1..o1+m1, m = bands o2+1..o2+m2 of w. The sum over the grid is
   !> done along a3 first, then in the plane of a1 and a2. kq(k) = k+q, or 0: r = 0.
   subroutine pair_ft(g, w, q, kq, mill, o1, m1, o2, m2, own, r)
      type(qe_grid),  intent(in)  :: g
      type(psi_grid), intent(in)  :: w
      real(dp),       intent(in)  :: q(3)
      integer,        intent(in)  :: kq(:), mill(:,:), o1, m1, o2, m2, own
      complex(dp),    intent(out) :: r(:,:)
      complex(dp), allocatable :: ez(:,:), exy(:,:), f(:,:), a(:,:), c(:,:)
      integer,     allocatable :: ixy(:), mxy(:,:)
      integer :: col0, col1, ncol, m3, nz, ng, nxy, ig, i, i3, k, n, m, is, ir, p, col
      r = zero
      ng = size(mill, 2)
      m3 = maxval(abs(mill(3,:))); nz = 2*m3 + 1
      ! different (m1,m2) of the list
      allocate(ixy(ng), mxy(2, ng))
      nxy = 0
      do ig = 1, ng
         ixy(ig) = 0
         do i = 1, nxy
            if (all(mxy(:,i) == mill(1:2,ig))) ixy(ig) = i
         end do
         if (ixy(ig) == 0) then
            nxy = nxy + 1; mxy(:,nxy) = mill(1:2,ig); ixy(ig) = nxy
         end if
      end do
      if (w%r1 >= w%r0) then
         col0 = (w%r0 - 1)/g%n3; col1 = (w%r1 - 1)/g%n3; ncol = col1 - col0 + 1
         allocate(ez(g%n3, nz), exy(ncol, nxy), f(g%n3, ncol), a(nz, ncol), c(nz, nxy))
         do i = 1, nz
            do i3 = 1, g%n3
               ez(i3,i) = expi((q(3) + i - 1 - m3)*real(i3, dp)/g%n3)
            end do
         end do
         do i = 1, nxy
            do col = 1, ncol
               ir = (col0 + col - 1)*g%n3 + 1
               exy(col,i) = expi(dot_product(q(1:2) + mxy(:,i), g%frac(1:2,ir)))
            end do
         end do
         do k = 1, nk
            if (kq(k) == 0) cycle
            do m = 1, m2
               do n = 1, m1
                  p = n + m1*(m - 1 + m2*(k - 1))
                  f = zero
                  do is = 1, w%npol
                     do ir = w%r0, w%r1
                        col = (ir - 1)/g%n3
                        i3 = ir - col*g%n3
                        f(i3, col-col0+1) = f(i3, col-col0+1) + &
                           conjg(w%psi(ir,is,o1+n,k))*w%psi(ir,is,o2+m,kq(k))
                     end do
                  end do
                  call zgemm('T', 'N', nz, ncol, g%n3, cmplx(g%dv, 0.0_dp, dp), ez, g%n3, f, &
                             g%n3, zero, a, nz)
                  call zgemm('N', 'N', nz, nxy, ncol, one, a, nz, exy, ncol, zero, c, nz)
                  do ig = 1, ng
                     r(ig,p) = c(mill(3,ig) + m3 + 1, ixy(ig))
                  end do
               end do
            end do
         end do
      end if
      call para_reduce(r, size(r, kind=i8), own)
   contains
      pure complex(dp) function expi(x)
         real(dp), intent(in) :: x
         expi = cmplx(cos(2.0_dp*pi*x), -sin(2.0_dp*pi*x), dp)
      end function expi
   end subroutine pair_ft

   ! ------------------------------------------------------------ excitons
   !> Lowest exciton energy of every momentum q_j (Hartree):
   !>   [eps_c(k+q) - eps_v(k)] + U on the pairs (v k, c k+q).
   subroutine exciton_dispersion(ex)
      real(dp), contiguous, intent(out) :: ex(:)
      complex(dp), allocatable :: h(:,:), t(:,:), work(:)
      real(dp),    allocatable :: e(:), rwork(:)
      integer :: jx, jl, n, k, j, l, c, v, i, info, ir, mine
      n = n_val*n_cond*nk
      ex = 0.0_dp
      allocate(h(n, n), t(n, n), e(n), rwork(3*n), work(33*n))
      ! in every round each rank gets the matrix of one q and all solve together
      do l = 1, (nk + nproc - 1)/nproc
         mine = 0
         do ir = 0, nproc - 1
            call block_range(nk, ir, j, jl)
            jx = j + l - 1
            if (jx > jl) cycle
            if (ir == rank) mine = jx
            if (eh_kernel == 'direct') then
               call direct_part(jx, t)
               call para_reduce(t, size(t, kind=i8), ir)
               if (ir == rank) h = t
            end if
         end do
         if (mine == 0) cycle
         if (eh_kernel == 'LR') call lr_part(mine, h)
         do k = 1, nk
            do v = 1, n_val
               do c = 1, n_cond
                  i = c + n_cond*(v - 1 + n_val*(k - 1))
                  h(i,i) = h(i,i) + ec(c, kpq(k,mine)) - ev(v, k)
               end do
            end do
         end do
         call zheev('N', 'U', n, h, n, e, work, size(work), rwork, info)
         if (info /= 0) call bee_error('exciton_dispersion', 'ZHEEV failed')
         ex(mine) = e(1)
      end do
      call para_sum(ex)
   contains
      !> U of the q_j of this rank for the pairs (c,v,k) of momentum q_jx.
      subroutine direct_part(jx, h)
         integer,     intent(in)  :: jx
         complex(dp), intent(out) :: h(:,:)
         integer :: j, k, k2, kc, c, c2, v, v2, i, i2
         h = zero
         do j = j0, j1
            do k = 1, nk
               k2 = kpq(k, j); kc = kpq(k, jx)
               do v2 = 1, n_val
                  do c2 = 1, n_cond
                     i2 = c2 + n_cond*(v2 - 1 + n_val*(k2 - 1))
                     do v = 1, n_val
                        do c = 1, n_cond
                           i = c + n_cond*(v - 1 + n_val*(k - 1))
                           h(i,i2) = h(i,i2) + weh(j)%a(c + n_cond*(c2-1 + n_cond*(kc-1)), &
                                                        v + n_val*(v2-1 + n_val*(k-1)))
                        end do
                     end do
                  end do
               end do
            end do
         end do
      end subroutine direct_part

      !> -+ y^H y, pairs (c,v,k)
      subroutine lr_part(jx, h)
         integer,     intent(in)  :: jx
         complex(dp), intent(out) :: h(:,:)
         complex(dp), allocatable :: y(:,:)
         integer :: v, c, k
         allocate(y(size(ylr(jx)%a, 1), n))
         do k = 1, nk
            do v = 1, n_val
               do c = 1, n_cond
                  y(:, c + n_cond*(v-1 + n_val*(k-1))) = ylr(jx)%a(:, v + n_val*(c-1 + n_cond*(k-1)))
               end do
            end do
         end do
         call zgemm('C', 'N', n, n, size(y,1), cmplx(-sign(1.0_dp, alpha_lr), 0.0_dp, dp), &
                    y, size(y,1), y, size(y,1), zero, h, n)
      end subroutine lr_part
   end subroutine exciton_dispersion

   ! --------------------------------------------------------------- trions
   !> Lowest n_states trions of the spin case sym (energies in Hartree) and the
   !> largest component of each: comp = (k1,c1, k2,c2, k3,v), bands of the file.
   subroutine solve(en, comp, wmax)
      real(dp), allocatable, intent(out) :: en(:), wmax(:)
      integer,  allocatable, intent(out) :: comp(:,:)
      type(two_particle_h) :: h
      complex(dp), allocatable :: x(:,:)
      real(dp) :: w(nproc), z(6)
      integer :: a, b, v, n, i, j, k1, k2
      if (allocated(ba)) deallocate(ba, bb, bv)
      n = n_val*nel*(nel + sym)/2
      h%np = n; h%nt = n
      call block_range(n, rank, h%c0, h%c1)
      h%nloc = h%c1 - h%c0 + 1
      h%nl = h%nloc
      allocate(ba(max(0,h%nloc)), bb(max(0,h%nloc)), bv(max(0,h%nloc)), h%d(max(0,h%nloc)))
      i = 0
      do v = 1, n_val
         do b = 1, nel
            do a = 1, b - merge(0, 1, sym == 1)
               i = i + 1
               if (i < h%c0 .or. i > h%c1) cycle
               ba(i-h%c0+1) = a; bb(i-h%c0+1) = b; bv(i-h%c0+1) = v
               k1 = (a - 1)/n_cond + 1; k2 = (b - 1)/n_cond + 1
               h%d(i-h%c0+1) = ec(a - n_cond*(k1-1), k1) + ec(b - n_cond*(k2-1), k2) &
                               - ev(v, kh(k1,k2))
            end do
         end do
      end do
      if (ionode) write(stdout,'(a,i0)') ' matrix of order ', n
      h%add => interaction
      call lowest_states(h, min(n_states, n), solver_tol/hartree_ev, max_iter_eig, en, x, &
                         verbosity > 1)
      allocate(comp(6, size(en)), wmax(size(en)))
      do j = 1, size(en)
         w = 0.0_dp; z = 0.0_dp; i = 1
         if (h%nloc > 0) then
            i = maxloc(abs(x(1:h%nloc,j)), dim=1)
            w(rank+1) = abs(x(i,j))**2
         end if
         call para_sum(w)
         wmax(j) = maxval(w)
         if (rank + 1 == maxloc(w, dim=1)) then
            k1 = (ba(i) - 1)/n_cond + 1; k2 = (bb(i) - 1)/n_cond + 1
            z = [k1, ic + ba(i) - n_cond*(k1-1) - 1, k2, ic + bb(i) - n_cond*(k2-1) - 1, &
                 kh(k1,k2), iv - n_val + bv(i)]
         end if
         call para_sum(z)
         comp(:,j) = nint(z)
      end do
      call lap_time('trions, '//spin_name())
   end subroutine solve

   !> hx <- hx + (W + U) x for m vectors (rows of this rank).
   subroutine interaction(m, x, hx)
      integer,     intent(in)    :: m
      complex(dp), intent(in)    :: x(:,:)
      complex(dp), intent(inout) :: hx(:,:)
      complex(dp), allocatable :: t(:,:,:,:), y(:,:,:,:), z(:,:,:,:)
      real(dp), parameter :: s2 = sqrt(0.5_dp)
      integer :: i, a, b, v
      allocate(t(m, nel, nel, n_val), y(m, nel, nel, n_val), z(m, nel, nel, n_val))
      t = zero; y = zero; z = zero
      do i = 1, size(ba)
         a = ba(i); b = bb(i); v = bv(i)
         if (a == b) then
            t(:,a,a,v) = x(i,1:m)
         else
            t(:,a,b,v) = s2*x(i,1:m)
            t(:,b,a,v) = sym*s2*x(i,1:m)
         end if
      end do
      call para_sum_raw(t, size(t))
      call h_ee(m, t, y)
      call h_eh(m, t, z)          ! electron 1 with the hole; electron 2: exchange a and b
      call para_sum_raw(y, size(y))
      call para_sum_raw(z, size(z))
      do i = 1, size(ba)
         a = ba(i); b = bb(i); v = bv(i)
         if (a == b) then
            hx(i,1:m) = hx(i,1:m) + y(:,a,a,v) + 2.0_dp*z(:,a,a,v)
         else
            hx(i,1:m) = hx(i,1:m) + s2*(y(:,a,b,v) + sym*y(:,b,a,v)) &
                                  + 2.0_dp*s2*(z(:,a,b,v) + sym*z(:,b,a,v))
         end if
      end do
   end subroutine interaction

   subroutine h_ee(m, t, y)
      integer,     intent(in)    :: m
      complex(dp), intent(in)    :: t(m, nel, nel, n_val)
      complex(dp), intent(inout) :: y(m, nel, nel, n_val)
      integer :: j, k1, k2, k1p, k0, c1, c2, c1p, c2p, v, a, b, ap, bp
      complex(dp) :: f
      do v = 1, n_val
         do j = j0, j1
            do k2 = 1, nk
               k0 = kmq(k2, j)
               do c2 = 1, n_cond
                  b = c2 + n_cond*(k2 - 1)
                  do c2p = 1, n_cond
                     bp = c2p + n_cond*(k0 - 1)
                     do k1 = 1, nk
                        k1p = kpq(k1, j)
                        do c1p = 1, n_cond
                           ap = c1p + n_cond*(k1p - 1)
                           do c1 = 1, n_cond
                              a = c1 + n_cond*(k1 - 1)
                              f = wee(j)%a(c1 + n_cond*(c1p-1 + n_cond*(k1-1)), &
                                           c2p + n_cond*(c2-1 + n_cond*(k0-1)))
                              y(:,a,b,v) = y(:,a,b,v) + f*t(:,ap,bp,v)
                           end do
                        end do
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine h_ee

   subroutine h_eh(m, t, z)
      integer,     intent(in)    :: m
      complex(dp), intent(in)    :: t(m, nel, nel, n_val)
      complex(dp), intent(inout) :: z(m, nel, nel, n_val)
      complex(dp), allocatable :: x(:,:), g(:,:), r(:,:)
      integer :: j, k1, k2, k3, k1p, c1, c1p, v, v2, a, b, ap, c2, n, p, ng
      complex(dp) :: f
      if (eh_kernel == 'direct') then
         do j = j0, j1
            do v2 = 1, n_val
               do v = 1, n_val
                  do k2 = 1, nk
                     do c2 = 1, n_cond
                        b = c2 + n_cond*(k2 - 1)
                        do k1 = 1, nk
                           k1p = kpq(k1, j)
                           k3 = kh(k1, k2)
                           do c1p = 1, n_cond
                              ap = c1p + n_cond*(k1p - 1)
                              do c1 = 1, n_cond
                                 a = c1 + n_cond*(k1 - 1)
                                 f = weh(j)%a(c1 + n_cond*(c1p-1 + n_cond*(k1-1)), &
                                              v + n_val*(v2-1 + n_val*(k3-1)))
                                 z(:,a,b,v) = z(:,a,b,v) + f*t(:,ap,b,v2)
                              end do
                           end do
                        end do
                     end do
                  end do
               end do
            end do
         end do
         return
      end if
      ! LR: pairs (v k3, c k1 = k3 + Q), Q = K - k2, for every state of electron 2
      n = n_val*n_cond*nk
      allocate(x(n, m))
      do k2 = 1, nk
         j = jq(k2)
         if (j < j0 .or. j > j1) cycle
         ng = size(ylr(j)%a, 1)
         allocate(g(ng, m), r(n, m))
         do c2 = 1, n_cond
            b = c2 + n_cond*(k2 - 1)
            do k1 = 1, nk
               do c1 = 1, n_cond
                  do v = 1, n_val
                     p = v + n_val*(c1 - 1 + n_cond*(kh(k1,k2) - 1))
                     x(p,:) = t(:, c1 + n_cond*(k1-1), b, v)
                  end do
               end do
            end do
            call zgemm('N', 'N', ng, m, n, one, ylr(j)%a, ng, x, n, zero, g, ng)
            call zgemm('C', 'N', n, m, ng, cmplx(-sign(1.0_dp, alpha_lr), 0.0_dp, dp), &
                       ylr(j)%a, ng, g, ng, zero, r, n)
            do k1 = 1, nk
               do c1 = 1, n_cond
                  do v = 1, n_val
                     p = v + n_val*(c1 - 1 + n_cond*(kh(k1,k2) - 1))
                     z(:, c1 + n_cond*(k1-1), b, v) = z(:, c1 + n_cond*(k1-1), b, v) + r(p,:)
                  end do
               end do
            end do
         end do
         deallocate(g, r)
      end do
   end subroutine h_eh

end module bee_trion
