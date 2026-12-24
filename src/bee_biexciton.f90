!> calculation = 'biexciton': two electrons and two holes on the k mesh of the
!> crystal,
!>
!>   |c1 k1, c2 k2, v3 k3, v4 k4>,   k1 + k2 - k3 - k4 = P,
!>
!> P = q_biexciton, the total momentum. The Hamiltonian (docs, biexcitons) is
!>
!>   H = eps_c1(k1) + eps_c2(k2) - eps_v3(k3) - eps_v4(k4)
!>       + W(1,2) + W(3,4) + U(1,3) + U(1,4) + U(2,3) + U(2,4)
!>
!> with the interactions of bee_trion: W the screened repulsion of two electrons
!> or two holes, U the electron-hole interaction eh_kernel. No momentum is kept
!> fixed and no interaction is left out.
!>
!> W(1,2) conserves k1 + k2 and W(3,4) conserves k3 + k4: with the amplitudes
!> ordered in blocks of S = k1 + k2 (then k3 + k4 = S - P) they are products of
!> small matrices, one for each S. U(1,3) conserves Q = k1 - k3: in blocks of Q
!> (then k2 - k4 = P - Q) it is the exciton matrix of momentum Q times the block.
!> Every multiplication by H moves the amplitudes from the S to the Q blocks and
!> back. U(1,4), U(2,3) and U(2,4) follow from U(1,3) by exchanging the electrons
!> or the holes. Cost of one multiplication: about nk^4 operations.
!>
!> The orbital part is symmetric (spins paired, 'singlet') or antisymmetric
!> ('triplet') in the electrons, and in the holes. Only a <= b, a = (c,k), is
!> kept, for electrons and for holes: one quarter of the amplitudes. With spinor
!> wavefunctions only antisymmetric states exist.
!>
!> The exciton energies E_X(Q) of the same U are found for every Q; a biexciton
!> is bound if its energy is below min_Q [E_X(Q) + E_X(P - Q)].
module bee_biexciton
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io,      only: open_new
   use bee_qe,      only: qe_grid, grid_setup, reciprocal_vectors, read_weights
   use bee_pairs,   only: psi_grid, read_psi_grid, g_list, coulomb_g
   use bee_solver,  only: two_particle_h, lowest_states
   use bee_kernels, only: read_kpoints, lap_time
   use bee_casida,  only: read_band_energies
   use bee_trion,   only: pair_ft, gram, screened, write_w_model
   use bee_yambo_w, only: yambo_w_setup, yambo_w_matrix, gram_w
   implicit none
   private
   public :: run_biexciton

   !> Interactions of one momentum transfer q; le(c,c',k), lh(v,v',k): row of the
   !> transition k -> k+q in the tables (0: one of the states is not used)
   type :: transfer
      complex(sp), allocatable :: ee(:,:), hh(:,:), eh(:,:)
      complex(dp), allocatable :: y(:,:)               !< eh_kernel = 'LR'
      integer,     allocatable :: le(:,:,:), lh(:,:,:)
   end type transfer
   type :: matrix
      complex(dp), allocatable :: a(:,:)
   end type matrix

   integer :: ne = 0, nh = 0                 !< one-particle states in use
   integer :: jp = 1                         !< P = k_jp - k_1
   integer :: j0 = 1, j1 = 0                 !< momentum transfers of this rank
   integer :: sye = 1, syh = 1               !< +1 singlet, -1 triplet
   logical :: spinors = .false.
   real(dp) :: spin = 2.0_dp                 !< sum of the k weights (1: spinors)
   integer, allocatable :: kpq(:,:)          !< (k,j): k + q_j, q_j = k_j - k_1
   integer, allocatable :: kmq(:,:)          !< (k,j): k - q_j
   integer, allocatable :: ae(:,:), ah(:,:)  !< (band,k): state number or 0
   integer, allocatable :: ke(:), be(:), kv(:), bv(:)   !< k and band of a state
   real(dp), allocatable :: ene(:), enh(:)   !< eps_c and -eps_v of the states
   integer, allocatable :: iee(:,:), ihh(:,:) !< pair (a,b) in its block, a <= b
   integer, allocatable :: ieh(:,:)          !< pair (a,s) in its block Q
   integer, allocatable :: nee(:), nhh(:), neh(:)       !< pairs in every block
   integer, allocatable :: own_s(:), own_q(:)           !< ranks of the blocks
   integer, allocatable :: ls(:), lq(:)      !< blocks S and Q of this rank
   integer, allocatable :: os(:), oq(:)      !< where they start
   type(transfer), allocatable :: wq(:)
   type(matrix),   allocatable :: we(:), wh(:), xq(:)
   ! amplitudes that go from S blocks to Q blocks: place in x and factor, on the
   ! other side the place in the Q blocks; numbers to and from every rank
   integer,  allocatable :: is(:), iq(:), ns(:), nr(:)
   real(dp), allocatable :: cs(:)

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

   subroutine run_biexciton()
      type(qe_grid)  :: g
      type(psi_grid) :: w
      real(dp), allocatable :: xk(:,:), eb(:,:), ex(:), en(:), wk(:), wmax(:)
      integer,  allocatable :: comp(:,:)
      real(dp) :: eref, egap, thr
      integer  :: i, j, k, u, jt
      if (nk < 1 .or. iv < 1 .or. ic < 1) call bee_error('run_biexciton', &
         'set nk, iv and ic (&system, &kernel)')
      if (nbnd_file < max(iv, ic + n_cond - 1)) nbnd_file = max(iv, ic + n_cond - 1)
      call grid_setup(n1, n2, n3, a1, a2, a3, g)
      allocate(wk(nk), xk(3, nk))
      call read_weights(weight_file, nk, wk)
      spin = sum(wk)
      call read_kpoints(xk)
      call momentum_tables(xk)
      call read_band_energies(eb)
      if (size(eb, 1) < ic + n_cond - 1) call bee_error('run_biexciton', &
         trim(band_energy_file)//' has fewer bands than ic + n_cond - 1')
      call one_particle_states(g, xk, eb)
      egap = (eb(ic, ik_ref) + scissor - eb(iv, ik_ref))/hartree_ev
      eref = 2.0_dp*egap
      call pairs_eh()
      if (ionode) then
         write(stdout,'(a,i0,a,i0,a,i0,a)') ' biexciton: two electrons and two holes, ', nk, &
            ' k-points, ', n_val, ' valence x ', n_cond, ' conduction bands'
         write(stdout,'(a,3f10.6)') ' total momentum (crystal):', q_biexciton
         if (e_window > 0.0_dp) write(stdout,'(a,f8.4,a)') ' only states within e_window =', &
            e_window, ' eV of the band edges'
         if (k_radius > 0.0_dp) write(stdout,'(a,f8.4,a)') ' only k-points within k_radius =', &
            k_radius, ' bohr^-1 of the points k_center'
         write(stdout,'(a,i0,a,i0,a,i0,a,i0,a)') ' states in use: ', ne, ' of ', nk*n_cond, &
            ' electron states, ', nh, ' of ', nk*n_val, ' hole states'
         call write_w_model()
         write(stdout,'(a)') ' electron-hole interaction: '//trim(eh_kernel)
      end if
      call read_psi_grid(psi_file, g, nk, nbnd_file, &
                         [(iv-n_val+i, i = 1, n_val), (ic+i-1, i = 1, n_cond)], w)
      call lap_time('wavefunctions read')
      spinors = w%npol == 2
      call interactions(g, w, xk)
      deallocate(w%psi)
      call lap_time('interactions')

      ! the exciton matrices of every momentum Q and their lowest energies
      allocate(ex(nk))
      call exciton_matrices(ex)
      call lap_time('excitons of all momenta')
      thr = huge(1.0_dp); jt = 1
      do j = 1, nk
         if (ex(j) + ex(kmq(jp,j)) < thr) then
            thr = ex(j) + ex(kmq(jp,j)); jt = j
         end if
      end do
      u = 0
      if (ionode) then
         u = open_new('exciton_dispersion.dat')
         write(u,'(a)') '# q (crystal), lowest exciton energy (eV) from the gap at ik_ref'
         do i = 1, nk
            if (neh(i) > 0) write(u,'(3f12.6,f16.8)') &
               modulo(xk(:,i) - xk(:,1) + 1.0e-9_dp, 1.0_dp) - 1.0e-9_dp, hartree_ev*(ex(i) - egap)
         end do
         close(u)
         if (neh(1) > 0) write(stdout,'(a,f12.6,a)') ' lowest exciton, q = 0:   ', &
            hartree_ev*(ex(1) - egap), ' eV from the gap at ik_ref'
         write(stdout,'(a,f12.6,a,3f9.5,a)') ' two free excitons:       ', &
            hartree_ev*(thr - eref), ' eV (one has q =', xk(:,jt) - xk(:,1), &
            '), the biexciton threshold'
         u = open_new('Eq0')
         write(u,'(a)') '# state, energy (eV) from 2 (eps_c - eps_v) at ik_ref, binding'// &
                        ' energy (eV, > 0: bound), spins of the electrons and of the holes,'
         write(u,'(a)') '# largest component: k1 c1, k2 c2 (electrons), k3 v3, k4 v4 (holes),'// &
                        ' weight'
      end if
      do i = 1, -1, -2
         if (.not. wanted(electron_spin, i)) cycle
         do j = 1, -1, -2
            if (.not. wanted(hole_spin, j)) cycle
            sye = i; syh = j
            if (ionode) write(stdout,'(a)') ' electron spins: '//spin_name(sye)// &
                                            ', hole spins: '//spin_name(syh)
            call solve(en, comp, wmax)
            if (.not. ionode) cycle
            do k = 1, size(en)
               write(u,'(i6,2f16.8,2(2x,a),4(i7,i4),f9.4)') k, hartree_ev*(en(k) - eref), &
                  hartree_ev*(thr - en(k)), spin_name(sye), spin_name(syh), comp(:,k), wmax(k)
            end do
            if (size(en) > 0) write(stdout,'(a,f12.6,a,f12.6,a)') ' lowest biexciton:        ', &
               hartree_ev*(en(1) - eref), ' eV, binding energy ', hartree_ev*(thr - en(1)), ' eV'
         end do
      end do
      if (ionode) then
         close(u)
         write(stdout,'(a)') ' written Eq0, exciton_dispersion.dat'
      end if
   contains
      logical function wanted(key, s)
         character(len=*), intent(in) :: key
         integer,          intent(in) :: s
         wanted = key == 'both' .or. (key == 'singlet' .eqv. s == 1)
         if (spinors) wanted = s == -1          ! only antisymmetric states exist
      end function wanted
   end subroutine run_biexciton

   function spin_name(s) result(t)
      integer, intent(in) :: s
      character(len=7) :: t
      t = merge('singlet', 'triplet', s == 1)
      if (spinors) t = 'spinors'
   end function spin_name

   ! ------------------------------------------------------------- tables
   !> kpq, kmq and jp from the coordinates of the k-points on their mesh.
   subroutine momentum_tables(xk)
      real(dp), intent(in) :: xk(:,:)
      character(len=*), parameter :: sub = 'momentum_tables'
      integer, allocatable :: c(:,:), at(:,:,:)
      real(dp) :: d(3)
      integer  :: n(3), i, j, k, m(3)
      allocate(c(3, nk))
      do i = 1, 3                             ! smallest n with n (k - k_1) integer
         do j = 1, nk
            n(i) = j
            if (all(abs(j*(xk(i,:) - xk(i,1)) - anint(j*(xk(i,:) - xk(i,1)))) < 1.0e-4_dp)) exit
         end do
      end do
      if (product(int(n, i8)) /= nk) call bee_error(sub, 'the k-points of '// &
         trim(kpoints_file)//' are not a full uniform mesh')
      allocate(at(0:n(1)-1, 0:n(2)-1, 0:n(3)-1), kpq(nk,nk), kmq(nk,nk))
      at = 0
      do k = 1, nk
         c(:,k) = modulo(nint(n*(xk(:,k) - xk(:,1))), n)
         at(c(1,k), c(2,k), c(3,k)) = k
      end do
      if (any(at == 0)) call bee_error(sub, 'the k-points of '// &
         trim(kpoints_file)//' are not a full uniform mesh')
      do j = 1, nk
         do k = 1, nk
            m = modulo(c(:,k) + c(:,j), n)
            kpq(k,j) = at(m(1), m(2), m(3))
            kmq(kpq(k,j), j) = k
         end do
      end do
      d = n*q_biexciton
      if (any(abs(d - anint(d)) > 1.0e-4_dp)) call bee_error(sub, &
         'q_biexciton must be the difference of two k-points of the mesh')
      m = modulo(nint(d), n)
      jp = at(m(1), m(2), m(3))
   end subroutine momentum_tables

   !> The electron and hole states in use: all, or those at the k-points within
   !> k_radius of a point k_center, and of these the ones within e_window of the
   !> lowest conduction and the highest valence energy.
   subroutine one_particle_states(g, xk, eb)
      type(qe_grid), intent(in) :: g
      real(dp),      intent(in) :: xk(:,:), eb(:,:)     !< eb(band, k), eV
      real(dp) :: cmin, vmax, win, b(3,3), d(3)
      logical  :: near(nk)
      integer  :: k, i, j, l, m, pass
      near = .true.
      if (k_radius > 0.0_dp) then
         near = .false.
         b = 2.0_dp*pi*reciprocal_vectors(g)
         do k = 1, nk
            do i = 1, n_center
               d = xk(:,k) - k_center(:,i)
               d = d - anint(d)
               do j = -1, 1
                  do l = -1, 1
                     do m = -1, 1
                        if (sum(matmul(b, d + [j, l, m])**2) <= (k_radius + 1.0e-6_dp)**2) &
                           near(k) = .true.
                     end do
                  end do
               end do
            end do
         end do
      end if
      if (.not. any(near)) call bee_error('one_particle_states', &
         'no k-point within k_radius of the points k_center')
      cmin = minval(minval(eb(ic:ic+n_cond-1, :), dim=1), mask=near)
      vmax = maxval(maxval(eb(iv-n_val+1:iv, :), dim=1), mask=near)
      win = huge(1.0_dp)
      if (e_window > 0.0_dp) win = e_window + 1.0e-6_dp
      allocate(ae(n_cond, nk), ah(n_val, nk))
      do pass = 1, 2
         ne = 0; nh = 0; ae = 0; ah = 0
         do k = 1, nk
            if (.not. near(k)) cycle
            do i = 1, n_cond
               if (eb(ic+i-1, k) - cmin > win) cycle
               ne = ne + 1; ae(i,k) = ne
               if (pass == 2) then
                  ke(ne) = k; be(ne) = i; ene(ne) = (eb(ic+i-1, k) + scissor)/hartree_ev
               end if
            end do
            do i = 1, n_val
               if (vmax - eb(iv-n_val+i, k) > win) cycle
               nh = nh + 1; ah(i,k) = nh
               if (pass == 2) then
                  kv(nh) = k; bv(nh) = i; enh(nh) = -eb(iv-n_val+i, k)/hartree_ev
               end if
            end do
         end do
         if (pass == 1) allocate(ke(ne), be(ne), ene(ne), kv(nh), bv(nh), enh(nh))
      end do
   end subroutine one_particle_states

   !> Numbers of the electron-hole pairs in the blocks Q, and the blocks of every
   !> rank.
   subroutine pairs_eh()
      real(dp), allocatable :: cost(:)
      integer :: a, s, j
      allocate(ieh(ne,nh), neh(nk))
      neh = 0
      do s = 1, nh
         do a = 1, ne
            j = kmq(ke(a), kv(s))              ! Q = k_a - k_s = k_j - k_1
            neh(j) = neh(j) + 1
            ieh(a,s) = neh(j)
         end do
      end do
      cost = real(neh, dp)**2*neh(kmq(jp,:))
      call share(cost, own_q, lq)
   end subroutine pairs_eh

   !> The same for the electron pairs and the hole pairs in the blocks S, which
   !> depend on the spins: (a,a) exists in singlets only (number 0 in triplets).
   subroutine pairs_ee_hh()
      real(dp), allocatable :: cost(:)
      if (allocated(iee)) deallocate(iee, ihh, nee, nhh)
      allocate(iee(ne,ne), ihh(nh,nh), nee(nk), nhh(nk))
      call number_pairs(ke, sye, iee, nee)
      call number_pairs(kv, syh, ihh, nhh)
      cost = real(nee, dp)*nhh(kmq(:,jp))
      call share(cost, own_s, ls)
   contains
      subroutine number_pairs(kn, sy, t, np)
         integer, intent(in)  :: kn(:), sy
         integer, intent(out) :: t(:,:), np(:)
         integer :: a, b, s
         np = 0; t = 0
         do b = 1, size(kn)
            do a = 1, b
               if (a == b .and. sy == -1) cycle
               s = kpq(kn(a), kn(b))
               np(s) = np(s) + 1
               t(a,b) = np(s); t(b,a) = np(s)
            end do
         end do
      end subroutine number_pairs
   end subroutine pairs_ee_hh

   !> Blocks for the ranks: the most expensive one first, each to the rank with
   !> the least work.
   subroutine share(cost, own, mine)
      real(dp),             intent(inout) :: cost(:)
      integer, allocatable, intent(out)   :: own(:), mine(:)
      real(dp) :: load(0:nproc-1)
      integer  :: i, j, r
      allocate(own(nk))
      load = 0.0_dp
      do i = 1, nk
         j = maxloc(cost, dim=1)
         r = minloc(load, dim=1) - 1
         own(j) = r
         load(r) = load(r) + max(cost(j), 1.0e-6_dp)
         cost(j) = -1.0_dp
      end do
      mine = pack([(i, i = 1, nk)], own == rank)
   end subroutine share

   ! ------------------------------------------------------- interactions
   !> wq(j) of the q_j of this rank. All ranks take part in every q, because each
   !> holds a part of the grid only.
   subroutine interactions(g, w, xk)
      type(qe_grid),  intent(in) :: g
      type(psi_grid), intent(in) :: w
      real(dp),       intent(in) :: xk(:,:)
      integer,     allocatable :: mill(:,:), milw(:,:), kq(:), pe(:), ph(:)
      complex(dp), allocatable :: rc(:,:), rv(:,:), rx(:,:), wm(:,:,:)
      real(dp),    allocatable :: v(:)
      real(dp) :: q(3), b(3,3)
      integer  :: j, own, ng, nw, ig, i, k, m, n
      logical  :: slab, direct, yambo
      slab = coulomb_sum == 'slab'
      yambo = len_trim(yambo_w_dir) > 0
      if (yambo) call yambo_w_setup(g)
      direct = eh_kernel == 'direct'
      b = 2.0_dp*pi*reciprocal_vectors(g)
      call block_range(nk, rank, j0, j1)
      allocate(wq(j0:j1), kq(nk))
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
         allocate(rc(nw, n_cond**2*nk), rv(nw, n_val**2*nk), v(ng), &
                  rx(ng, merge(0, n_val*n_cond*nk, direct)))
         ! k-points without a pair of states in use are left out (kq = 0)
         do k = 1, nk
            kq(k) = merge(kpq(k,j), 0, any(ae(:,k) > 0) .and. any(ae(:,kpq(k,j)) > 0))
         end do
         call pair_ft(g, w, q, kq, milw, n_val, n_cond, n_val, n_cond, own, rc)
         do k = 1, nk
            kq(k) = merge(kpq(k,j), 0, any(ah(:,k) > 0) .and. any(ah(:,kpq(k,j)) > 0))
         end do
         call pair_ft(g, w, q, kq, milw, 0, n_val, 0, n_val, own, rv)
         if (.not. direct) call pair_ft(g, w, q, kpq(:,j), mill, 0, n_val, n_val, n_cond, own, rx)
         if (rank == own) then
            allocate(wq(j)%le(n_cond, n_cond, nk), wq(j)%lh(n_val, n_val, nk))
            call rows(ae, n_cond, wq(j)%le, pe)
            call rows(ah, n_val,  wq(j)%lh, ph)
            rc = rc(:, pe); rv = rv(:, ph)
            if (yambo) then
               wm = wm/(nk*g%volume)
               wq(j)%ee = cmplx(gram_w(rc, wm, rc), kind=sp)
               wq(j)%hh = cmplx(gram_w(rv, wm, rv), kind=sp)
               if (direct) wq(j)%eh = cmplx(-gram_w(rc, wm, rv), kind=sp)
            else
               do ig = 1, ng
                  v(ig) = screened(g, b, q, mill(:,ig), slab)/(nk*g%volume)
               end do
               wq(j)%ee = cmplx(gram(rc, v, rc), kind=sp)
               wq(j)%hh = cmplx(gram(rv, v, rv), kind=sp)
               if (direct) wq(j)%eh = cmplx(-gram(rc, v, rv), kind=sp)
            end if
            if (.not. direct) then
               do ig = 1, ng          ! F = y^H y with the sign put back in exciton_matrices
                  v(ig) = coulomb_g(g, b, mill(:,ig), slab, q)*abs(alpha_lr)/(4.0_dp*pi) &
                          /epsilon*spin/(nk*g%volume)
               end do
               allocate(wq(j)%y(ng, neh(j)))
               do k = 1, nk
                  do n = 1, n_cond
                     do m = 1, n_val
                        if (ah(m,k) == 0 .or. ae(n,kpq(k,j)) == 0) cycle
                        i = m + n_val*(n-1 + n_cond*(k-1))
                        wq(j)%y(:, ieh(ae(n,kpq(k,j)), ah(m,k))) = sqrt(v)*rx(:,i)
                     end do
                  end do
               end do
            end if
         end if
         deallocate(rc, rv, rx, v)
      end do
   contains
      !> l(n,m,k): number of the transition n k -> m k+q; p: its column in rc, rv
      subroutine rows(act, nb, l, p)
         integer,              intent(in)  :: act(:,:), nb
         integer,              intent(out) :: l(:,:,:)
         integer, allocatable, intent(out) :: p(:)
         integer :: k, m, n, np, t(nb*nb*nk)
         np = 0; l = 0
         do k = 1, nk
            do m = 1, nb
               do n = 1, nb
                  if (act(n,k) == 0 .or. act(m,kpq(k,j)) == 0) cycle
                  np = np + 1
                  l(n,m,k) = np; t(np) = n + nb*(m-1 + nb*(k-1))
               end do
            end do
         end do
         p = t(1:np)
      end subroutine rows
   end subroutine interactions

   !> xq(i), the matrix U of the pairs (a,s) of momentum Q = lq(i), and the
   !> lowest exciton energy (Hartree) of every Q.
   subroutine exciton_matrices(ex)
      real(dp), contiguous, intent(out) :: ex(:)
      complex(dp), allocatable :: h(:,:), work(:)
      real(dp),    allocatable :: e(:), rwork(:)
      integer :: jx, i, n, a, s, info
      allocate(xq(size(lq)))
      ex = 0.0_dp
      do jx = 1, nk
         n = neh(jx)
         if (n == 0) cycle
         allocate(h(n, n))
         h = zero
         if (eh_kernel == 'direct') then
            call add_direct(jx, h)
         else if (jx >= j0 .and. jx <= j1) then
            call zgemm('C', 'N', n, n, size(wq(jx)%y,1), cmplx(-sign(1.0_dp, alpha_lr), 0.0_dp, dp), &
                       wq(jx)%y, size(wq(jx)%y,1), wq(jx)%y, size(wq(jx)%y,1), zero, h, n)
         end if
         call para_reduce(h, size(h, kind=i8), own_q(jx))
         i = findloc(lq, jx, dim=1)
         if (i > 0) call move_alloc(h, xq(i)%a)
         if (allocated(h)) deallocate(h)
      end do
      do i = 1, size(lq)
         n = neh(lq(i))
         if (n == 0) cycle
         h = xq(i)%a
         do s = 1, nh
            do a = 1, ne
               if (kmq(ke(a), kv(s)) == lq(i)) &
                  h(ieh(a,s), ieh(a,s)) = h(ieh(a,s), ieh(a,s)) + ene(a) + enh(s)
            end do
         end do
         allocate(e(n), rwork(3*n), work(33*n))
         call zheev('N', 'U', n, h, n, e, work, size(work), rwork, info)
         if (info /= 0) call bee_error('exciton_matrices', 'ZHEEV failed')
         ex(lq(i)) = e(1)
         deallocate(h, e, rwork, work)
      end do
      call para_sum(ex)
      where (neh == 0) ex = 1.0e6_dp           ! no pairs of this momentum
   end subroutine exciton_matrices

   !> The part of U of the momentum transfers of this rank:
   !> (c k+Q, v k) <- (c2 k+Q+q, v2 k+q)
   subroutine add_direct(jx, h)
      integer,     intent(in)    :: jx
      complex(dp), intent(inout) :: h(:,:)
      integer :: j, k, k2, kc, kc2, c, c2, v, v2
      do k = 1, nk
         kc = kpq(k,jx)
         if (all(ah(:,k) == 0) .or. all(ae(:,kc) == 0)) cycle
         do j = j0, j1
            k2 = kpq(k,j); kc2 = kpq(kc,j)
            do v2 = 1, n_val
               do c2 = 1, n_cond
                  if (ah(v2,k2) == 0 .or. ae(c2,kc2) == 0) cycle
                  do v = 1, n_val
                     do c = 1, n_cond
                        if (ah(v,k) == 0 .or. ae(c,kc) == 0) cycle
                        associate (x => h(ieh(ae(c,kc),ah(v,k)), ieh(ae(c2,kc2),ah(v2,k2))))
                           x = x + wq(j)%eh(wq(j)%le(c,c2,kc), wq(j)%lh(v,v2,k))
                        end associate
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine add_direct

   !> we(i), wh(i): the repulsion of the electrons and of the holes between the
   !> (anti)symmetric pair states of the block S = ls(i).
   subroutine repulsion()
      complex(dp), allocatable :: h(:,:)
      integer :: s, i
      if (allocated(we)) deallocate(we, wh)
      allocate(we(size(ls)), wh(size(ls)))
      do s = 1, nk
         i = findloc(ls, s, dim=1)
         allocate(h(nee(s), nee(s)))
         call add_repulsion(s, ae, iee, sye, .true., h)
         call para_reduce(h, size(h, kind=i8), own_s(s))
         if (i > 0) call move_alloc(h, we(i)%a)
         if (allocated(h)) deallocate(h)
         allocate(h(nhh(kmq(s,jp)), nhh(kmq(s,jp))))
         call add_repulsion(kmq(s,jp), ah, ihh, syh, .false., h)
         call para_reduce(h, size(h, kind=i8), own_s(s))
         if (i > 0) call move_alloc(h, wh(i)%a)
         if (allocated(h)) deallocate(h)
      end do
   end subroutine repulsion

   !> Between the states N (|a b> + sy |b a>), a <= b (N = 1/sqrt(2), or 1/2 for
   !> a = b): h = 2 N N' [W(ab;a'b') + sy W(ab;b'a')]. For holes W is the complex
   !> conjugate of the expression for electrons.
   subroutine add_repulsion(s, act, ip, sy, electrons, h)
      integer,     intent(in)  :: s, act(:,:), ip(:,:), sy
      logical,     intent(in)  :: electrons
      complex(dp), intent(out) :: h(:,:)
      integer  :: j, k1, k2, k1p, k2p, m1, m2, m1p, m2p, a, b, ap, bp, nb
      real(dp) :: f
      complex(dp) :: x
      h = zero
      nb = size(act, 1)
      do k1 = 1, nk
         k2 = kmq(s, k1)
         if (k1 > k2 .or. all(act(:,k1) == 0) .or. all(act(:,k2) == 0)) cycle
         do j = j0, j1
            k1p = kpq(k1, j); k2p = kmq(k2, j)
            do m2p = 1, nb
               bp = act(m2p, k2p)
               if (bp == 0) cycle
               do m1p = 1, nb
                  ap = act(m1p, k1p)
                  if (ap == 0) cycle
                  if (ip(ap,bp) == 0) cycle
                  do m2 = 1, nb
                     b = act(m2, k2)
                     if (b == 0) cycle
                     do m1 = 1, nb
                        a = act(m1, k1)
                        if (a == 0 .or. a > b) cycle
                        if (ip(a,b) == 0) cycle
                        if (electrons) then
                           x = wq(j)%ee(wq(j)%le(m1,m1p,k1), wq(j)%le(m2p,m2,k2p))
                        else
                           x = conjg(wq(j)%hh(wq(j)%lh(m1,m1p,k1), wq(j)%lh(m2p,m2,k2p)))
                        end if
                        f = 1.0_dp
                        if (a == b) f = sqrt(0.5_dp)
                        if (ap == bp) f = f*sqrt(2.0_dp)
                        if (ap > bp)  f = f*sy
                        h(ip(a,b), ip(ap,bp)) = h(ip(a,b), ip(ap,bp)) + f*x
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine add_repulsion

   ! ----------------------------------------------------------- biexcitons
   !> Lowest n_states biexcitons of the spins sye, syh (energies in Hartree) and
   !> the largest component of each: k and band of the file of the four particles.
   subroutine solve(en, comp, wmax)
      real(dp), allocatable, intent(out) :: en(:), wmax(:)
      integer,  allocatable, intent(out) :: comp(:,:)
      type(two_particle_h) :: h
      complex(dp), allocatable :: x(:,:)
      integer,     allocatable :: pe(:,:), ph(:,:)
      real(dp) :: w(nproc), z(8), n8, gb
      integer  :: i, j, s, a, b, m, n, nloc(0:nproc-1), p
      call pairs_ee_hh()
      nloc = 0
      do s = 1, nk
         nloc(own_s(s)) = nloc(own_s(s)) + nee(s)*nhh(kmq(s,jp))
      end do
      n8 = sum(real(nee, dp)*nhh(kmq(:,jp)))
      gb = 16.0e-9_dp*(n8*(9.0_dp*(n_states + max(4, n_states/4))*2.0_dp + 12.0_dp) &
           + sum(real(neh, dp)**2) + sum(real(nee, dp)**2) + sum(real(nhh, dp)**2))
      if (ionode) write(stdout,'(a,es10.3,a,f10.3,a)') ' matrix of order ', n8, &
         ', memory of all ranks up to ', gb, ' GB'
      if (n8 > 2.0e9_dp) call bee_error('solve', 'more than 2e9 amplitudes: use'// &
         ' e_window, fewer bands or a smaller k mesh')
      call repulsion()
      call routes()
      call lap_time('repulsion, '//spin_name(sye)//', '//spin_name(syh))
      h%np = sum(nloc); h%nt = h%np
      h%c0 = sum(nloc(0:rank-1)) + 1
      h%nloc = nloc(rank)
      h%c1 = h%c0 + h%nloc - 1
      h%nl = h%nloc
      allocate(h%d(h%nloc))
      do i = 1, size(ls)
         call block_pairs(i, pe, ph)
         p = os(i)
         do n = 1, size(ph, 2)
            do m = 1, size(pe, 2)
               p = p + 1
               h%d(p) = ene(pe(1,m)) + ene(pe(2,m)) + enh(ph(1,n)) + enh(ph(2,n))
            end do
         end do
      end do
      h%add => interaction
      if (h%np == 0) then
         allocate(en(0), wmax(0), comp(8,0))
         return
      end if
      call lowest_states(h, min(n_states, h%np), solver_tol/hartree_ev, max_iter_eig, en, x, &
                         verbosity > 1)
      n = size(en)
      allocate(comp(8, n), wmax(n))
      do j = 1, n
         w = 0.0_dp; z = 0.0_dp; p = 1
         if (h%nloc > 0) then
            p = maxloc(abs(x(1:h%nloc,j)), dim=1)
            w(rank+1) = abs(x(p,j))**2
         end if
         call para_sum(w)
         wmax(j) = maxval(w)
         if (rank + 1 == maxloc(w, dim=1)) then
            do i = size(ls), 1, -1
               if (os(i) < p) exit
            end do
            call block_pairs(i, pe, ph)
            m = mod(p - os(i) - 1, size(pe, 2)) + 1
            s = (p - os(i) - 1)/size(pe, 2) + 1
            do a = 1, 2
               b = pe(a,m)
               z(2*a-1:2*a) = [ke(b), ic + be(b) - 1]
               b = ph(a,s)
               z(2*a+3:2*a+4) = [kv(b), iv - n_val + bv(b)]
            end do
         end if
         call para_sum(z)
         comp(:,j) = nint(z)
      end do
      call lap_time('biexcitons, '//spin_name(sye)//', '//spin_name(syh))
   end subroutine solve

   !> The electron pairs and the hole pairs (a <= b) of the block ls(i).
   subroutine block_pairs(i, pe, ph)
      integer,              intent(in)  :: i
      integer, allocatable, intent(out) :: pe(:,:), ph(:,:)
      integer :: s
      s = ls(i)
      allocate(pe(2, nee(s)), ph(2, nhh(kmq(s,jp))))
      call list(ne, ke, iee, s, pe)
      call list(nh, kv, ihh, kmq(s,jp), ph)
   contains
      subroutine list(n, kn, ip, s, p)
         integer, intent(in)  :: n, kn(:), ip(:,:), s
         integer, intent(out) :: p(:,:)
         integer :: a, b
         do b = 1, n
            do a = 1, b
               if (kpq(kn(a), kn(b)) == s .and. ip(a,b) > 0) p(:, ip(a,b)) = [a, b]
            end do
         end do
      end subroutine list
   end subroutine block_pairs

   !> Which amplitude B(a b, s t) goes where: is, cs on the side of the S blocks,
   !> iq on the side of the Q blocks. Both sides run through Q, S, k3 and the
   !> bands in the same order.
   subroutine routes()
      integer :: i, n, r, pass
      if (allocated(is)) deallocate(is, cs, iq, ns, nr, os, oq)
      allocate(ns(0:nproc-1), nr(0:nproc-1), os(size(ls)+1), oq(size(lq)+1))
      os(1) = 0; oq(1) = 0
      do i = 1, size(ls)
         os(i+1) = os(i) + nee(ls(i))*nhh(kmq(ls(i),jp))
      end do
      do i = 1, size(lq)
         oq(i+1) = oq(i) + neh(lq(i))*neh(kmq(jp,lq(i)))
      end do
      do pass = 1, 2
         n = 0
         do r = 0, nproc - 1
            ns(r) = n
            call run(pack([(i, i = 1, nk)], own_q == r), ls, .true.)
            ns(r) = n - ns(r)
         end do
         if (pass == 1) allocate(is(n), cs(n))
         n = 0
         do r = 0, nproc - 1
            nr(r) = n
            call run(lq, pack([(i, i = 1, nk)], own_s == r), .false.)
            nr(r) = n - nr(r)
         end do
         if (pass == 1) allocate(iq(n))
      end do
   contains
      subroutine run(q, s, s_side)
         integer, intent(in) :: q(:), s(:)
         logical, intent(in) :: s_side
         integer  :: jq, js, k1, k2, k3, k4, c1, c2, v3, v4, e1, e2, h3, h4
         real(dp) :: f
         do jq = 1, size(q)
            do js = 1, size(s)
               do k3 = 1, nk
                  if (all(ah(:,k3) == 0)) cycle
                  k1 = kpq(k3, q(jq)); k2 = kmq(s(js), k1); k4 = kmq(kmq(s(js),jp), k3)
                  do v3 = 1, n_val
                     h3 = ah(v3,k3)
                     if (h3 == 0) cycle
                     do c1 = 1, n_cond
                        e1 = ae(c1,k1)
                        if (e1 == 0) cycle
                        do v4 = 1, n_val
                           h4 = ah(v4,k4)
                           if (h4 == 0) cycle
                           do c2 = 1, n_cond
                              e2 = ae(c2,k2)
                              if (e2 == 0) cycle
                              n = n + 1
                              if (pass == 1) cycle
                              if (s_side) then
                                 is(n) = 1; cs(n) = 0.0_dp        ! no such pair
                                 if (iee(e1,e2) == 0 .or. ihh(h3,h4) == 0) cycle
                                 is(n) = os(js) + iee(e1,e2) + (ihh(h3,h4)-1)*nee(s(js))
                                 f = 1.0_dp
                                 if (e1 /= e2) f = sqrt(0.5_dp)
                                 if (h3 /= h4) f = f*sqrt(0.5_dp)
                                 if (e1 > e2) f = f*sye
                                 if (h3 > h4) f = f*syh
                                 cs(n) = f
                              else
                                 iq(n) = oq(jq) + ieh(e1,h3) + (ieh(e2,h4)-1)*neh(q(jq))
                              end if
                           end do
                        end do
                     end do
                  end do
               end do
            end do
         end do
      end subroutine run
   end subroutine routes

   !> hx <- hx + (W + U) x for m vectors (rows of this rank).
   subroutine interaction(m, x, hx)
      integer,     intent(in)    :: m
      complex(dp), intent(in)    :: x(:,:)
      complex(dp), intent(inout) :: hx(:,:)
      integer :: j
      do j = 1, m
         call add_interaction(x(:,j), hx(:,j))
      end do
   end subroutine interaction

   subroutine add_interaction(x, hx)
      complex(dp), intent(in)    :: x(*)
      complex(dp), intent(inout) :: hx(*)
      complex(dp), allocatable :: s(:), r(:), b(:)
      integer :: i, l, n, k
      allocate(s(max(1,size(is))), r(max(1,size(iq))), b(max(1,size(iq))))
      do i = 1, size(ls)
         n = nee(ls(i)); k = nhh(kmq(ls(i),jp)); l = os(i) + 1
         if (n == 0 .or. k == 0) cycle
         call zgemm('N', 'N', n, k, n, one, we(i)%a, n, x(l), n, one, hx(l), n)
         call zgemm('N', 'T', n, k, k, one, x(l), n, wh(i)%a, k, one, hx(l), n)
      end do
      do i = 1, size(is)
         s(i) = zero
         if (cs(i) /= 0.0_dp) s(i) = cs(i)*x(is(i))
      end do
      call para_alltoallv(s, ns, r, nr)
      do i = 1, size(iq)
         b(iq(i)) = r(i)
      end do
      do i = 1, size(lq)
         n = neh(lq(i)); k = neh(kmq(jp,lq(i))); l = oq(i) + 1
         if (n == 0 .or. k == 0) cycle
         call zgemm('N', 'N', n, k, n, one, xq(i)%a, n, b(l), n, zero, r(l), n)
      end do
      do i = 1, size(iq)
         b(i) = r(iq(i))
      end do
      call para_alltoallv(b, nr, s, ns)
      ! four electron-hole pairs, equal by the symmetry of x
      do i = 1, size(is)
         if (cs(i) /= 0.0_dp) hx(is(i)) = hx(is(i)) + 4.0_dp*cs(i)*s(i)
      end do
   end subroutine add_interaction

end module bee_biexciton
