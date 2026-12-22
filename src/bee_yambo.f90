!> Reader of the databases of a Yambo 5 run (netCDF-4 files, read as HDF5):
!>   SAVE/ns.db1               lattice, symmetries, k-points, G vectors,
!>                             Kohn-Sham energies
!>   SAVE/ns.wf_fragments_*    plane-wave coefficients at the irreducible k
!>   ndb.QP                    GW corrections
!>   ndb.dipoles               i <v|r|c> (with the non-local pseudopotential)
!>   ndb.em1s, ndb.cutoff, ndb.RIM, ndb.RIM_W   static screening
!>
!> Yambo stores k and G by Cartesian component i in units of 2 pi/alat(i).
!> Here they are turned into components along the reciprocal vectors b_1,
!> b_2, b_3 (crystal coordinates), where every symmetry is an integer matrix.
!>
!> The full k (or q) grid and the phases of its states follow Yambo exactly
!> (k_expand.F, WF_symm_kpoint.F): point after point, the symmetries that
!> give a new point, and c_{Sk}(S G) = c_k(G). The second half of the
!> symmetry list of a run with time reversal takes a complex conjugate. BSE
!> matrix elements built from these states carry the phases of Yambo's own.
!>
!> The same steps, in Python and checked against Yambo's BSE matrix:
!> tools/yambo_db.py.
!>
!> Written by Adolfo Partida, with AI assistance (Claude Code).
module bee_yambo
   use bee_kinds
   use bee_parallel, only: bee_error
   use bee_hdf5
   implicit none
   private
   public :: ya_read_db1, ya_read_qp, ya_read_wf, ya_max_miller, &
             ya_dipole_open, ya_dipole, ya_read_w

   !> The points of a full grid, each one S (irreducible point).
   type, public :: ya_grid
      integer :: n = 0
      integer,  allocatable :: ibz(:), sym(:)
      real(dp), allocatable :: x(:,:)     !< crystal coordinates (3,n)
   end type ya_grid

   type, public :: ya_db1
      character(len=256) :: save = ' '
      real(dp) :: alat(3) = 0.0_dp
      real(dp) :: avec(3,3) = 0.0_dp         !< lattice vectors (bohr), columns
      real(dp) :: volume = 0.0_dp
      logical  :: time_rev = .false.
      integer  :: nsym = 0, nk = 0, nb = 0, ng = 0
      real(dp), allocatable :: scart(:,:,:)  !< symmetries, Cartesian
      integer,  allocatable :: s(:,:,:)      !< symmetries, crystal coordinates
      real(dp), allocatable :: k(:,:)        !< irreducible k, crystal (3,nk)
      integer,  allocatable :: g(:,:)        !< G vectors, Miller indices (3,ng)
      real(dp), allocatable :: e(:,:)        !< energies, Hartree (nb,nk)
      type(ya_grid) :: bz                    !< the full k grid
   contains
      procedure :: conj => ya_conj           !< symmetry i goes with a conjugate
   end type ya_db1

   type, public :: ya_dip
      character(len=256) :: dir = ' '
      !> valence bands b0..vmax, conduction bands cmin..cmax
      integer :: b0 = 0, vmax = 0, cmin = 0, cmax = 0
   end type ya_dip

   !> Static screened interaction at the irreducible q
   type, public :: ya_w
      integer :: ng = 0, nq = 0
      logical :: rim_w = .false.
      real(dp),    allocatable :: q(:,:)     !< crystal coordinates (3,nq)
      real(dp),    allocatable :: qpg(:,:)   !< |q+G|, cutoff included (ng,nq)
      complex(dp), allocatable :: w(:,:,:)   !< W(G,G',q), Hartree bohr^3
      type(ya_grid) :: bz                    !< the full q grid
      real(dp),    allocatable :: qpg0(:)    !< |q+G| at the first q, more G vectors
      !> G vectors of the exchange and of W in the BSE run (0 = not known)
      integer :: ng_x = 0, ng_w = 0
   end type ya_w

contains

   !> Lattice, symmetries, k-points, G vectors, Kohn-Sham energies.
   subroutine ya_read_db1(save, d)
      character(len=*), intent(in)  :: save
      type(ya_db1),     intent(out) :: d
      real(dp), allocatable :: x(:)
      integer,  allocatable :: n(:)
      real(dp) :: c(3,3), ci(3,3), r(3,3)
      integer(i8) :: f
      integer :: i, j
      d%save = save
      f = h5_open(trim(save)//'/ns.db1')
      call h5_read_real(f, 'DIMENSIONS', x, n)
      if (nint(x(12)) /= 1 .or. nint(x(13)) /= 1) call bee_error('ya_read_db1', &
         'spinors or spin polarisation in '//trim(save)//': not supported yet')
      d%time_rev = nint(x(10)) == 1
      call h5_read_real(f, 'LATTICE_PARAMETER', x, n)
      d%alat = x(1:3)
      call h5_read_real(f, 'LATTICE_VECTORS', x, n)     ! a(vector, component)
      d%avec = transpose(reshape(x, [3,3]))
      d%volume = det3(d%avec)
      if (d%volume <= 0.0_dp) call bee_error('ya_read_db1', &
         'the lattice vectors of the Yambo run are left-handed: not supported')

      call h5_read_real(f, 'SYMMETRY', x, n)
      d%nsym = n(3)
      allocate(d%scart(3,3,d%nsym), d%s(3,3,d%nsym))
      d%scart = reshape(x, [3,3,d%nsym])
      ! crystal coordinates: x_i = a_i . k / 2 pi, k Cartesian
      c = transpose(d%avec)
      ci = inv3(c)
      do i = 1, d%nsym
         r = matmul(c, matmul(d%scart(:,:,i), ci))
         d%s(:,:,i) = nint(r)
         if (maxval(abs(r - d%s(:,:,i))) > 1.0e-3_dp) call bee_error('ya_read_db1', &
            'a symmetry does not map the reciprocal lattice onto itself')
      end do

      call h5_read_real(f, 'K-POINTS', x, n)
      d%nk = n(1)
      allocate(d%k(3,d%nk))
      call to_crystal(d, x, d%nk, d%k)
      call ya_expand(d, d%k, d%bz)
      call h5_read_real(f, 'G-VECTORS', x, n)
      d%ng = n(1)
      call miller(d, x, d%ng, d%g)
      call h5_read_real(f, 'EIGENVALUES', x, n)
      d%nb = n(1)
      allocate(d%e(d%nb,d%nk))
      do j = 1, d%nk
         d%e(:,j) = x((j-1)*d%nb+1 : j*d%nb)
      end do
      call h5_close(f)
   end subroutine ya_read_db1

   !> Add E_QP - E_KS of ndb.QP to the energies. has(band, k) tells which
   !> ones have a correction.
   subroutine ya_read_qp(fname, d, has)
      character(len=*),     intent(in)    :: fname
      type(ya_db1),         intent(inout) :: d
      logical, allocatable, intent(out)   :: has(:,:)
      real(dp), allocatable :: t(:), e(:), eo(:)
      integer,  allocatable :: n(:)
      integer(i8) :: f
      real(dp) :: shift
      integer :: i, m, b, b2, k
      f = h5_open(fname)
      call h5_read_real(f, 'QP_E', e, n)                ! (re im, state)
      call h5_read_real(f, 'QP_Eo', eo, n)
      call h5_read_real(f, 'QP_table', t, n)            ! (state, band band k)
      call h5_close(f)
      m = n(1)
      if (n(2) /= 3) call bee_error('ya_read_qp', trim(fname)//' is spin polarised'// &
         ' or has another layout: not supported')
      allocate(has(d%nb,d%nk))
      has = .false.
      do i = 1, m
         b = nint(t(i)); b2 = nint(t(m+i)); k = nint(t(2*m+i))
         if (b /= b2 .or. b < 1 .or. b > d%nb .or. k < 1 .or. k > d%nk) &
            call bee_error('ya_read_qp', trim(fname)//' does not belong to this SAVE')
         ! ndb.QP counts energies from the top of the valence band: the two sets
         ! of Kohn-Sham energies must differ by one constant
         if (i == 1) shift = eo(i) - d%e(b,k)
         if (abs(eo(i) - d%e(b,k) - shift) > 1.0e-4_dp) call bee_error('ya_read_qp', &
            trim(fname)//': its Kohn-Sham energies are not those of this SAVE')
         if (has(b,k)) call bee_error('ya_read_qp', trim(fname)//' lists a state twice')
         d%e(b,k) = d%e(b,k) + e(2*i-1) - eo(i)
         has(b,k) = .true.
      end do
   end subroutine ya_read_qp

   !> Coefficients c(G, band) of bands 1..nbw at irreducible k-point ik, with
   !> the Miller indices of their G vectors.
   subroutine ya_read_wf(d, ik, nbw, mill, c)
      type(ya_db1),             intent(in)  :: d
      integer,                  intent(in)  :: ik, nbw
      integer,     allocatable, intent(out) :: mill(:,:)
      complex(dp), allocatable, intent(out) :: c(:,:)
      real(dp), allocatable :: x(:)
      integer,  allocatable :: n(:)
      character(len=16) :: ck, cg
      integer(i8) :: f
      integer :: npw, nper, grp, b, ig, j, m
      f = h5_open(trim(d%save)//'/ns.db1')
      call h5_read_real(f, 'WFC_NG', x, n)
      npw = nint(x(ik))
      call h5_read_real(f, 'WFC_GRID', x, n)            ! (G, k): place in the G list
      call h5_close(f)
      allocate(mill(3,npw), c(npw,nbw))
      do ig = 1, npw
         mill(:,ig) = d%g(:, nint(x((ik-1)*n(1) + ig)))
      end do
      f = h5_open(trim(d%save)//'/ns.wf')
      call h5_read_real(f, 'BAND_GROUPS', x, n)
      call h5_close(f)
      nper = nint(x(1))
      write(ck,'(i0)') ik
      do grp = 1, (nbw - 1)/nper + 1
         write(cg,'(i0)') grp
         f = h5_open(trim(d%save)//'/ns.wf_fragments_'//trim(ck)//'_'//trim(cg))
         call h5_read_real(f, 'WF_COMPONENTS_@_SP_POL1_K'//trim(ck)//'_BAND_GRP_'// &
                           trim(cg), x, n)              ! (re im, G, spinor, band)
         call h5_close(f)
         m = n(1)*n(2)*n(3)
         do b = (grp-1)*nper + 1, min(grp*nper, nbw)
            j = (b - (grp-1)*nper - 1)*m
            do ig = 1, npw
               c(ig,b) = cmplx(x(j+2*ig-1), x(j+2*ig), dp)
            end do
         end do
      end do
   end subroutine ya_read_wf

   !> Largest |Miller index| of the states along b_1, b_2, b_3, full grid.
   subroutine ya_max_miller(d, m)
      type(ya_db1), intent(in)  :: d
      integer,      intent(out) :: m(3)
      real(dp), allocatable :: npw(:), x(:)
      integer,  allocatable :: n(:)
      integer(i8) :: f
      integer :: ik, ig, i
      f = h5_open(trim(d%save)//'/ns.db1')
      call h5_read_real(f, 'WFC_NG', npw, n)
      call h5_read_real(f, 'WFC_GRID', x, n)
      call h5_close(f)
      m = 0
      do i = 1, d%nsym
         do ik = 1, d%nk
            do ig = 1, nint(npw(ik))
               m = max(m, abs(matmul(d%s(:,:,i), d%g(:, nint(x((ik-1)*n(1) + ig))))))
            end do
         end do
      end do
   end subroutine ya_max_miller

   !> Find ndb.dipoles in the first of dirs that has it and read its bands.
   subroutine ya_dipole_open(dirs, p)
      character(len=*), intent(in)  :: dirs(:)
      type(ya_dip),     intent(out) :: p
      real(dp), allocatable :: x(:)
      integer,  allocatable :: n(:)
      integer(i8) :: f
      p%dir = find(dirs, 'ndb.dipoles')
      f = h5_open(trim(p%dir)//'/ndb.dipoles')
      call h5_read_real(f, 'PARS', x, n)
      call h5_close(f)
      p%b0 = nint(x(1)); p%cmax = nint(x(2)); p%vmax = nint(x(3)); p%cmin = nint(x(4))
   end subroutine ya_dipole_open

   !> Position dipoles r(:,n,m) = <n|r|m> (bohr, Cartesian) of bands 1..nbw at
   !> the irreducible k-point ik, between valence and conduction bands (the only
   !> ones Yambo stores, for the bands of p); the others are 0.
   subroutine ya_dipole(p, ik, nbw, r)
      type(ya_dip), intent(in)  :: p
      integer,      intent(in)  :: ik, nbw
      complex(dp),  intent(out) :: r(3,nbw,nbw)
      real(dp), allocatable :: x(:)
      integer,  allocatable :: n(:)
      character(len=16) :: ck
      character(len=4)  :: c4
      integer(i8) :: f
      integer :: v, c, j, l
      write(ck,'(i0)') ik
      write(c4,'(i4.4)') ik
      f = h5_open(trim(p%dir)//'/ndb.dipoles_fragment_'//trim(ck))
      call h5_read_real(f, 'DIP_iR_k_'//c4//'_spin_0001', x, n)   ! (re im, xyz, c, v)
      call h5_close(f)
      if (n(3) /= p%cmax - p%cmin + 1 .or. n(4) /= p%vmax - p%b0 + 1) call bee_error( &
         'ya_dipole', 'ndb.dipoles_fragment_'//trim(ck)//': unknown layout')
      r = zero
      do v = p%b0, min(p%vmax, nbw)
         do c = max(p%cmin, v + 1), min(p%cmax, nbw)
            do j = 1, 3
               l = 2*(j-1 + 3*(c - p%cmin + n(3)*(v - p%b0))) + 1
               r(j,v,c) = -zi*cmplx(x(l), x(l+1), dp)             ! from i <v|r|c>
               r(j,c,v) = conjg(r(j,v,c))
            end do
         end do
      end do
   end subroutine ya_dipole

   !> W(q,G,G') = eps^-1(q,G,G') 4 pi/(|q+G| |q+G'|), static, as Yambo's BSE uses
   !> it: Coulomb cutoff, average over the small cell around q for the first G
   !> (RIM, of v; RIM-W, of W; K_screened_interaction.F, scatter_Gamp.F).
   !> bse_dir blank: without the RIM-W average.
   subroutine ya_read_w(d, w_dir, bse_dir, w)
      type(ya_db1),     intent(in)  :: d
      character(len=*), intent(in)  :: w_dir, bse_dir
      type(ya_w),       intent(out) :: w
      real(dp), allocatable :: x(:), rim(:), rimw(:), v(:,:)
      integer,  allocatable :: n(:), nr(:), nw(:), g(:,:)
      character(len=16) :: cq
      character(len=512) :: frag
      real(dp) :: to_ha, b(3,3)
      complex(dp) :: e
      integer(i8) :: f
      integer :: iq, i, j, l
      logical :: there, diag_rim, diag_rimw

      f = h5_open(trim(w_dir)//'/ndb.em1s')
      call h5_read_real(f, 'HEAD_QPT', x, n)
      w%nq = n(1)
      allocate(w%q(3,w%nq))
      call to_crystal(d, x, w%nq, w%q)
      call h5_read_real(f, 'X_RL_vecs', x, n)
      w%ng = n(1)
      call miller(d, x, w%ng, g)
      call h5_close(f)
      if (w%ng > d%ng) call bee_error('ya_read_w', 'ndb.em1s has more G vectors than ns.db1')
      if (any(g /= d%g(:,1:w%ng))) call bee_error('ya_read_w', &
         'ndb.em1s and ns.db1 have different G vectors')
      call ya_expand(d, w%q, w%bz)

      allocate(w%qpg(w%ng,w%nq))
      inquire(file=trim(w_dir)//'/ndb.cutoff', exist=there)
      if (there) then
         f = h5_open(trim(w_dir)//'/ndb.cutoff')
         call h5_read_real(f, 'CUT_BARE_QPG', x, n)     ! (re im, q, G)
         call h5_close(f)
         if (n(2) /= w%nq .or. n(3) < w%ng) call bee_error('ya_read_w', &
            'ndb.cutoff does not match ndb.em1s')
         w%qpg0 = [(x(2*w%nq*(i-1) + 1), i = 1, min(n(3), d%ng))]
         do iq = 1, w%nq
            do i = 1, w%ng
               l = 2*(iq-1 + w%nq*(i-1)) + 1
               w%qpg(i,iq) = x(l)
               if (abs(x(l+1)) > 1.0e-6_dp) call bee_error('ya_read_w', &
                  'complex |q+G| (box cutoff): not supported')
            end do
         end do
      else
         ! no Coulomb cutoff (bulk): |q+G|, 1e-5 at q = G = 0 as in Yambo
         b = 2.0_dp*pi*transpose(inv3(d%avec))
         do iq = 1, w%nq
            do i = 1, w%ng
               w%qpg(i,iq) = max(norm2(matmul(b, w%q(:,iq) + d%g(:,i))), 1.0e-5_dp)
            end do
         end do
         w%qpg0 = [(max(norm2(matmul(b, w%q(:,1) + d%g(:,i))), 1.0e-5_dp), i = 1, d%ng)]
      end if

      f = h5_open(trim(w_dir)//'/ndb.RIM')
      call h5_read_real(f, 'PARS', x, n)
      if (abs(x(10)) > 1.0e-9_dp) call bee_error('ya_read_w', &
         'RIM anisotropy correction: not supported')
      diag_rim = x(2) > 0.5_dp
      call h5_read_real(f, 'RIM_qpg', rim, nr)          ! (q, G, G')
      call h5_close(f)
      w%rim_w = len_trim(bse_dir) > 0
      diag_rimw = .false.
      if (w%rim_w) then
         f = h5_open(trim(bse_dir)//'/ndb.RIM_W')
         call h5_read_real(f, 'PARS', x, n)
         diag_rimw = x(2) > 0.5_dp
         call h5_read_real(f, 'RIM_W', rimw, nw)        ! (re im, 1, q, G, G')
         call h5_close(f)
         if (size(nw) /= 5) call bee_error('ya_read_w', 'ndb.RIM_W: unknown layout')
         if (nw(2) /= 1 .or. nw(3) /= w%nq) call bee_error('ya_read_w', &
            'ndb.RIM_W does not match ndb.em1s (static W expected)')
      end if
      ! number of G vectors in the BSE matrix (variables_BS.F), serial layout
      inquire(file=trim(bse_dir)//'/ndb.BS_Q1_CPU_0', exist=there)
      if (len_trim(bse_dir) > 0 .and. there) then
         f = h5_open(trim(bse_dir)//'/ndb.BS_Q1_CPU_0')
         call h5_read_real(f, 'PARS1', x, n)
         call h5_close(f)
         w%ng_x = nint(x(12)); w%ng_w = nint(x(13))
      end if
      if (nr(1) /= w%nq) call bee_error('ya_read_w', 'ndb.RIM does not match ndb.em1s')

      ! one q has the weight 1/(volume N_q); the stored averages are twice
      ! (average x weight)/(4 pi)
      to_ha = 2.0_dp*pi*d%volume*w%bz%n
      allocate(w%w(w%ng,w%ng,w%nq), v(w%ng,w%ng))
      do iq = 1, w%nq
         do j = 1, w%ng
            v(:,j) = 4.0_dp*pi/(w%qpg(:,iq)*w%qpg(j,iq))
         end do
         do j = 1, min(nr(2), w%ng)
            do i = 1, min(nr(2), w%ng)
               if (diag_rim .and. i /= j) cycle
               v(i,j) = to_ha*rim(iq + nr(1)*(j-1 + nr(2)*(i-1)))
            end do
         end do
         write(cq,'(i0)') iq
         frag = trim(w_dir)//'/ndb.em1s_fragment_'//trim(cq)
         inquire(file=trim(frag), exist=there)
         if (.not. there) frag = trim(w_dir)//'/ndb.em1s'
         f = h5_open(frag)
         call h5_read_real(f, 'X_Q_'//trim(cq), x, n)   ! (re im, G, G', frequency)
         call h5_close(f)
         do j = 1, w%ng
            do i = 1, w%ng
               l = 2*(i-1 + n(2)*(j-1)) + 1
               e = cmplx(x(l), x(l+1), dp)              ! eps^-1 - 1
               if (i == j) e = e + 1.0_dp
               w%w(i,j,iq) = e*v(i,j)
               if (.not. w%rim_w) cycle
               if (max(i,j) > nw(4) .or. (diag_rimw .and. i /= j)) cycle
               l = 2*(iq-1 + nw(3)*(i-1 + nw(4)*(j-1))) + 1
               w%w(i,j,iq) = cmplx(to_ha*rimw(l), aimag(e)*v(i,j), dp)
               if (i == j) w%w(i,j,iq) = w%w(i,j,iq) + v(i,j)
            end do
         end do
      end do
   end subroutine ya_read_w

   !> The full grid of the points p (crystal), in the order of k_expand.F.
   subroutine ya_expand(d, p, grid)
      type(ya_db1),  intent(in)  :: d
      real(dp),      intent(in)  :: p(:,:)
      type(ya_grid), intent(out) :: grid
      real(dp), allocatable :: x(:,:)
      integer,  allocatable :: ibz(:), sym(:)
      real(dp) :: v(3), dv(3)
      integer  :: i, s, j, n, n0
      logical  :: new
      allocate(x(3,size(p,2)*d%nsym), ibz(size(p,2)*d%nsym), sym(size(p,2)*d%nsym))
      n = 0
      do i = 1, size(p, 2)
         n0 = n
         do s = 1, d%nsym
            v = matmul(real(d%s(:,:,s), dp), p(:,i))
            new = .true.
            do j = n0 + 1, n
               dv = v - x(:,j)
               if (all(abs(dv - anint(dv)) < 1.0e-4_dp)) new = .false.
            end do
            if (.not. new) cycle
            n = n + 1
            x(:,n) = v; ibz(n) = i; sym(n) = s
         end do
      end do
      grid%n = n
      grid%x = x(:,1:n); grid%ibz = ibz(1:n); grid%sym = sym(1:n)
   end subroutine ya_expand

   ! ------------------------------------------------------------ helpers

   pure logical function ya_conj(d, i)
      class(ya_db1), intent(in) :: d
      integer,       intent(in) :: i
      ya_conj = d%time_rev .and. i > d%nsym/2
   end function ya_conj

   !> Yambo's list (point, component) in 2 pi/alat -> crystal coordinates.
   subroutine to_crystal(d, x, n, p)
      type(ya_db1), intent(in)  :: d
      real(dp),     intent(in)  :: x(:)
      integer,      intent(in)  :: n
      real(dp),     intent(out) :: p(3,n)
      integer :: i
      do i = 1, n
         p(:,i) = matmul(transpose(d%avec), [x(i), x(n+i), x(2*n+i)]/d%alat)
      end do
   end subroutine to_crystal

   subroutine miller(d, x, n, g)
      type(ya_db1),         intent(in)  :: d
      real(dp),             intent(in)  :: x(:)
      integer,              intent(in)  :: n
      integer, allocatable, intent(out) :: g(:,:)
      real(dp), allocatable :: p(:,:)
      allocate(p(3,n), g(3,n))
      call to_crystal(d, x, n, p)
      g = nint(p)
      if (maxval(abs(p - g)) > 1.0e-3_dp) call bee_error('bee_yambo', &
         'G vectors that are not reciprocal lattice vectors')
   end subroutine miller

   function find(dirs, name) result(dir)
      character(len=*), intent(in) :: dirs(:), name
      character(len=256) :: dir
      integer :: i
      logical :: there
      do i = 1, size(dirs)
         if (len_trim(dirs(i)) == 0) cycle
         inquire(file=trim(dirs(i))//'/'//name, exist=there)
         dir = dirs(i)
         if (there) return
      end do
      call bee_error('bee_yambo', name//' not found in yambo_w_dir or yambo_bse_dir')
   end function find

   pure real(dp) function det3(a)
      real(dp), intent(in) :: a(3,3)
      det3 = a(1,1)*(a(2,2)*a(3,3) - a(3,2)*a(2,3)) &
           - a(2,1)*(a(1,2)*a(3,3) - a(3,2)*a(1,3)) &
           + a(3,1)*(a(1,2)*a(2,3) - a(2,2)*a(1,3))
   end function det3

   pure function inv3(a) result(b)
      real(dp), intent(in) :: a(3,3)
      real(dp) :: b(3,3)
      integer :: i, j, i1, i2, j1, j2
      do j = 1, 3
         do i = 1, 3
            i1 = mod(i,3) + 1; i2 = mod(i+1,3) + 1
            j1 = mod(j,3) + 1; j2 = mod(j+1,3) + 1
            b(j,i) = (a(i1,j1)*a(i2,j2) - a(i1,j2)*a(i2,j1))
         end do
      end do
      b = b/det3(a)
   end function inv3

end module bee_yambo
