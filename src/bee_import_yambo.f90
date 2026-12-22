!> calculation = 'import_yambo': the files of the later BEE steps from a
!> Yambo run, as calculation = 'import' writes them from a QE run.
!>
!> Reads (module bee_yambo)
!>   yambo_save      SAVE folder: lattice, k-points, states, Kohn-Sham energies
!>   yambo_qp_file   ndb.QP: GW corrections (blank: Kohn-Sham energies)
!>   yambo_w_dir     ndb.em1s, ndb.cutoff, ndb.RIM: W; ndb.dipoles
!>   yambo_bse_dir   ndb.RIM_W (and ndb.dipoles if yambo_w_dir has none)
!> Writes
!>   weight_file, kpoints_file, band_energies.dat, energy_file (ic),
!>   energy_v_file (iv), psi_file, dipole_file, density_file   as 'import'
!>   w_screened_file   W(q,G,G') (see write_w), if yambo_w_dir is set
!>
!> The k-points are Yambo's full grid in Yambo's order, and the states carry
!> Yambo's phases, so the pairs (k, v, c) of BEE are the rows of the BSE matrix
!> of the same bands. The dipoles are Yambo's <v|r|c>, which include the
!> non-local part of the pseudopotential ('import' neglects it).
!>
!> Written by Adolfo Partida, with AI assistance (Claude Code).
module bee_import_yambo
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io,      only: open_new
   use bee_qe,      only: qe_grid, grid_dft, grid_setup, grid_dft_setup, &
                          write_states, report_norms, psi_open, &
                          reciprocal_vectors
   use bee_density, only: run_density
   use bee_yambo
   implicit none
   private
   public :: run_import_yambo

contains

   subroutine run_import_yambo()
      type(ya_db1) :: d
      type(ya_w)   :: w
      logical, allocatable :: has(:,:)
      real(dp) :: sync

      ! every rank reads the small header files; rank 0 does the rest
      call ya_read_db1(yambo_save, d)
      allocate(has(d%nb,d%nk))
      has = .true.
      if (len_trim(yambo_qp_file) > 0) call ya_read_qp(yambo_qp_file, d, has)
      nk = d%bz%n
      a1 = d%avec(:,1); a2 = d%avec(:,2); a3 = d%avec(:,3)
      if (nbnd_file == 0) nbnd_file = d%nb
      call require(nbnd_file <= d%nb, 'nbnd_file is larger than the number of'// &
                   ' bands of the Yambo run')
      call require(ic <= d%nb .and. iv <= d%nb, 'iv or ic larger than the'// &
                   ' number of bands of the Yambo run')
      if (ic > 0) call require(all(has(ic,:)), 'band ic has no GW energy in yambo_qp_file')
      if (iv > 0) call require(all(has(iv,:)), 'band iv has no GW energy in yambo_qp_file')
      call grid_size(d)
      if (write_density) call require(n_occ <= nbnd_file, 'n_occ > nbnd_file')

      if (ionode) then
         write(stdout,'(a)') ' Yambo SAVE folder: '//trim(yambo_save)
         write(stdout,'(a,i0,a,i0,a,i0,a,i0)') ' k-points: ', d%nk, ' irreducible, ', nk, &
            ' in the full grid; bands: ', d%nb, ', symmetries: ', d%nsym
         call write_kpoints(d, has)
         call write_wavefunctions(d)
         if (len_trim(yambo_w_dir) > 0) then
            call ya_read_w(d, yambo_w_dir, yambo_bse_dir, w)
            call write_w(d, w)
         end if
      end if

      ! wait until rank 0 has written the files (an all-reduce is a barrier)
      sync = 0.0_dp
      call para_sum(sync)
      if (write_density) call run_density()

      if (ionode) then
         write(stdout,'(a)') ' ---- values for the inputs of the next steps ----'
         write(stdout,'(a,i0)')  '   nk = ', nk
         write(stdout,'(a,i0,a,i0,a,i0,a,i0)') '   n1 = ', n1, ', n2 = ', n2, &
            ', n3 = ', n3, ', nbnd_file = ', nbnd_file
         write(stdout,'(a,3(f20.12,","))') '   a1 = ', a1
         write(stdout,'(a,3(f20.12,","))') '   a2 = ', a2
         write(stdout,'(a,3(f20.12,","))') '   a3 = ', a3
      end if
   end subroutine run_import_yambo

   !> Default real-space grid: products of two states reach twice their
   !> largest Miller index m; their Fourier components up to index p are exact
   !> if n > 2 m + p.
   subroutine grid_size(d)
      type(ya_db1), intent(in) :: d
      integer :: m(3), p(3)
      if (n1 > 0) return
      call ya_max_miller(d, m)
      p = m
      if (yambo_ng_pair > 0) then
         call require(yambo_ng_pair <= d%ng, 'yambo_ng_pair is larger than the G list of ns.db1')
         p = maxval(abs(d%g(:,1:yambo_ng_pair)), dim=2)
      end if
      n1 = 2*m(1) + p(1) + 1; n2 = 2*m(2) + p(2) + 1; n3 = 2*m(3) + p(3) + 1
   end subroutine grid_size

   !> weight_file, kpoints_file and the energies.
   subroutine write_kpoints(d, has)
      type(ya_db1), intent(in) :: d
      logical,      intent(in) :: has(:,:)
      real(dp) :: xk(3)
      integer  :: u, uk, ub, ue, uv, im, ik, b0, b1
      u = open_new(weight_file)
      uk = open_new(kpoints_file)
      ub = open_new('band_energies.dat')
      write(uk,'(a)') '#  ik   k (1/bohr, Cartesian)                 '// &
         '        k (crystal)                  Yambo k-point  symmetry  time rev.'
      do im = 1, nk
         ik = d%bz%ibz(im)
         xk = k_cart(d, im)
         write(u,'(3f18.10,f20.12)') xk*d%alat(1)/(2.0_dp*pi), 2.0_dp/nk
         write(uk,'(i6,3f14.8,3x,3f12.8,i10,i8,l8)') im, xk, d%bz%x(:,im), ik, &
            d%bz%sym(im), d%conj(d%bz%sym(im))
         write(ub,'(10000f16.8)') hartree_ev*d%e(:,ik)
      end do
      close(u); close(uk); close(ub)
      if (ic > 0) then
         ue = open_new(energy_file)
         write(ue,'(es24.15)') (d%e(ic,d%bz%ibz(im)), im = 1, nk)
         close(ue)
      end if
      if (iv > 0 .and. len_trim(energy_v_file) > 0) then
         uv = open_new(energy_v_file)
         write(uv,'(es24.15)') (d%e(iv,d%bz%ibz(im)), im = 1, nk)
         close(uv)
      end if
      write(stdout,'(a)') ' written '//trim(weight_file)//', '//trim(kpoints_file)// &
         ', band_energies.dat'
      if (len_trim(yambo_qp_file) == 0) then
         write(stdout,'(a)') ' energies: Kohn-Sham (yambo_qp_file is not set)'
      else if (all(has)) then
         write(stdout,'(a)') ' energies: GW, from '//trim(yambo_qp_file)
      else
         b0 = findloc(all(has, dim=2), .true., dim=1)
         b1 = findloc(all(has, dim=2), .true., dim=1, back=.true.)
         write(stdout,'(a,i0,a,i0,a)') ' energies: GW for bands ', b0, ' to ', b1, &
            ', from '//trim(yambo_qp_file)
         write(stdout,'(a)') ' WARNING: band_energies.dat holds Kohn-Sham energies'// &
            ' for the other bands: do not use them in pairs'
      end if
      if (iv > 0 .and. ic > 0) write(stdout,'(a,i0,a,i0,a,f10.4,a)') ' lowest transition ', &
         iv, ' -> ', ic, ' at the same k: ', minval(d%e(ic,:) - d%e(iv,:))*hartree_ev, ' eV'
   end subroutine write_kpoints

   !> psi_file and dipole_file, one k-point at a time.
   subroutine write_wavefunctions(d)
      type(ya_db1), intent(in) :: d
      type(qe_grid)  :: g
      type(grid_dft) :: t
      type(ya_dip)   :: p
      integer,     allocatable :: mill0(:,:), mill(:,:)
      complex(dp), allocatable :: c0(:,:), c(:,:), r0(:,:,:), r(:,:,:)
      real(dp) :: nmin, nmax, pmax, s(3,3)
      integer  :: up, ud, im, ik, is, last, n, m, j
      character(len=64) :: c1
      if (.not. (write_psi .or. write_dipole)) return
      if (write_psi) then
         call grid_setup(n1, n2, n3, a1, a2, a3, g)
         call grid_dft_setup(g, psi_phase, t)
         up = psi_open(psi_file, psi_format, nk, nbnd_file, g)
      end if
      if (write_dipole) then
         call ya_dipole_open([yambo_w_dir, yambo_bse_dir], p)
         ! the bands the exciton steps need
         call require(iv <= 0 .or. (iv >= p%b0 .and. iv <= p%vmax), 'no dipoles of'// &
                      ' valence band iv in '//trim(p%dir)//'/ndb.dipoles')
         call require(ic <= 0 .or. (ic >= p%cmin .and. ic <= p%cmax), 'no dipoles of'// &
                      ' conduction band ic in '//trim(p%dir)//'/ndb.dipoles')
         ud = open_new(dipole_file)
         allocate(r0(3,nbnd_file,nbnd_file), r(3,nbnd_file,nbnd_file))
      end if
      nmin = huge(1.0_dp); nmax = 0.0_dp; pmax = 0.0_dp
      last = 0
      do im = 1, nk                         ! the points of a star are consecutive
         ik = d%bz%ibz(im); is = d%bz%sym(im)
         if (ik /= last) then
            if (write_psi) call ya_read_wf(d, ik, nbnd_file, mill0, c0)
            if (write_dipole) call ya_dipole(p, ik, nbnd_file, r0)
            last = ik
         end if
         if (write_psi) then
            mill = matmul(d%s(:,:,is), mill0)
            c = c0
            if (d%conj(is)) c = conjg(c)
            call write_states(up, psi_format, g, t, k_cart(d, im), mill, c, &
                              psi_normalize, nmin, nmax)
         end if
         if (write_dipole) then
            ! k = S k0 with S = -R for time reversal: <n|r|m> = R <n|r|m>_0^*
            s = d%scart(:,:,is)
            r = r0
            if (d%conj(is)) then
               s = -s
               r = conjg(r)
            end if
            do n = 1, nbnd_file
               do m = 1, nbnd_file
                  r(:,n,m) = matmul(s, r(:,n,m))
                  do j = 1, 3
                     write(ud,'("(",es24.15e3,",",es24.15e3,")")') real(r(j,n,m)), aimag(r(j,n,m))
                  end do
               end do
            end do
            pmax = max(pmax, maxval(abs(r)))
         end if
      end do
      write(c1,'(i0," k-points x ",i0," bands")') nk, nbnd_file
      if (write_psi) then
         close(up)
         write(stdout,'(a)') ' written '//trim(psi_file)//' ('//trim(c1)//', '// &
            trim(psi_format)//')'
         call report_norms(nmin, nmax, psi_normalize)
      end if
      if (write_dipole) then
         close(ud)
         write(stdout,'(a,es12.4)') ' written '//trim(dipole_file)//' (position, from '// &
            trim(p%dir)//'/ndb.dipoles), largest |D| =', pmax
         write(stdout,'(4(a,i0),a)') ' dipoles of valence bands ', p%b0, '..', p%vmax, &
            ' with conduction bands ', p%cmin, '..', min(p%cmax, nbnd_file), &
            '; all others are 0'
      end if
   end subroutine write_wavefunctions

   !> w_screened_file, a stream file (little endian on the usual machines):
   !>   'BEEW0001', int32 ng, nq, nqbz, int32 mill(3,ng),
   !>   real64 q(3,nq) (crystal coordinates), real64 qpg(ng,nq) (|q+G|, bohr^-1,
   !>   Coulomb cutoff included: v = 4 pi/qpg^2),
   !>   int32 star(11,nqbz): for each q of the full grid its irreducible q, 1 if
   !>   it is reached through time reversal (else 0), and the symmetry S on
   !>   crystal coordinates (3x3, first index fastest),
   !>   complex128 W(ng,ng,nq): W(G,G',q), Hartree bohr^3,
   !>   and for calculation = 'fxc_static': 'PAIRDATA', int32 nk, ng0, ng_x, ng_w,
   !>   real64 k(3,nk) (crystal coordinates, order of psi_file), int32 mill0(3,ng0),
   !>   real64 qpg0(ng0) (|q+G| at the first q); ng_x, ng_w: G vectors in the exchange
   !>   and in W of the BSE run (0 = not known).
   !> The other q follow from W(S G, S G', S q) = W(G, G', q), transposed in
   !> G, G' if S goes with time reversal. With rho_ij(q+G) = <i k|exp(i(q+G)r)|j k-q>
   !>   <c k, v' k-q|W|v k, c' k-q> = 1/(V N_k) sum_GG' rho_cc'(q+G) W(G,G',q) rho_vv'(q+G')^*
   subroutine write_w(d, w)
      type(ya_db1), intent(in) :: d
      type(ya_w),   intent(in) :: w
      integer :: u, i
      open(newunit=u, file=w_screened_file, access='stream', form='unformatted', &
           status='replace', action='write')
      write(u) 'BEEW0001', int([w%ng, w%nq, w%bz%n], i4)
      write(u) int(d%g(:,1:w%ng), i4)
      write(u) w%q, w%qpg
      do i = 1, w%bz%n
         write(u) int(w%bz%ibz(i), i4), merge(1_i4, 0_i4, d%conj(w%bz%sym(i))), &
                  int(d%s(:,:,w%bz%sym(i)), i4)
      end do
      write(u) w%w
      write(u) 'PAIRDATA', int([nk, size(w%qpg0), w%ng_x, w%ng_w], i4)
      write(u) d%bz%x
      write(u) int(d%g(:,1:size(w%qpg0)), i4)
      write(u) w%qpg0
      close(u)
      write(stdout,'(a,i0,a,i0,a,i0,a)') ' written '//trim(w_screened_file)//' (static W: ', &
         w%nq, ' irreducible q, ', w%bz%n, ' in the full grid, ', w%ng, ' G vectors)'
      if (.not. w%rim_w) write(stdout,'(a)') ' W without the RIM-W average (yambo_bse_dir is not set)'
      write(stdout,'(a,f14.4,a)') ' head of W at the first q: ', real(w%w(1,1,1)), ' Hartree bohr^3'
   end subroutine write_w

   !> Point im of the full grid, Cartesian (1/bohr).
   function k_cart(d, im) result(k)
      type(ya_db1), intent(in) :: d
      integer,      intent(in) :: im
      real(dp) :: k(3)
      type(qe_grid) :: g
      call grid_setup(1, 1, 1, a1, a2, a3, g)
      k = 2.0_dp*pi*matmul(reciprocal_vectors(g), d%bz%x(:,im))
   end function k_cart

   subroutine require(ok, msg)
      logical,          intent(in) :: ok
      character(len=*), intent(in) :: msg
      if (.not. ok) call bee_error('import_yambo', msg)
   end subroutine require

end module bee_import_yambo
