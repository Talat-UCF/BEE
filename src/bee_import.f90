!> calculation = 'import' and calculation = 'kmesh'.
!>
!> 'import' reads the Quantum ESPRESSO save directory (qe_save_dir =
!> outdir/prefix.save of the pw.x run) once and writes everything the
!> later BEE steps need, in one run:
!>   weight_file      kx ky kz w(k)  (2 pi/alat, Cartesian; weights as QE)
!>   kpoints_file     k-points: index, Cartesian (1/bohr), crystal, mesh index
!>   band_energies.dat  all band energies (eV), one line per k-point
!>   energy_file      eps_ic(k) (Hartree), if ic > 0
!>   energy_v_file    eps_iv(k) (Hartree), if iv > 0 and the name is set
!>   psi_file         bands 1..nbnd_file on the n1 x n2 x n3 grid (write_psi)
!>   dipole_file      interband dipole matrix (write_dipole)
!>   velocity_output_file  velocity matrix of all bands (write_velocity)
!>   density_file     n, |grad n|, lap n from bands 1..n_occ (write_density)
!> It replaces the separate 'psi', 'dipole' and 'density' runs (which stay
!> available for pw2casino files). The QE run can use symmetry: the
!> irreducible k-points are unfolded to the full uniform mesh with the
!> symmetry operations of the save directory (module bee_symmetry); a run
!> with nosym = .true., noinv = .true. is read as it is. All files list
!> the full mesh in the order of QE's automatic grid (k3 fastest).
!> At the end the values to use in the inputs of the next steps (nk, a1,
!> a2, a3, n1, n2, n3) are printed.
!>
!> 'kmesh' writes kpoints_card.txt: the K_POINTS crystal card of the full
!> k_mesh (with k_shift) for the QE nscf run, weights 1.
module bee_import
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io,       only: open_new
   use bee_qe,       only: qe_grid, grid_dft, grid_setup, grid_dft_setup,   &
                           write_states, report_norms, psi_open, dipole_block
   use bee_qe_save
   use bee_symmetry
   use bee_density,  only: run_density
   use bee_pseudo,   only: pseudo_set, pseudo_setup, pseudo_velocity
   implicit none
   private
   public :: run_import, run_kmesh

   !> States of one saved k-point, kept in memory while the mesh is unfolded
   type :: wfc_store
      integer,     allocatable :: mill(:,:)
      complex(dp), allocatable :: c(:,:)
   end type wfc_store

   !> saved states are kept in memory (each file read once) below this size
   real(dp), parameter :: keep_bytes = 4.0e9_dp

contains

   subroutine run_import()
      type(qe_save)  :: s
      type(qe_grid)  :: g
      type(grid_dft) :: t
      type(pseudo_set) :: ps
      complex(dp), allocatable :: vnl(:,:,:)
      type(sym_op), allocatable :: ops(:)
      type(kmap),   allocatable :: map(:)
      type(wfc_store), allocatable :: store(:)
      integer,     allocatable :: mill(:,:), mill0(:,:)
      complex(dp), allocatable :: c(:,:), c0(:,:)
      real(dp),    allocatable :: kg(:,:), gv(:,:)
      real(dp) :: tpiba, nmin, nmax, pmax, gap, sync
      integer  :: mesh(3), shift(3), ik, im, ig, nb, ngu, npol, u, ub, uk, ue, uv, &
                  up, ud, uvel, nbw, nkf, nunf, last
      real(dp) :: wf
      logical  :: keep
      character(len=64)  :: c1
      character(len=128) :: syminfo

      call require(len_trim(qe_save_dir) > 0, 'qe_save_dir must be set'// &
                   ' (outdir/prefix.save of the QE run)')
      ! every rank reads the (small) XML file; only rank 0 reads wavefunctions
      call qe_save_read(qe_save_dir, s)
      tpiba = 2.0_dp*pi/s%alat
      call require(.not. s%gamma_only, 'the QE run used K_POINTS gamma;'// &
                   ' BEE needs a k-point mesh')
      call require(.not. s%noncolin, 'noncollinear / spin-orbit runs are not'// &
                   ' supported yet (planned)')
      call require(psi_spin <= s%nspin, 'psi_spin = 2 but the QE run is not'// &
                   ' spin polarised')

      mesh = k_mesh
      if (all(mesh == 0)) mesh = s%mp
      call require(all(mesh > 0), 'the QE run has an explicit k-point list:'// &
                   ' give k_mesh (and k_shift) in &kernel')
      shift = k_shift
      if (all(k_mesh == 0)) shift = s%mp_shift
      ! symmetry operations (checked on the atoms) and the source of every
      ! mesh point: a saved k-point, rotated and/or time reversed
      call sym_setup(s, ops, syminfo)
      call kmesh_map(s, ops, mesh, shift, map, nunf)
      nkf = size(map)
      wf = sum(s%wk)/nkf                  ! equal weights, same sum as QE

      ! values for this and the later steps
      nk = nkf
      a1 = s%avec(:,1); a2 = s%avec(:,2); a3 = s%avec(:,3)
      if (n1 == 0 .and. n2 == 0 .and. n3 == 0) then
         n1 = s%nr(1); n2 = s%nr(2); n3 = s%nr(3)
      end if
      call require(n1 > 0 .and. n2 > 0 .and. n3 > 0, 'n1, n2, n3 must be > 0'// &
                   ' (or all 0 for the FFT grid of QE)')
      nb = nbnd_file
      if (nb == 0) nb = s%nbnd
      call require(nb <= s%nbnd, 'nbnd_file is larger than the number of'// &
                   ' bands of the QE run')
      nbnd_file = nb
      if (n_occ == 0 .and. s%nspin == 1) n_occ = nint(s%nelec)/2
      if (write_density) then
         call require(s%nspin == 1, 'write_density needs a spin-unpolarised'// &
                      ' run (set write_density = .false.)')
         call require(n_occ >= 1 .and. n_occ <= nb, 'need 1 <= n_occ <= nbnd_file'// &
                      ' for the density')
      end if
      call require(ic <= s%nbnd .and. iv <= s%nbnd, 'iv or ic larger than the'// &
                   ' number of bands of the QE run')

      if (ionode) then
         write(stdout,'(a)') ' QE save directory: '//trim(qe_save_dir)
         write(stdout,'(a,i0,a,i0,a,f8.3,a,i0)') ' saved k-points: ', s%nks, &
            ', bands: ', s%nbnd, ', electrons: ', s%nelec, ', spin channels: ', s%nspin
         write(c1,'(i0," x ",i0," x ",i0)') mesh
         write(stdout,'(a)') ' symmetry: '//trim(syminfo)
         if (nunf == 0) then
            write(stdout,'(a)') ' full mesh '//trim(c1)//' found (all points,'// &
               ' equal weights)'
         else
            write(stdout,'(a,i0,a,i0,a)') ' full mesh '//trim(c1)//' unfolded: ', &
               nkf - nunf, ' saved k-points used as they are, ', nunf, &
               ' obtained by symmetry'
         end if
         write(stdout,'(a,3i6)') ' FFT grid of QE:', s%nr
         write(stdout,'(a,a)') ' wavefunction files: ', trim(s%wfc_ext)
         if (n_occ > 0 .and. n_occ < s%nbnd .and. s%nspin == 1) then
            gap = minval(s%et(n_occ+1,:,1)) - maxval(s%et(n_occ,:,1))
            write(stdout,'(a,i0,a,f10.4,a)') ' gap above band ', n_occ, ' = ', &
               gap*hartree_ev, ' eV'
            if (gap <= 0.0_dp) write(stdout,'(a)') ' WARNING: no gap above'// &
               ' n_occ; the density assumes fully occupied bands 1..n_occ'
         end if

         ! ---- k-points, weights, energies
         u = open_new(weight_file)
         uk = open_new(kpoints_file)
         ub = open_new('band_energies.dat')
         write(uk,'(a)') '#  ik   k (1/bohr, Cartesian)                 '// &
            '        k (crystal)                     QE k-point  symmetry  time rev.'
         do im = 1, nkf
            ik = map(im)%ik
            write(u,'(3f18.10,f20.12)') map(im)%xk/tpiba, wf
            write(uk,'(i6,3f14.8,3x,3f12.8,i10,i8,l8)') im, map(im)%xk, &
               k_cart_to_crystal(s, map(im)%xk), ik, map(im)%isym, map(im)%tr
            write(ub,'(10000f16.8)') hartree_ev*s%et(:,ik,psi_spin)
         end do
         close(u); close(uk); close(ub)
         if (ic > 0) then
            ue = open_new(energy_file)
            do im = 1, nkf
               write(ue,'(es24.15)') s%et(ic,map(im)%ik,psi_spin)
            end do
            close(ue)
         end if
         if (iv > 0 .and. len_trim(energy_v_file) > 0) then
            uv = open_new(energy_v_file)
            do im = 1, nkf
               write(uv,'(es24.15)') s%et(iv,map(im)%ik,psi_spin)
            end do
            close(uv)
         end if

         ! ---- wavefunctions: grid and dipoles, one k-point at a time
         call grid_setup(n1, n2, n3, a1, a2, a3, g)
         if (write_psi) then
            call grid_dft_setup(g, psi_phase, t)
            up = psi_open(psi_file, psi_format, nkf, nb, g)
         end if
         ud = 0; uvel = 0
         if (write_dipole) ud = open_new(dipole_file)
         if (write_velocity) uvel = open_new(velocity_output_file)
         if ((write_dipole .or. write_velocity) .and. dipole_nonlocal .and. &
             dipole_kind /= 'legacy') call pseudo_setup(s, ps)
         nmin = huge(1.0_dp); nmax = 0.0_dp; pmax = 0.0_dp
         nbw = nb
         if (write_dipole .or. write_velocity .or. write_psi) then
            last = 0
            keep = .false.
            allocate(store(s%nks))
            do im = 1, nkf
               ik = map(im)%ik
               if (ik /= last) then
                  if (allocated(store(ik)%c)) then
                     mill0 = store(ik)%mill
                     c0 = store(ik)%c
                  else
                     call qe_read_wfc(s, ik, psi_spin, nbw, mill0, c0, npol)
                     if (npol /= 1) call bee_error('run_import', 'spinor'// &
                                                   ' wavefunctions are not supported yet')
                     ! keep all saved states in memory if they are small
                     ! (a symmetry run has few k-points); else read again
                     if (last == 0) keep = nunf > 0 .and. &
                        1.2_dp*16.0_dp*size(c0, kind=i8)*s%nks < keep_bytes
                     if (keep) then
                        store(ik)%mill = mill0
                        store(ik)%c = c0
                     end if
                  end if
                  last = ik
               end if
               ngu = size(mill0, 2)
               if (n_g_max > 0) ngu = min(ngu, n_g_max)
               mill = mill0(:,1:ngu)
               c = c0(1:ngu,:)
               call unfold_wfc(s, ops(map(im)%isym), map(im), s%xk(:,ik), mill, c)
               if (write_psi) call write_states(up, psi_format, g, t, map(im)%xk, &
                  mill, c, psi_normalize, nmin, nmax)
               if (write_dipole .or. write_velocity) then
                  if (allocated(kg)) deallocate(kg, gv)
                  allocate(kg(3,ngu), gv(3,ngu))
                  do ig = 1, ngu
                     gv(:,ig) = matmul(s%bvec, real(mill(:,ig), dp))
                     kg(:,ig) = gv(:,ig) + map(im)%xk
                  end do
                  if (ps%active) then
                     call pseudo_velocity(ps, kg, c, vnl)
                     call dipole_block(ud, dipole_kind, dipole_tol, kg, gv, &
                                       c, s%et(1:nb,ik,psi_spin), pmax, vnl, uv=uvel)
                  else
                     call dipole_block(ud, dipole_kind, dipole_tol, kg, gv, &
                                       c, s%et(1:nb,ik,psi_spin), pmax, uv=uvel)
                  end if
               end if
            end do
         end if
         write(c1,'(i0," k-points x ",i0," bands")') nkf, nb
         if (write_psi) then
            close(up)
            write(stdout,'(a)') ' written '//trim(psi_file)//' ('//trim(c1)// &
               ', '//trim(psi_format)//')'
            call report_norms(nmin, nmax, psi_normalize)
         end if
         if (write_dipole) then
            close(ud)
            write(stdout,'(a,es12.4)') ' written '//trim(dipole_file)//' ('// &
               trim(dipole_kind)//'), largest |D| =', pmax
         end if
         if (write_velocity) then
            close(uvel)
            write(stdout,'(a)') ' written '//trim(velocity_output_file)//' (velocity matrix)'
         end if
         write(stdout,'(a)') ' written '//trim(weight_file)//', '// &
            trim(kpoints_file)//', band_energies.dat'
         if (ic > 0) write(stdout,'(a)') ' written '//trim(energy_file)// &
            ' (band ic, Hartree)'
      end if

      ! wait until rank 0 has written the files (an all-reduce is a barrier)
      sync = 0.0_dp
      call para_sum(sync)
      if (write_density) then
         call require(write_psi, 'write_density needs write_psi = .true.')
         call run_density()
      end if

      if (ionode) then
         write(stdout,'(a)') ' ---- values for the inputs of the next steps ----'
         write(stdout,'(a,i0)')  '   nk = ', nk
         write(stdout,'(a,i0,a,i0,a,i0,a,i0)') '   n1 = ', n1, ', n2 = ', n2, &
            ', n3 = ', n3, ', nbnd_file = ', nb
         write(stdout,'(a,3(f20.12,","))') '   a1 = ', a1
         write(stdout,'(a,3(f20.12,","))') '   a2 = ', a2
         write(stdout,'(a,3(f20.12,","))') '   a3 = ', a3
         if (n_occ > 0) write(stdout,'(a,i0)') '   n_occ = ', n_occ
      end if
   end subroutine run_import

   !> Write kpoints_card.txt with the full k_mesh for the QE nscf run.
   subroutine run_kmesh()
      real(dp), allocatable :: kc(:,:)
      integer :: u, n
      character(len=64) :: c1
      call require(all(k_mesh > 0), 'k_mesh (three integers > 0) must be set')
      call require(all(k_shift == 0 .or. k_shift == 1), 'k_shift must be 0 or 1')
      if (.not. ionode) return
      call kmesh_crystal(k_mesh, k_shift, kc)
      u = open_new('kpoints_card.txt')
      write(u,'(a)') 'K_POINTS crystal'
      write(u,'(i0)') size(kc, 2)
      do n = 1, size(kc, 2)
         write(u,'(3f16.12,f6.1)') kc(:,n), 1.0_dp
      end do
      close(u)
      write(c1,'(i0," x ",i0," x ",i0)') k_mesh
      write(stdout,'(a,i0,a)') ' written kpoints_card.txt: full '//trim(c1)// &
         ' mesh, ', size(kc, 2), ' k-points'
      write(stdout,'(a)') ' Put it in the nscf input (replacing K_POINTS) and set'// &
         ' nosym = .true., noinv = .true. in &SYSTEM.'
   end subroutine run_kmesh

   subroutine require(ok, msg)
      logical,          intent(in) :: ok
      character(len=*), intent(in) :: msg
      if (.not. ok) call bee_error('import', msg)
   end subroutine require

end module bee_import
