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
!>   density_file     n, |grad n|, lap n from bands 1..n_occ (write_density)
!> It replaces the separate 'psi', 'dipole' and 'density' runs (which stay
!> available for pw2casino files). The k-points must be the full uniform
!> mesh (nscf with nosym = .true., noinv = .true.); this is checked.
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
   use bee_density,  only: run_density
   implicit none
   private
   public :: run_import, run_kmesh

contains

   subroutine run_import()
      type(qe_save)  :: s
      type(qe_grid)  :: g
      type(grid_dft) :: t
      integer,     allocatable :: imesh(:), mill(:,:)
      complex(dp), allocatable :: c(:,:)
      real(dp),    allocatable :: kg(:,:), gv(:,:)
      real(dp) :: tpiba, nmin, nmax, pmax, gap, sync
      integer  :: mesh(3), ik, ig, nb, ngu, npol, u, ub, uk, ue, uv, up, ud, nbw
      character(len=64) :: c1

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
      if (all(k_mesh == 0)) then
         call check_full_mesh(s, mesh, s%mp_shift, imesh)
      else
         call check_full_mesh(s, mesh, k_shift, imesh)
      end if

      ! values for this and the later steps
      nk = s%nks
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
         write(stdout,'(a,i0,a,i0,a,f8.3,a,i0)') ' k-points: ', s%nks, &
            ', bands: ', s%nbnd, ', electrons: ', s%nelec, ', spin channels: ', s%nspin
         write(c1,'(i0," x ",i0," x ",i0)') mesh
         write(stdout,'(a)') ' full mesh '//trim(c1)//' found (all points,'// &
            ' equal weights)'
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
            '        k (crystal)                         mesh index'
         do ik = 1, s%nks
            write(u,'(3f18.10,f20.12)') s%xk(:,ik)/tpiba, s%wk(ik)
            write(uk,'(i6,3f14.8,3x,3f12.8,i8)') ik, s%xk(:,ik), &
               k_cart_to_crystal(s, s%xk(:,ik)), imesh(ik)
            write(ub,'(10000f16.8)') hartree_ev*s%et(:,ik,psi_spin)
         end do
         close(u); close(uk); close(ub)
         if (ic > 0) then
            ue = open_new(energy_file)
            do ik = 1, s%nks
               write(ue,'(es24.15)') s%et(ic,ik,psi_spin)
            end do
            close(ue)
         end if
         if (iv > 0 .and. len_trim(energy_v_file) > 0) then
            uv = open_new(energy_v_file)
            do ik = 1, s%nks
               write(uv,'(es24.15)') s%et(iv,ik,psi_spin)
            end do
            close(uv)
         end if

         ! ---- wavefunctions: grid and dipoles, one k-point at a time
         call grid_setup(n1, n2, n3, a1, a2, a3, g)
         if (write_psi) then
            call grid_dft_setup(g, psi_phase, t)
            up = psi_open(psi_file, psi_format, s%nks, nb, g)
         end if
         if (write_dipole) ud = open_new(dipole_file)
         nmin = huge(1.0_dp); nmax = 0.0_dp; pmax = 0.0_dp
         nbw = nb
         if (write_dipole .or. write_psi) then
            do ik = 1, s%nks
               call qe_read_wfc(s, ik, psi_spin, nbw, mill, c, npol)
               if (npol /= 1) call bee_error('run_import', 'spinor wavefunctions'// &
                                             ' are not supported yet')
               ngu = size(mill, 2)
               if (n_g_max > 0) ngu = min(ngu, n_g_max)
               if (write_psi) call write_states(up, psi_format, g, t, s%xk(:,ik), &
                  mill(:,1:ngu), c(1:ngu,:), psi_normalize, nmin, nmax)
               if (write_dipole) then
                  if (allocated(kg)) deallocate(kg, gv)
                  allocate(kg(3,ngu), gv(3,ngu))
                  do ig = 1, ngu
                     gv(:,ig) = matmul(s%bvec, real(mill(:,ig), dp))
                     kg(:,ig) = gv(:,ig) + s%xk(:,ik)
                  end do
                  call dipole_block(ud, dipole_kind, dipole_tol, kg, gv, &
                                    c(1:ngu,:), s%et(1:nb,ik,psi_spin), pmax)
               end if
            end do
         end if
         write(c1,'(i0," k-points x ",i0," bands")') s%nks, nb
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
