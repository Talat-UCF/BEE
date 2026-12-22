!> Reads the BEE input file (Fortran namelists) into bee_variables,
!> fills derived defaults, checks consistency and echoes the result.
module bee_input
   use bee_kinds
   use bee_variables
   use bee_parallel, only: bee_error, ionode
   use bee_io,       only: open_old, to_lower
   implicit none
   private
   public :: read_input

   namelist /control/ calculation, verbosity
   namelist /system/  nk, ik_ref, energy_file, energy_v_file, energy_unit, &
                      weight_file
   namelist /kernel/  psi_file, density_file, density_nonloc_file,        &
                      kernel_prefix, w_output_file, g_output_file,         &
                      kernels, pair_type, xc_form, n1, n2, n3, nbnd_file,  &
                      iv, ic, n_val, n_cond, pair_file,                    &
                      a1, a2, a3, n_min, alpha_lr, minimum_image,          &
                      image_shells, density_source, n_occ, write_nonloc,   &
                      g_bands, pwfn_file, psi_phase, n_g_max, psi_spin,    &
                      psi_normalize, dipole_file, dipole_kind, dipole_tol, &
                      qe_save_dir, k_mesh, k_shift, write_psi, write_dipole, &
                      write_density, psi_format, kpoints_file, fxcg_file,  &
                      yambo_save, yambo_qp_file, yambo_w_dir, yambo_bse_dir, &
                      yambo_ng_pair, w_screened_file, fxc_ng, w_ng, &
                      fxc_tol, optical_q
   namelist /casida/  kernel_file, corr_file, w_file, kernel_scale,       &
                      epsilon, x_corr, epsilon_ee, ee_spin_factor,         &
                      exciton_energy, weighting, herm_tol, write_vectors,  &
                      spectra, oscillator, lineshape, broadening,          &
                      omega_min, omega_step, n_omega, gamma2,              &
                      temperature_em, emission_scale, pair_file,           &
                      band_energy_file, dipole_file, scissor, write_epsilon
   namelist /dmft/    dos_file, n_orb, n_eps, mu, n_site, imp_site,       &
                      n_corr, dos_column_map, d_eps, i_fermi, temperature, &
                      n_matsubara, u_start, u_step, n_u, j_over_u,         &
                      alpha_u, sigma_init, mix, mix_late, mix_switch,      &
                      tol_sigma, tol_mu, max_iter, update_mu, n_electrons, &
                      mu_damping, ipt_interpolation
   namelist /fxc/     dos_file, n_orb, n_eps, mu, sigma_file, n_w,        &
                      skip_cols, mu0, delta, a_sr, a_si, bubble_range,     &
                      write_orbital
   namelist /tddft/   band_energy_file, energy_format, nbnd_total,        &
                      band_min, band_max, n_occ, dipole_file,              &
                      dipole_format, dipole_unit, gauge, dipole_kind,      &
                      dipole_elements, velocity_file, coupling, scissor,   &
                      t2, t_max, n_time,                                   &
                      propagator, e_max, omega0, envelope, tau, t_center,  &
                      pol_e1, pol_e2, phi_min, phi_max, n_phi, fxc_mode,   &
                      g_file, fxc_file, fxc_static, fxc_shift, n_memory,   &
                      current, fft_window, n_harmonics, output_every
   namelist /qed/     n_modes, omega_mode_min, omega_mode_max,             &
                      photon_lambda, photon_classical, photon_quantum,     &
                      photon_memory, photon_feedback

contains

   !> Read all namelist groups from fname. A missing group keeps its
   !> defaults; a malformed group stops the run with the compiler message.
   subroutine read_input(fname)
      character(len=*), intent(in) :: fname
      integer :: u

      u = open_old(fname)
      call read_group(u, 'control')
      call read_group(u, 'system')
      call read_group(u, 'kernel')
      call read_group(u, 'casida')
      call read_group(u, 'dmft')
      call read_group(u, 'fxc')
      call read_group(u, 'tddft')
      call read_group(u, 'qed')
      close(u)

      calculation = to_lower(adjustl(calculation))
      call set_defaults_and_check()
      if (ionode) then
         if (verbosity > 1) then
            call echo_input()
         else
            call echo_file(fname)
         end if
      end if
   end subroutine read_input

   !> Copy the input file to the output (default verbosity).
   subroutine echo_file(fname)
      character(len=*), intent(in) :: fname
      character(len=512) :: line
      integer :: u, ios
      u = open_old(fname)
      write(stdout,'(a)') ' ----- input file -----'
      do
         read(u,'(a)', iostat=ios) line
         if (ios /= 0) exit
         write(stdout,'(a)') '  '//trim(line)
      end do
      write(stdout,'(a)') ' ----------------------  (verbosity = 2 prints all parameters)'
      close(u)
   end subroutine echo_file

   subroutine read_group(u, group)
      integer,          intent(in) :: u
      character(len=*), intent(in) :: group
      integer :: ios
      character(len=256) :: msg
      rewind(u)
      select case (group)
      case ('control'); read(u, nml=control, iostat=ios, iomsg=msg)
      case ('system');  read(u, nml=system,  iostat=ios, iomsg=msg)
      case ('kernel');  read(u, nml=kernel,  iostat=ios, iomsg=msg)
      case ('casida');  read(u, nml=casida,  iostat=ios, iomsg=msg)
      case ('dmft');    read(u, nml=dmft,    iostat=ios, iomsg=msg)
      case ('fxc');     read(u, nml=fxc,     iostat=ios, iomsg=msg)
      case ('tddft');   read(u, nml=tddft,   iostat=ios, iomsg=msg)
      case ('qed');     read(u, nml=qed,     iostat=ios, iomsg=msg)
      end select
      if (ios > 0) call bee_error('read_input', 'error in namelist &'// &
                                  group//': '//trim(msg))
      ! ios < 0 means the group is absent: keep the defaults.
   end subroutine read_group

   subroutine require(ok, msg)
      logical,          intent(in) :: ok
      character(len=*), intent(in) :: msg
      if (.not. ok) call bee_error('read_input', msg)
   end subroutine require

   !> Lower-case a keyword and check it against a list of allowed values.
   subroutine keyword(var, name, allowed)
      character(len=*), intent(inout) :: var
      character(len=*), intent(in)    :: name, allowed(:)
      integer :: i
      var = to_lower(adjustl(var))
      do i = 1, size(allowed)
         if (var == allowed(i)) return
      end do
      call bee_error('read_input', trim(name)//" = '"//trim(var)// &
                     "' is not allowed; use one of: "//join(allowed))
   end subroutine keyword

   pure function join(list) result(s)
      character(len=*), intent(in) :: list(:)
      character(len=256) :: s
      integer :: i
      s = trim(list(1))
      do i = 2, size(list)
         s = trim(s)//', '//trim(list(i))
      end do
   end function join

   subroutine set_defaults_and_check()
      integer :: i
      select case (calculation)
      case ('kernel', 'exciton', 'trion', 'density', 'fxc_static')
         call require(nk > 0, '&system nk must be > 0')
         if (ik_ref == 0) ik_ref = nk
         call require(ik_ref >= 1 .and. ik_ref <= nk, 'ik_ref out of range')
      end select

      select case (calculation)
      case ('kernel', 'density', 'fxc_static')
         call keyword(pair_type, 'pair_type', [character(8) :: 'trion', 'exciton'])
         call keyword(xc_form, 'xc_form', [character(8) :: 'standard', 'legacy'])
         call keyword(density_source, 'density_source', [character(8) :: 'file', 'psi'])
         call keyword(psi_format, 'psi_format', [character(8) :: 'text', 'binary'])
         call require(n1 > 0 .and. n2 > 0 .and. n3 > 0, &
                      '&kernel n1, n2, n3 must be > 0')
         call require(abs(a1(1))+abs(a1(2))+abs(a1(3)) > 0.0_dp .and. &
                      abs(a2(1))+abs(a2(2))+abs(a2(3)) > 0.0_dp .and. &
                      abs(a3(1))+abs(a3(2))+abs(a3(3)) > 0.0_dp,     &
                      '&kernel lattice vectors a1, a2, a3 must be set')
         call require(all(image_shells >= 0), 'image_shells must be >= 0')
         if (pair_type == 'trion') then
            call require(.not. minimum_image .and. all(image_shells == 0), &
               'minimum_image and image_shells need pair_type = ''exciton'''// &
               ' (fixed-hole pairs are an isolated-cell model, see the docs)')
         end if
         call require(.not. (minimum_image .and. any(image_shells > 0)), &
                      'use either minimum_image or image_shells, not both')
         if (len_trim(kernel_prefix) == 0) then
            if (pair_type == 'trion') then
               kernel_prefix = 'F_tr_kq_'
            else
               kernel_prefix = 'F_kq_'
            end if
         end if
         if (calculation == 'density' .or. density_source == 'psi') then
            call require(n_occ > 0, '&kernel n_occ (occupied bands) must be > 0')
            if (nbnd_file == 0) nbnd_file = max(iv, ic + n_cond - 1, n_occ)
            call require(nbnd_file >= n_occ, 'nbnd_file < n_occ')
         end if
         if (calculation == 'fxc_static') then
            call require(pair_type == 'exciton', 'fxc_static needs pair_type = ''exciton''')
            call require(fxc_ng >= 0 .and. w_ng >= 0, 'fxc_ng and w_ng must be >= 0')
            call require(fxc_tol > 0.0_dp .and. fxc_tol < 1.0_dp, &
                         'fxc_tol must be between 0 and 1')
            call require(sum(optical_q**2) > 0.0_dp, 'optical_q must not be 0')
            call require(to_lower(adjustl(psi_phase)) == 'bloch', &
                         'fxc_static needs the states of psi_phase = ''bloch''')
         end if
         if (calculation == 'kernel' .or. calculation == 'fxc_static') then
            if (nbnd_file == 0) nbnd_file = max(iv, ic + n_cond - 1, g_bands(2))
            call require(nbnd_file >= g_bands(2), 'nbnd_file < g_bands(2)')
            if (len_trim(pair_file) == 0) pair_file = 'pairs.dat'
         end if
      case ('import')
         call keyword(psi_phase, 'psi_phase', &
              [character(8) :: 'bloch', 'periodic', 'legacy'])
         call keyword(dipole_kind, 'dipole_kind', &
              [character(8) :: 'position', 'momentum', 'nabla', 'legacy'])
         call keyword(psi_format, 'psi_format', [character(8) :: 'text', 'binary'])
         call require(n1 >= 0 .and. n2 >= 0 .and. n3 >= 0, 'n1, n2, n3 must be >= 0')
         call require(n_g_max >= 0 .and. nbnd_file >= 0, &
                      'n_g_max and nbnd_file must be >= 0')
         call require(psi_spin == 1 .or. psi_spin == 2, 'psi_spin must be 1 or 2')
         call require(dipole_tol >= 0.0_dp, 'dipole_tol must be >= 0')
         call require(all(k_mesh >= 0), 'k_mesh must be >= 0')
         call require(all(k_shift == 0 .or. k_shift == 1), 'k_shift must be 0 or 1')
      case ('import_yambo')
         call keyword(psi_phase, 'psi_phase', &
              [character(8) :: 'bloch', 'periodic', 'legacy'])
         call keyword(psi_format, 'psi_format', [character(8) :: 'text', 'binary'])
         call require(len_trim(yambo_save) > 0, '&kernel yambo_save must be set'// &
                      ' (the SAVE folder of the Yambo run)')
         call require(all([n1, n2, n3] > 0) .or. all([n1, n2, n3] == 0), &
                      'n1, n2, n3 must be all > 0 or all 0')
         call require(nbnd_file >= 0 .and. yambo_ng_pair >= 0, &
                      'nbnd_file and yambo_ng_pair must be >= 0')
         if (write_dipole) call require(to_lower(adjustl(dipole_kind)) == 'position', &
                      'import_yambo writes dipole_kind = ''position'' only')
         if (write_density) call require(write_psi .and. n_occ > 0, 'write_density'// &
                      ' needs write_psi = .true. and n_occ (occupied bands)')
      case ('kmesh')
         call require(all(k_mesh > 0), '&kernel k_mesh (three integers > 0) must be set')
         call require(all(k_shift == 0 .or. k_shift == 1), 'k_shift must be 0 or 1')
      case ('psi')
         call keyword(psi_format, 'psi_format', [character(8) :: 'text', 'binary'])
         call keyword(psi_phase, 'psi_phase', &
              [character(8) :: 'bloch', 'periodic', 'legacy'])
         call require(n1 > 0 .and. n2 > 0 .and. n3 > 0, &
                      '&kernel n1, n2, n3 must be > 0')
         call require(n_g_max >= 0 .and. nbnd_file >= 0, &
                      'n_g_max and nbnd_file must be >= 0')
         call require(psi_spin == 1 .or. psi_spin == 2, 'psi_spin must be 1 or 2')
      case ('dipole')
         call keyword(dipole_kind, 'dipole_kind', &
              [character(8) :: 'position', 'momentum', 'nabla', 'legacy'])
         call require(n_g_max >= 0 .and. nbnd_file >= 0, &
                      'n_g_max and nbnd_file must be >= 0')
         call require(psi_spin == 1 .or. psi_spin == 2, 'psi_spin must be 1 or 2')
         call require(dipole_tol >= 0.0_dp, 'dipole_tol must be >= 0')
      case ('exciton', 'trion')
         if (to_lower(adjustl(weighting)) == 'column') weighting = 'legacy'
         call keyword(weighting, 'weighting', &
              [character(10) :: 'auto', 'symmetric', 'general', 'legacy'])
         call keyword(oscillator, 'oscillator', &
              [character(10) :: 'weighted', 'coherent', 'none', 'legacy'])
         call keyword(lineshape, 'lineshape', [character(10) :: 'lorentzian', 'legacy'])
         call require(epsilon /= 0.0_dp, 'epsilon must be non-zero')
         call require(broadening > 0.0_dp, 'broadening must be > 0')
         if (calculation == 'trion') &
            call require(epsilon_ee /= 0.0_dp, 'epsilon_ee must be non-zero')
         if (write_epsilon) then
            call require(calculation == 'exciton', &
               'write_epsilon needs calculation = ''exciton''')
            call require(len_trim(pair_file) > 0, &
               'write_epsilon needs pair_file (written by the kernel run)')
            call require(weighting /= 'legacy', &
               'write_epsilon needs weighting = auto, symmetric or general')
         end if
      case ('dmft')
         call require(n_site > 0 .and. n_orb > 0 .and. n_eps > 0, &
                      '&dmft n_site, n_orb, n_eps must be > 0')
         call require(n_orb <= max_orb, 'n_orb > max_orb (32)')
         if (imp_site == 0) imp_site = n_site
         if (n_corr == 0) n_corr = n_orb
         call require(imp_site <= n_site .and. n_corr <= n_orb, &
                      'imp_site or n_corr out of range')
         if (all(dos_column_map(1:n_orb) == 0)) &
            dos_column_map(1:n_orb) = [(i, i = 1, n_orb)]
         call require(all(dos_column_map(1:n_orb) >= 1) .and. &
                      all(dos_column_map(1:n_orb) <= n_orb), &
                      'dos_column_map must contain 1..n_orb')
         if (update_mu) call require(n_electrons > 0.0_dp, &
                      'update_mu = .true. needs n_electrons')
      case ('fxc')
         call require(n_orb > 0 .and. n_eps > 1 .and. n_w > 0, &
                      '&fxc n_orb, n_eps, n_w must be > 0')
         call keyword(bubble_range, 'bubble_range', [character(8) :: 'full', 'positive'])
      case ('tddft', 'qed_tddft')
         call require(nk > 0, '&system nk must be > 0')
         call require(nbnd_total > 0, '&tddft nbnd_total must be > 0')
         call require(band_min >= 1 .and. band_max >= band_min .and. &
                      band_max <= nbnd_total, &
                      '&tddft needs 1 <= band_min <= band_max <= nbnd_total')
         call require(n_occ >= band_min .and. n_occ < band_max, &
                      '&tddft needs band_min <= n_occ < band_max')
         call require(n_time > 1 .and. t_max > 0.0_dp, 'n_time, t_max must be > 0')
         call require(n_phi >= 1, 'n_phi must be >= 1')
         call require(t2 > 0.0_dp .and. tau > 0.0_dp, 't2 and tau must be > 0')
         call require(output_every >= 1, 'output_every must be >= 1')
         call keyword(energy_format, 'energy_format', [character(8) :: 'qe', 'table'])
         if (to_lower(adjustl(dipole_format)) == 'legacy') dipole_format = 'blocks'
         call keyword(dipole_format, 'dipole_format', [character(8) :: 'blocks', 'list'])
         call keyword(dipole_unit, 'dipole_unit', [character(8) :: 'bohr', 'angstrom'])
         call keyword(gauge, 'gauge', [character(8) :: 'length', 'velocity', 'legacy'])
         call keyword(dipole_kind, 'dipole_kind', &
              [character(8) :: 'position', 'nabla', 'momentum'])
         if (gauge == 'length') call require(dipole_kind == 'position', &
             "gauge = 'length' needs dipole_kind = 'position'")
         if (gauge == 'velocity') call require(dipole_kind /= 'position', &
             "gauge = 'velocity' needs dipole_kind = 'nabla' or 'momentum'")
         call keyword(dipole_elements, 'dipole_elements', &
              [character(8) :: 'offdiag', 'all', 'vc'])
         call keyword(propagator, 'propagator', [character(8) :: 'rk4', 'heun'])
         call keyword(envelope, 'envelope', [character(8) :: 'cos2', 'gaussian', 'sech2'])
         call keyword(fxc_mode, 'fxc_mode', &
              [character(9) :: 'none', 'adiabatic', 'memory'])
         if (to_lower(adjustl(current)) == 'eq19') current = 'real_part'
         call keyword(current, 'current', [character(9) :: 'trace', 'real_part'])
         call keyword(fft_window, 'fft_window', [character(8) :: 'none', 'hann'])
         if (fxc_mode == 'memory') call require(n_memory > 0 .and. &
             len_trim(fxc_file) > 0, "fxc_mode = 'memory' needs fxc_file and n_memory > 0")
         if (calculation == 'qed_tddft') then
            call require(gauge == 'length', "qed_tddft needs gauge = 'length'")
            call require(n_modes >= 1, '&qed n_modes must be >= 1')
            call require(omega_mode_min > 0.0_dp .and. &
                         omega_mode_max >= omega_mode_min, &
                         '&qed needs 0 < omega_mode_min <= omega_mode_max')
            call keyword(photon_memory, 'photon_memory', &
                 [character(9) :: 'adiabatic', 'memory', 'none'])
         end if
      case default
         call bee_error('read_input', 'unknown calculation "'// &
                        trim(calculation)//'"')
      end select
   end subroutine set_defaults_and_check

   !> Echo the namelists relevant to this run, so that every output
   !> contains the exact parameters used.
   subroutine echo_input()
      write(stdout,'(a)') ' ===== input parameters (after defaults) ====='
      write(stdout, nml=control)
      select case (calculation)
      case ('kernel', 'density', 'fxc_static')
         write(stdout, nml=system); write(stdout, nml=kernel)
      case ('psi', 'dipole', 'import', 'import_yambo', 'kmesh')
         write(stdout, nml=kernel)
      case ('exciton', 'trion')
         write(stdout, nml=system); write(stdout, nml=casida)
      case ('dmft')
         write(stdout, nml=dmft)
      case ('fxc')
         write(stdout, nml=fxc)
      case ('tddft')
         write(stdout, nml=system); write(stdout, nml=tddft)
      case ('qed_tddft')
         write(stdout, nml=system); write(stdout, nml=tddft); write(stdout, nml=qed)
      end select
      write(stdout,'(a)') ' ============================================='
   end subroutine echo_input

end module bee_input
