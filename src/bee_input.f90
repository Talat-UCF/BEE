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
   namelist /system/  nk, ik_ref, energy_file, energy_unit, weight_file
   namelist /kernel/  psi_file, density_file, density_nonloc_file,        &
                      kernel_prefix, w_output_file, kernels, n1, n2, n3,   &
                      nbnd_file, iv, ic, a1, a2, a3, n_min, g_lr,          &
                      g_self_lr, g_self_slater, minimum_image
   namelist /casida/  kernel_file, corr_file, w_file, kernel_scale,       &
                      epsilon, x_corr, epsilon_ee, ee_spin_factor,         &
                      weighting, write_vectors, spectra, oscillator,       &
                      omega_min, omega_step, n_omega, gamma2,              &
                      temperature_em, emission_scale
   namelist /dmft/    dos_file, n_orb, n_eps, mu, n_site, imp_site,       &
                      n_corr, dos_column_map, d_eps, i_fermi, temperature, &
                      n_matsubara, u_start, u_step, n_u, j_over_u,         &
                      alpha_u, sigma_init, mix, mix_late, mix_switch,      &
                      tol_sigma, tol_mu, max_iter, update_mu, n_electrons, &
                      mu_damping, ipt_interpolation
   namelist /fxc/     dos_file, n_orb, n_eps, mu, sigma_file, n_w,        &
                      skip_cols, mu0, delta, a_sr, a_si, copy_to, copy_from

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

   subroutine set_defaults_and_check()
      integer :: i
      select case (calculation)
      case ('kernel', 'exciton', 'trion')
         call require(nk > 0, '&system nk must be > 0')
         if (ik_ref == 0) ik_ref = nk
         call require(ik_ref >= 1 .and. ik_ref <= nk, 'ik_ref out of range')
      end select

      select case (calculation)
      case ('kernel')
         call require(n1 > 0 .and. n2 > 0 .and. n3 > 0, &
                      '&kernel n1, n2, n3 must be > 0')
         call require(iv > 0 .and. ic > 0, '&kernel iv and ic must be > 0')
         if (nbnd_file == 0) nbnd_file = max(iv, ic)
         call require(nbnd_file >= max(iv, ic), 'nbnd_file < max(iv,ic)')
         call require(abs(a1(1))+abs(a1(2))+abs(a1(3)) > 0.0_dp .and. &
                      abs(a2(1))+abs(a2(2))+abs(a2(3)) > 0.0_dp .and. &
                      abs(a3(1))+abs(a3(2))+abs(a3(3)) > 0.0_dp,     &
                      '&kernel lattice vectors a1, a2, a3 must be set')
      case ('exciton', 'trion')
         weighting  = to_lower(adjustl(weighting))
         oscillator = to_lower(adjustl(oscillator))
         call require(weighting == 'column' .or. weighting == 'symmetric', &
                      "weighting must be 'column' or 'symmetric'")
         call require(oscillator == 'legacy' .or. oscillator == 'weighted', &
                      "oscillator must be 'legacy' or 'weighted'")
         call require(epsilon /= 0.0_dp, 'epsilon must be non-zero')
         if (calculation == 'trion') &
            call require(epsilon_ee /= 0.0_dp, 'epsilon_ee must be non-zero')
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
      case ('kernel')
         write(stdout, nml=system); write(stdout, nml=kernel)
      case ('exciton', 'trion')
         write(stdout, nml=system); write(stdout, nml=casida)
      case ('dmft')
         write(stdout, nml=dmft)
      case ('fxc')
         write(stdout, nml=fxc)
      end select
      write(stdout,'(a)') ' ============================================='
   end subroutine echo_input

end module bee_input
