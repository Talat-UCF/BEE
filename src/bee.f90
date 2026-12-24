!> BEE - Binding Energies and Excitations
!>
!> Usage:  bee.x [input_file]          (default input file: bee.in)
!>         mpirun -np N bee.x bee.in
!>
!> From QE           : calculation = 'import' (QE save directory), 'kmesh'
!>                     ('psi', 'dipole' for pw2casino files)
!> From exciting     : calculation = 'import_exciting' (BSE run directory)
!> Static properties : calculation = 'density', 'kernel', 'exciton', 'trion'
!> Dynamics          : calculation = 'dmft', 'fxc', 'tddft', 'qed_tddft'
program bee
   use bee_kinds
   use bee_variables, only: calculation, pwfn_file, psi_file, n1, n2, n3, &
                            psi_phase, n_g_max, psi_spin, nbnd_file,     &
                            psi_normalize, dipole_file, dipole_kind,     &
                            dipole_tol, psi_format, trion_model
   use bee_parallel
   use bee_input,     only: read_input
   use bee_kernels,   only: run_kernels
   use bee_exciting,  only: run_import_exciting
   use bee_casida,    only: run_casida
   use bee_trion,     only: run_trion
   use bee_biexciton, only: run_biexciton
   use bee_dmft,      only: run_dmft
   use bee_fxc,       only: run_fxc
   use bee_density,   only: run_density
   use bee_tddft,     only: run_tddft
   use bee_qe,        only: pwfn_to_psi, pwfn_dipoles
   use bee_import,    only: run_import, run_kmesh
   implicit none
   character(len=256) :: fname
   integer(i8) :: c0, c1, rate

   call para_init()
   call system_clock(c0, rate)

   fname = 'bee.in'
   if (command_argument_count() >= 1) call get_command_argument(1, fname)

   if (ionode) then
      write(stdout,'(a)') ' ================================================'
      write(stdout,'(a)') '  BEE - Binding Energies and Excitations  v'//bee_version
      write(stdout,'(a,i0,a)') '  running on ', nproc, ' MPI process(es)'
      write(stdout,'(a)') '  input file: '//trim(fname)
      write(stdout,'(a)') ' ================================================'
   end if

   call read_input(fname)

   select case (calculation)
   case ('kernel');  call run_kernels()
   case ('exciton'); call run_casida(.false.)
   case ('trion')
      if (trion_model == 'three_particle') then
         call run_trion()
      else
         call run_casida(.true.)
      end if
   case ('biexciton'); call run_biexciton()
   case ('import_exciting'); call run_import_exciting()
   case ('dmft');    call run_dmft()
   case ('fxc');     call run_fxc()
   case ('density'); call run_density()
   case ('tddft');   call run_tddft(.false.)
   case ('qed_tddft'); call run_tddft(.true.)
   case ('import');  call run_import()
   case ('kmesh');   call run_kmesh()
   case ('psi')
      call pwfn_to_psi(pwfn_file, psi_file, n1, n2, n3, psi_phase, n_g_max, &
                       psi_spin, nbnd_file, psi_normalize, psi_format)
   case ('dipole')
      call pwfn_dipoles(pwfn_file, dipole_file, dipole_kind, n_g_max, psi_spin, &
                        nbnd_file, dipole_tol)
   end select

   call system_clock(c1)
   if (ionode) write(stdout,'(a,f12.2,a)') ' BEE finished, wall time ', &
                    real(c1 - c0, dp)/real(rate, dp), ' s'
   call para_end()
end program bee
