!> calculation = 'exciton' or 'trion'  (static properties)
!>
!> Builds and diagonalises the effective two-particle Hamiltonian on the
!> k-point mesh (Tamm-Dancoff form of the Casida equation, see
!> docs/bee_subroutines.tex):
!>   H(k,q) = E(k) delta_kq + K(k,q) w(q)
!>   E(k)   = eps_c(k) - eps_v(k)          exciton (eps_v from energy_v_file,
!>                                          0 if it is not given)
!>          = eps_c(k) + E_exc              trion (exciton_energy)
!>   K      = kernel_scale/epsilon F + x_corr F_c
!>            [ + ee_spin_factor/epsilon_ee W ]   trions
!> w(q) are the k-point weights. With D = diag(w), K D is similar to the
!> matrix D^(1/2) K D^(1/2), which is Hermitian when K is: both have the
!> same eigenvalues (weighting = 'symmetric' or 'general'). The original
!> code gave K D to a Hermitian solver ('legacy'), which only reads one
!> triangle and therefore solves a different problem.
!> Eigenvalues are written relative to E(k_ref) (eV): negative values are
!> bound states.
!>
!> Several bands (pair_file set; written by the kernel run, n_val, n_cond):
!> the basis is the list of pairs p = (k, v, c) of pair_file, with
!>   E(p) = eps_c(k) - eps_v(k) + scissor     exciton
!>        = eps_c(k) + scissor + E_exc        trion
!> from band_energy_file (eV, one line per k-point, all bands), w(p) =
!> w(k), and E(k_ref) = E of the pair (k_ref, iv, ic).
!> write_epsilon (exciton): with Y_S the eigenvectors (sum_p |Y_S|^2 = 1),
!>   t_S = sum_p Y_S(p) sqrt(w(p)) <v k|r_j|c k>   (dipole_file, bohr)
!>   eps_j(w) = 1 - (4 pi/V) sum_S |t_S|^2 [1/(w - E_S + i d) - 1/(w + E_S + i d)]
!> (V cell volume, d = broadening; QE weights sum to 2, so both spins are
!> included). epsilon_ip_0 is the same with Y_S = 1 on one pair (no kernel).
!>
!> Frequency-dependent f_xc in pole form (exciton, pole_file written by the
!> kernel run with kernels = '... poles'): K(omega) = K + s sum_n g_n g_n^H
!> /(omega - wbar_n), s = kernel_scale/epsilon. With y_n = sqrt(s) g_n^H
!> D^(1/2) A/(omega - wbar_n) the Casida equation becomes the linear
!> Hermitian problem
!>   [ E + D^(1/2) K D^(1/2)    sqrt(s) D^(1/2) g ] [A]         [A]
!>   [ sqrt(s) g^H D^(1/2)      diag(wbar)        ] [y] = omega [y]
!> (one extra row per pole). Eq0 lists all its states; the oscillator
!> strengths and epsilon use the pair part A (|A|^2 + |y|^2 = 1).
!>
!> Full Casida equation (tamm_dancoff = .false., exciton): excitations and
!> de-excitations are coupled. For a static density kernel and time-reversal
!> symmetry the 2N x 2N problem reduces to the Hermitian N x N one
!>   [ E^2 + 2 sqrt(E) D^(1/2) K D^(1/2) sqrt(E) ] F = omega^2 F,
!> and epsilon keeps its formula with Y = sqrt(E/omega) F. Kernels fitted to a
!> Tamm-Dancoff BSE (nqs-res f_xc, pole_file) belong to tamm_dancoff = .true.
!>
!> Solvers (input solver; the kernels are distributed over the MPI ranks):
!>   'lapack'     all states, ZHEEV/ZGEEV on rank 0 (small problems)
!>   'scalapack'  all states, PZHEEVD on all ranks (make SCALAPACK=yes)
!>   'iterative'  the n_states lowest states (Davidson) and epsilon(omega) of
!>                all states as a continued fraction (Lanczos), see bee_solver
!>   'auto'       lapack up to 3000 pairs or if K is not Hermitian, else
!>                iterative (scalapack for spectra = .true.)
module bee_casida
   use bee_kinds
   use bee_variables
   use bee_parallel, only: ionode, nproc, rank, bee_error, block_range, para_bcast, &
                           para_sum
   use bee_io,       only: open_new, open_old
   use bee_matrix
   use bee_solver
   use bee_qe,       only: read_energies, read_weights
   implicit none
   private
   public :: run_casida, read_poles, read_band_energies

   interface
      subroutine zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
         import :: dp
         character, intent(in) :: jobz, uplo
         integer, intent(in) :: n, lda, lwork
         complex(dp), intent(inout) :: a(lda,*)
         real(dp), intent(out) :: w(*), rwork(*)
         complex(dp), intent(inout) :: work(*)
         integer, intent(out) :: info
      end subroutine zheev
      subroutine zgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, &
                       work, lwork, rwork, info)
         import :: dp
         character, intent(in) :: jobvl, jobvr
         integer, intent(in) :: n, lda, ldvl, ldvr, lwork
         complex(dp), intent(inout) :: a(lda,*)
         complex(dp), intent(out) :: w(*), vl(ldvl,*), vr(ldvr,*)
         complex(dp), intent(inout) :: work(*)
         real(dp), intent(out) :: rwork(*)
         integer, intent(out) :: info
      end subroutine zgeev
   end interface

contains

   subroutine run_casida(with_trion)
      logical, intent(in) :: with_trion
      real(dp),    allocatable :: e(:), ev_e(:), wk(:), ev(:), evi(:), wp(:)
      complex(dp), allocatable :: h(:,:), kt(:,:), x(:,:), gp(:,:)
      real(dp),    allocatable :: wbar(:), dg(:), ws(:)
      integer,     allocatable :: pk(:), pv(:), pc(:), pkc(:)
      complex(dp), allocatable :: rhoq(:)
      real(dp) :: q(4), e1(1)
      type(two_particle_h) :: hd
      character(len=16) :: scheme, method
      real(dp) :: dev, dm, eref, vol
      integer  :: i, n, pref, nbh, npole, c0, c1

      allocate(wk(nk))
      call read_weights(weight_file, nk, wk)
      if (any(wk <= 0.0_dp)) call bee_error('run_casida', &
          'all k-point weights must be > 0')
      if (len_trim(pair_file) > 0) then
         ! ---- several bands: pairs (k, v, c) of pair_file
         call read_pairs(with_trion, pk, pv, pc, pkc, rhoq, q, pref, nbh, vol)
         n = size(pk)
         allocate(e(n))
         call pair_energies(with_trion, pk, pv, pc, pkc, e)
         wp = wk(pk)
         if (allocated(rhoq) .and. ionode) write(stdout,'(a,3f10.6,a)') &
            ' pairs of momentum q =', q(1:3), ' (crystal coordinates)'
         if (ionode) write(stdout,'(a,i0,a)') ' pairs: ', n, ' from '// &
            trim(pair_file)//', energies from '//trim(band_energy_file)
      else
         ! ---- one pair per k-point
         n = nk
         pref = ik_ref
         allocate(e(n))
         call read_energies(energy_file, nk, energy_unit, e)
         if (.not. with_trion .and. len_trim(energy_v_file) > 0) then
            allocate(ev_e(nk))
            call read_energies(energy_v_file, nk, energy_unit, ev_e)
            e = e - ev_e
         end if
         e = e + scissor/hartree_ev
         wp = wk
      end if
      eref = e(pref)
      if (allocated(rhoq)) then              ! the same reference for every q
         call pair_energies(.false., [ik_ref], pv(pref:pref), pc(pref:pref), [ik_ref], e1)
         eref = e1(1)
      end if
      if (with_trion) e = e + exciton_energy/hartree_ev
      ! H = diag(dg) + sqrt(ws) K sqrt(ws)
      dg = e; ws = wp
      if (.not. tamm_dancoff) then
         if (any(e <= 0.0_dp)) call bee_error('run_casida', 'tamm_dancoff = .false.'// &
            ' needs pair energies > 0 (energy_v_file or pair_file)')
         dg = e**2; ws = 2.0_dp*e*wp
         hd%squared = .true.
         hd%unit = 2.0_dp*minval(e)
      end if

      npole = 0
      if (len_trim(pole_file) > 0) then
         call read_poles(n, wbar, gp)
         npole = size(wbar)
         gp = sqrt(kernel_scale/epsilon)*gp
      end if

      ! ---- total kernel K (without weights): each rank reads its columns
      ! of the matrices; the factored kernels are kept apart in hd%fs
      if (len_trim(kernel_file) > 0 .and. kernel_scale /= 0.0_dp) &
         call read_kernel(kernel_file, n, n+npole, kernel_scale/epsilon, hd%k, hd%fs)
      if (len_trim(corr_file) > 0 .and. x_corr /= 0.0_dp) &
         call read_kernel(corr_file, n, n+npole, x_corr, hd%k, hd%fs)
      if (with_trion) &
         call read_kernel(w_file, n, n+npole, ee_spin_factor/epsilon_ee, hd%k, hd%fs)

      dev = 0.0_dp
      if (allocated(hd%k)) call hermitian_part(n, n+npole, hd%k, dev, .false.)
      if (allocated(hd%fs)) then
         do i = 1, size(hd%fs)
            dm = sqrt(sum(abs(hd%fs(i)%m - conjg(transpose(hd%fs(i)%m)))**2) &
                      /max(sum(abs(hd%fs(i)%m)**2), tiny(1.0_dp)))
            dev = max(dev, dm)
         end do
      end if
      scheme = weighting
      if (scheme == 'auto') then
         scheme = 'symmetric'
         if (dev > herm_tol) scheme = 'general'
      end if
      if (npole > 0 .and. scheme /= 'symmetric') call bee_error('run_casida', 'pole_file'// &
         ' needs a Hermitian kernel (|K - K^H|/|K| above herm_tol)')
      if (.not. tamm_dancoff .and. scheme /= 'symmetric') call bee_error('run_casida', &
         'tamm_dancoff = .false. needs a Hermitian kernel')
      method = solver
      if (method == 'auto') then
         method = 'iterative'
         if (spectra) method = 'scalapack'
         if (n + npole <= 3000 .or. scheme /= 'symmetric') method = 'lapack'
      end if
      if (method /= 'lapack' .and. scheme /= 'symmetric') call bee_error('run_casida', &
         'solver = '''//trim(method)//''' needs a Hermitian kernel; use solver ='// &
         ' ''lapack'', or weighting = ''symmetric'' (Hermitian part of K)')
      if (method == 'iterative' .and. spectra) call bee_error('run_casida', &
         'spectra needs all states: use solver = ''scalapack'' or ''lapack''')
      if (ionode) then
         write(stdout,'(a,es10.3)') ' |K - K^H| / |K| = ', dev
         write(stdout,'(a)') ' weighting scheme: '//trim(scheme)
         if (npole > 0) write(stdout,'(a,i0,a,f10.4,a,f10.4,a)') ' f_xc poles: ', &
            npole, ' from '//trim(pole_file)//' (', hartree_ev*minval(wbar), ' to', &
            hartree_ev*maxval(wbar), ' eV), extended Casida matrix'
         if (scheme == 'symmetric' .and. dev > herm_tol) write(stdout,'(a)') &
            ' WARNING: K is not Hermitian; its Hermitian part is used.'
         if (scheme == 'legacy') write(stdout,'(a)') ' WARNING: legacy '// &
            'weighting solves a different (wrong) eigenproblem; use it only'// &
            ' to reproduce old results.'
         write(stdout,'(a,i0,a,i0,a)') ' solver: '//trim(method)//', matrix of order ', &
            n + npole, ' on ', nproc, ' MPI process(es)'
         flush(stdout)
      end if

      if (method /= 'lapack') then
         call solve_parallel()
         return
      end if

      ! ---- LAPACK on rank 0
      call block_range(n+npole, rank, c0, c1)
      if (.not. allocated(hd%k)) then
         allocate(hd%k(n, max(1, min(c1, n)-c0+1)))
         hd%k = zero
      end if
      if (allocated(hd%fs)) then
         do i = 1, size(hd%fs)
            call factors_to_matrix(n, n+npole, hd%fs(i)%m, hd%fs(i)%y, hd%k)
         end do
         deallocate(hd%fs)
      end if
      call gather_matrix(n, n+npole, hd%k, kt)
      deallocate(hd%k)
      if (.not. ionode) return
      allocate(ev(n), evi(n), h(n,n), x(n,n))
      evi = 0.0_dp
      select case (scheme)
      case ('legacy')
         h = kt*spread(wp, 1, n)
         call add_diagonal(h, e)
         call diag_hermitian(h, ev)
         x = h
      case ('symmetric')
         h = kt*spread(sqrt(ws), 1, n)*spread(sqrt(ws), 2, n)
         h = 0.5_dp*(h + conjg(transpose(h)))
         call add_diagonal(h, dg)
         if (npole > 0) then
            ! extended matrix: one row per pole of f_xc
            deallocate(x, ev)
            allocate(x(n+npole, n+npole), ev(n+npole))
            x = zero
            x(1:n, 1:n) = h
            do i = 1, npole
               x(1:n, n+i) = sqrt(wp)*gp(:,i)
               x(n+i, 1:n) = conjg(x(1:n, n+i))
               x(n+i, n+i) = wbar(i)
            end do
            call diag_hermitian(x, ev)
         else
            call diag_hermitian(h, ev)
            x = h
         end if
         if (hd%squared) call from_squared(ev, x, 1)
      case ('general')
         h = kt*spread(wp, 1, n)
         call add_diagonal(h, e)
         call diag_general(h, ev, evi, x)
         ! X = sqrt(w) A, normalised: sum_k |X(k)|^2 = 1
         do i = 1, n
            x(:,i) = sqrt(wp)*x(:,i)
            x(:,i) = x(:,i)/sqrt(sum(abs(x(:,i))**2))
         end do
         if (ionode .and. maxval(abs(evi)) > 1.0e-10_dp) write(stdout, &
            '(a,es10.3,a)') ' WARNING: complex eigenvalues, max |Im E| =', &
            hartree_ev*maxval(abs(evi)), ' eV (third column of Eq0)'
      end select

      call write_energies(ev, eref, evi, scheme == 'general')
      ! spectra and epsilon from the pair part of the eigenvectors
      if (write_vectors) call write_eigenvectors(x)
      if (spectra) call write_spectra(hartree_ev*ev, strengths(x(1:n,:), wp, 1, size(ev)))
      if (write_epsilon) call write_eps_states()

   contains

      !> 'iterative' and 'scalapack'
      subroutine solve_parallel()
         complex(dp), allocatable :: phi(:,:), d(:,:), t(:,:)
         real(dp),    allocatable :: om(:), im(:,:), re(:,:), f(:,:), osc(:)
         integer :: j, ns
         if (allocated(hd%k)) call hermitian_part(n, n+npole, hd%k, dev, .true.)
         if (allocated(hd%fs)) then
            do j = 1, size(hd%fs)
               hd%fs(j)%m = 0.5_dp*(hd%fs(j)%m + conjg(transpose(hd%fs(j)%m)))
            end do
         end if
         if (npole > 0) then
            call h_setup(hd, e, wp, wbar, gp)
         else
            call h_setup(hd, dg, ws)
         end if
         if (write_epsilon) then
            allocate(d(3, n))
            d = zero
            if (ionode) call pair_dipoles(d)
            call para_bcast(d)
         end if
         ns = min(max(1, n_states), n + npole)

         if (method == 'iterative') then
            call lowest_states(hd, ns, solver_tol/hartree_ev, max_iter_eig, ev, x, verbosity > 1)
            if (hd%squared) call check_stable(ev)
            if (ionode) call write_energies(ev, eref)
            if (hd%squared) then                     ! Y = sqrt(E/omega) F
               do j = 1, hd%nl
                  x(j,:) = x(j,:)*sqrt(e(hd%c0+j-1)/ev)
               end do
            end if
            if (write_vectors) call write_columns_of_states(x, .true.)
            if (write_epsilon) then
               allocate(phi(max(1, hd%nloc), 3), om(n_omega), im(3, n_omega), re(3, n_omega))
               phi = zero
               do j = 1, hd%nl
                  phi(j,:) = conjg(d(:, hd%c0+j-1))
                  if (hd%squared) phi(j,:) = sqrt(e(hd%c0+j-1))*phi(j,:)
               end do
               om = [((omega_min + omega_step*j)/hartree_ev, j = 0, n_omega - 1)]
               call lanczos_epsilon(hd, phi, om, broadening/hartree_ev, epsilon_tol, &
                                    max_lanczos, im, re, verbosity > 1)
               if (ionode) then
                  call eps_table('epsilon_0', vol, im, re)
                  call eps_file('epsilon_ip_0', vol, e, abs(d)**2)
               end if
            end if
         else
            ! all states: factored kernels expanded into the matrix
            if (.not. allocated(hd%k)) then
               allocate(hd%k(n, max(1, hd%nl)))
               hd%k = zero
            end if
            if (allocated(hd%fs)) then
               do j = 1, size(hd%fs)
                  call factors_to_matrix(n, n+npole, hd%fs(j)%m, hd%fs(j)%y, hd%k)
               end do
               deallocate(hd%fs)
            end if
            allocate(ev(n+npole))
            call diag_scalapack(hd, ev, x)
            if (hd%squared) call from_squared(ev, x, hd%c0)
            if (ionode) call write_energies(ev, eref)
            if (write_vectors) call write_columns_of_states(x, .false.)
            call block_range(n+npole, rank, c0, c1)
            if (spectra) then
               if (oscillator == 'legacy') call bee_error('run_casida', &
                  'oscillator = ''legacy'' needs solver = ''lapack''')
               allocate(osc(n+npole))
               osc = 0.0_dp
               if (c1 >= c0) osc(c0:c1) = strengths(x(1:n, 1:c1-c0+1), wp, c0, c1)
               call para_sum(osc)
               if (ionode) call write_spectra(hartree_ev*ev, osc)
            end if
            if (write_epsilon) then
               allocate(f(3, n+npole))
               f = 0.0_dp
               if (c1 >= c0) then
                  t = matmul(d, x(1:n, 1:c1-c0+1))
                  f(:, c0:c1) = abs(t)**2
               end if
               call para_sum(f)
               if (ionode) then
                  call eps_file('epsilon_0', vol, ev, f)
                  call eps_file('epsilon_ip_0', vol, e, abs(d)**2)
               end if
            end if
         end if
         if (write_epsilon .and. ionode) write(stdout,'(a,f14.4,a)') &
            ' written epsilon_0 and epsilon_ip_0 (cell volume', vol, ' bohr^3)'
      end subroutine solve_parallel

      !> omega = sqrt(eigenvalue) and Y = sqrt(E/omega) F for the states of xs,
      !> the first of which is the state i0.
      subroutine from_squared(ev, xs, i0)
         real(dp),    intent(inout) :: ev(:)
         complex(dp), intent(inout) :: xs(:,:)
         integer,     intent(in)    :: i0
         integer :: j
         ev = energy(hd, ev)
         call check_stable(ev)
         do j = 1, min(size(xs, 2), size(ev) - i0 + 1)
            xs(:,j) = sqrt(e/ev(i0+j-1))*xs(:,j)
         end do
      end subroutine from_squared

      subroutine check_stable(ev)
         real(dp), intent(in) :: ev(:)
         if (minval(ev) <= 0.0_dp) call bee_error('run_casida', 'omega^2 < 0: the kernel'// &
            ' makes the ground state unstable; use tamm_dancoff = .true.')
      end subroutine check_stable

      !> 'vectors' with the pair part of the n_states lowest states only.
      !> by_rows: xs holds the rows of this rank, else its states.
      subroutine write_columns_of_states(xs, by_rows)
         complex(dp), intent(in) :: xs(:,:)
         logical,     intent(in) :: by_rows
         complex(dp), allocatable :: full(:,:)
         integer :: ns, r0, r1, j
         ns = min(max(1, n_states), n + npole)
         call block_range(n+npole, rank, r0, r1)
         allocate(full(n+npole, ns))
         full = zero
         if (by_rows) then
            full(r0:r1, :) = xs(1:r1-r0+1, 1:ns)
         else
            do j = r0, min(r1, ns)
               full(:, j) = xs(:, j-r0+1)
            end do
         end if
         call para_sum(full)
         if (ionode) call write_eigenvectors(full)
      end subroutine write_columns_of_states

      !> d(:,p) = sqrt(w) <v|r|c>, or for pairs of momentum q the component along
      !> q, i <v k|exp(-iq.r)|c k+q>/|q|, in d(1,p)
      subroutine pair_dipoles(d)
         complex(dp), intent(out) :: d(:,:)
         if (allocated(rhoq)) then
            d = zero
            d(1,:) = sqrt(wp)*zi*rhoq/q(4)
         else
            call read_pair_dipoles(pk, pv, pc, nbh, wp, d)
         end if
      end subroutine pair_dipoles

      !> epsilon from all states of LAPACK (rank 0)
      subroutine write_eps_states()
         complex(dp), allocatable :: d(:,:), t(:,:)
         allocate(d(3, n))
         call pair_dipoles(d)
         t = matmul(d, x(1:n,:))
         call eps_file('epsilon_0', vol, ev, abs(t)**2)
         call eps_file('epsilon_ip_0', vol, e, abs(d)**2)
         write(stdout,'(a,f14.4,a)') ' written epsilon_0 and epsilon_ip_0 '// &
            '(cell volume', vol, ' bohr^3)'
      end subroutine write_eps_states
   end subroutine run_casida

   !> Eq0: state, energy (eV) relative to E(k_ref)
   subroutine write_energies(ev, eref, evi, with_im)
      real(dp),           intent(in) :: ev(:), eref
      real(dp), optional, intent(in) :: evi(:)
      logical,  optional, intent(in) :: with_im
      logical :: im
      integer :: u, i
      im = .false.
      if (present(with_im)) im = with_im
      u = open_new('Eq0')
      do i = 1, size(ev)
         if (im) then
            write(u,'(i8,2es26.15e3)') i, hartree_ev*(ev(i) - eref), hartree_ev*evi(i)
         else
            write(u,'(i8,es26.15e3)') i, hartree_ev*(ev(i) - eref)
         end if
      end do
      close(u)
      write(stdout,'(a)') ' lowest states (eV, relative to E(k_ref)):'
      do i = 1, min(size(ev), 10)
         write(stdout,'(i8,f16.8)') i, hartree_ev*(ev(i) - eref)
      end do
      flush(stdout)
   end subroutine write_energies

   !> pole_file (kernel run, kernels = '... poles'): a comment, "npole np",
   !> npole lines "n wbar_n" (Hartree), np x npole lines "p n (re,im)" = g(p,n)
   subroutine read_poles(n, wbar, gp)
      integer,                  intent(in)  :: n
      real(dp),    allocatable, intent(out) :: wbar(:)
      complex(dp), allocatable, intent(out) :: gp(:,:)
      integer :: u, ios, npole, nph, i, j, p, jn
      complex(dp) :: z
      u = open_old(pole_file)
      read(u, *, iostat=ios)
      read(u, *, iostat=ios) npole, nph
      if (ios /= 0 .or. npole < 1) call bee_error('read_poles', 'cannot read the'// &
         ' header of '//trim(pole_file))
      if (nph /= n) call bee_error('read_poles', trim(pole_file)// &
         ' was written for another number of pairs')
      allocate(wbar(npole), gp(n, npole))
      do i = 1, npole
         read(u, *, iostat=ios) j, wbar(i)
         if (ios /= 0 .or. j /= i) call bee_error('read_poles', 'bad pole list in '// &
                                                  trim(pole_file))
      end do
      do i = 1, n*npole
         read(u, *, iostat=ios) p, jn, z
         if (ios /= 0 .or. p < 1 .or. p > n .or. jn < 1 .or. jn > npole) &
            call bee_error('read_poles', trim(pole_file)//' is incomplete')
         gp(p, jn) = z
      end do
      close(u)
   end subroutine read_poles

   subroutine add_diagonal(h, e)
      complex(dp), intent(inout) :: h(:,:)
      real(dp),    intent(in)    :: e(:)
      integer :: i
      do i = 1, size(e)
         h(i,i) = h(i,i) + e(i)
      end do
   end subroutine add_diagonal

   !> LAPACK ZHEEV (upper triangle), eigenvalues ascending.
   subroutine diag_hermitian(h, ev)
      complex(dp), intent(inout) :: h(:,:)
      real(dp),    intent(out)   :: ev(:)
      complex(dp), allocatable :: work(:)
      real(dp),    allocatable :: rwork(:)
      complex(dp) :: wq(1)
      integer :: n, lwork, info
      character(len=12) :: cinfo
      n = size(h,1)
      allocate(rwork(max(1, 3*n-2)))
      call zheev('V', 'U', n, h, n, ev, wq, -1, rwork, info)
      lwork = max(2*n-1, int(real(wq(1))))
      allocate(work(lwork))
      call zheev('V', 'U', n, h, n, ev, work, lwork, rwork, info)
      if (info /= 0) then
         write(cinfo,'(i12)') info
         call bee_error('diag_hermitian', 'ZHEEV failed, info = '//adjustl(cinfo))
      end if
   end subroutine diag_hermitian

   !> LAPACK ZGEEV (right eigenvectors), sorted by the real part.
   subroutine diag_general(h, evr, evi, vr)
      complex(dp), intent(inout) :: h(:,:)
      real(dp),    intent(out)   :: evr(:), evi(:)
      complex(dp), intent(out)   :: vr(:,:)
      complex(dp), allocatable :: work(:), w(:), vtmp(:,:)
      real(dp),    allocatable :: rwork(:)
      complex(dp) :: wq(1), vl(1,1)
      integer, allocatable :: idx(:)
      integer :: n, lwork, info, i, j, t
      character(len=12) :: cinfo
      n = size(h,1)
      allocate(rwork(2*n), w(n), vtmp(n,n), idx(n))
      call zgeev('N', 'V', n, h, n, w, vl, 1, vtmp, n, wq, -1, rwork, info)
      lwork = max(2*n, int(real(wq(1))))
      allocate(work(lwork))
      call zgeev('N', 'V', n, h, n, w, vl, 1, vtmp, n, work, lwork, rwork, info)
      if (info /= 0) then
         write(cinfo,'(i12)') info
         call bee_error('diag_general', 'ZGEEV failed, info = '//adjustl(cinfo))
      end if
      idx = [(i, i = 1, n)]
      do i = 2, n                      ! insertion sort on Re(w)
         t = idx(i); j = i - 1
         do while (j >= 1)
            if (real(w(idx(j))) <= real(w(t))) exit
            idx(j+1) = idx(j); j = j - 1
         end do
         idx(j+1) = t
      end do
      evr = real(w(idx)); evi = aimag(w(idx)); vr = vtmp(:, idx)
   end subroutine diag_general

   !> Read pair_file (written by the kernel run): the pairs (k, v, c), the
   !> index of the pair (k_ref, iv, ic), nbnd_file and the cell volume.
   !> pkc: k-point of the electron (k, or k+q for pairs of momentum q); rhoq =
   !> <v k|exp(-iq.r)|c k+q> (allocated for q /= 0 only).
   subroutine read_pairs(with_trion, pk, pv, pc, pkc, rhoq, q, pref, nbh, vol)
      logical,              intent(in)  :: with_trion
      integer, allocatable, intent(out) :: pk(:), pv(:), pc(:), pkc(:)
      complex(dp), allocatable, intent(out) :: rhoq(:)
      real(dp),             intent(out) :: q(4)      !< crystal; |q| in bohr^-1
      integer,              intent(out) :: pref, nbh
      real(dp),             intent(out) :: vol
      character(len=16)  :: ptype
      character(len=512) :: line
      integer :: u, ios, np, nkh, nvh, nch, ivh, ich, p, i
      u = open_old(pair_file)
      read(u, *, iostat=ios)
      read(u, '(a)', iostat=ios) line
      if (ios == 0) read(line, *, iostat=ios) np, nkh, nvh, nch, ivh, ich, nbh, vol, ptype
      if (ios /= 0) call bee_error('read_pairs', 'cannot read the header of '// &
                                   trim(pair_file))
      if (nkh /= nk) call bee_error('read_pairs', trim(pair_file)// &
                                    ' was written for another nk')
      if (with_trion .neqv. (trim(ptype) == 'trion')) call bee_error('read_pairs', &
         trim(pair_file)//' holds '//trim(ptype)//' pairs: run the kernel'// &
         ' step with the pair_type of this calculation')
      allocate(pk(np), pv(np), pc(np), pkc(np))
      read(line, *, iostat=i) np, nkh, nvh, nch, ivh, ich, nbh, vol, ptype, q
      if (i /= 0) q = 0.0_dp
      if (any(q /= 0.0_dp)) allocate(rhoq(np))
      do i = 1, np
         if (allocated(rhoq)) then
            read(u, *, iostat=ios) p, pk(i), pv(i), pc(i), pkc(i), rhoq(i)
         else
            read(u, *, iostat=ios) p, pk(i), pv(i), pc(i)
            pkc(i) = pk(i)
         end if
         if (ios /= 0 .or. p /= i) call bee_error('read_pairs', &
            'bad pair list in '//trim(pair_file))
      end do
      close(u)
      pref = 0
      do i = 1, np
         if (pk(i) == ik_ref .and. pv(i) == ivh .and. pc(i) == ich) pref = i
      end do
      if (pref == 0) call bee_error('read_pairs', 'the pair (ik_ref, iv, ic)'// &
                                    ' is not in '//trim(pair_file))
   end subroutine read_pairs

   !> eb(band, k) (eV) from band_energy_file, one line per k-point.
   subroutine read_band_energies(eb)
      real(dp), allocatable, intent(out) :: eb(:,:)
      character(len=10000) :: line
      real(dp) :: x
      integer  :: u, ios, nb, ik, i
      u = open_old(band_energy_file)
      read(u, '(a)', iostat=ios) line
      nb = 0
      do                                    ! count the numbers on line 1
         read(line, *, iostat=ios) (x, i = 1, nb + 1)
         if (ios /= 0) exit
         nb = nb + 1
         if (nb > 2000) exit
      end do
      rewind(u)
      allocate(eb(nb, nk))
      do ik = 1, nk
         read(u, *, iostat=ios) eb(:,ik)
         if (ios /= 0) call bee_error('read_band_energies', trim(band_energy_file)// &
                                      ' has fewer than nk lines')
      end do
      close(u)
   end subroutine read_band_energies

   !> E(p) in Hartree from band_energy_file (eV, one line per k-point,
   !> all bands): eps_c - eps_v + scissor (exciton) or eps_c + scissor
   !> (trion; the hole is the fixed state (iv, k_ref)).
   subroutine pair_energies(with_trion, pk, pv, pc, pkc, e)
      logical,  intent(in)  :: with_trion
      integer,  intent(in)  :: pk(:), pv(:), pc(:), pkc(:)
      real(dp), intent(out) :: e(:)
      real(dp), allocatable :: eb(:,:)
      integer :: i
      call read_band_energies(eb)
      if (size(eb, 1) < maxval(pc)) call bee_error('pair_energies', trim(band_energy_file)// &
         ' has fewer bands than the pairs need')
      do i = 1, size(pk)
         if (with_trion) then
            e(i) = eb(pc(i), pk(i)) + scissor
         else
            e(i) = eb(pc(i), pkc(i)) - eb(pv(i), pk(i)) + scissor
         end if
      end do
      e = e/hartree_ev
   end subroutine pair_energies

   !> d(:,p) = sqrt(w(p)) <v k|r|c k> of every pair; dipole_file: for k, n,
   !> m, j one "(re,im)" line.
   subroutine read_pair_dipoles(pk, pv, pc, nbh, wp, d)
      integer,     intent(in)  :: pk(:), pv(:), pc(:), nbh
      real(dp),    intent(in)  :: wp(:)
      complex(dp), intent(out) :: d(:,:)
      complex(dp), allocatable :: dk(:,:,:)
      complex(dp) :: z
      integer :: u, ios, ik, n1b, m1b, j, p, n
      n = size(pk)
      allocate(dk(3, nbh, nbh))
      u = open_old(dipole_file)
      p = 1
      do ik = 1, nk
         do n1b = 1, nbh
            do m1b = 1, nbh
               do j = 1, 3
                  read(u, *, iostat=ios) z
                  if (ios /= 0) call bee_error('read_pair_dipoles', trim(dipole_file)// &
                     ' is shorter than nk x nbnd_file^2 x 3 lines')
                  dk(j, m1b, n1b) = z
               end do
            end do
         end do
         do while (p <= n)
            if (pk(p) /= ik) exit
            d(:,p) = sqrt(wp(p))*dk(:, pc(p), pv(p))
            p = p + 1
         end do
      end do
      close(u)
      if (p <= n) call bee_error('read_pair_dipoles', 'pairs of '//trim(pair_file)// &
                                 ' are not in k order')
   end subroutine read_pair_dipoles

   !> epsilon from the energies es and the strengths fs(3,:) of all states
   !> (formula at the top of this module).
   subroutine eps_file(fname, vol, es, fs)
      character(len=*), intent(in) :: fname
      real(dp),         intent(in) :: vol, es(:), fs(:,:)
      real(dp), allocatable :: im(:,:), re(:,:)
      real(dp) :: w, dl, a, b
      integer  :: i, s, jj
      allocate(im(3, n_omega), re(3, n_omega))
      im = 0.0_dp; re = 0.0_dp
      dl = broadening/hartree_ev
      do i = 1, n_omega
         w = (omega_min + omega_step*(i - 1))/hartree_ev
         do s = 1, size(es)
            a = es(s) - w; b = es(s) + w
            do jj = 1, 3
               im(jj,i) = im(jj,i) + fs(jj,s)*(dl/(a**2 + dl**2) - dl/(b**2 + dl**2))
               re(jj,i) = re(jj,i) + fs(jj,s)*(a/(a**2 + dl**2) + b/(b**2 + dl**2))
            end do
         end do
      end do
      call eps_table(fname, vol, im, re)
   end subroutine eps_file

   !> epsilon_0, epsilon_ip_0: omega (eV), Im eps_x, Im eps_y, Im eps_z,
   !> Re eps_x, Re eps_y, Re eps_z; im and re without the factor 4 pi/V.
   subroutine eps_table(fname, vol, im, re)
      character(len=*), intent(in) :: fname
      real(dp),         intent(in) :: vol, im(:,:), re(:,:)
      integer :: uo, i
      uo = open_new(fname)
      write(uo,'(a)') '# omega (eV)   Im eps_x   Im eps_y   Im eps_z'// &
                      '   Re eps_x   Re eps_y   Re eps_z'
      do i = 1, n_omega
         write(uo,'(7es18.8e3)') omega_min + omega_step*(i - 1), (4.0_dp*pi/vol)*im(:,i), &
                                 1.0_dp + (4.0_dp*pi/vol)*re(:,i)
      end do
      close(uo)
   end subroutine eps_table

   !> 'vectors': lines "k lambda (re,im)" = X(k, lambda), the amplitude of
   !> pair k in state lambda, normalised as sum_k |X(k,lambda)|^2 = 1.
   subroutine write_eigenvectors(a)
      complex(dp), intent(in) :: a(:,:)
      integer :: u, i, j
      u = open_new('vectors')
      do i = 1, size(a,1)
         do j = 1, size(a,2)
            write(u,'(2i8,1x,"(",es24.15e3,",",es24.15e3,")")') &
                 i, j, real(a(i,j)), aimag(a(i,j))
         end do
      end do
      close(u)
   end subroutine write_eigenvectors

   !> d_l ('oscillator') of the states l0..l1 in the columns of x.
   function strengths(x, wk, l0, l1) result(d)
      complex(dp), intent(in) :: x(:,:)
      real(dp),    intent(in) :: wk(:)
      integer,     intent(in) :: l0, l1
      real(dp) :: d(l0:l1)
      integer  :: l, c
      do l = l0, l1
         c = l - l0 + 1
         select case (oscillator)
         case ('legacy')       ! original BEE: row l of the eigenvector matrix
            d(l) = sum(abs(x(l,:))**2*wk)
         case ('weighted')
            d(l) = sum(abs(x(:,c))**2*wk)
         case ('coherent')
            d(l) = abs(sum(sqrt(wk)*x(:,c)))**2/sum(wk)
         case default
            d(l) = 1.0_dp
         end select
      end do
   end function strengths

   !> Model absorption and emission spectra (eV):
   !>   A(w) = sum_l d_l L(w - E_l)
   !>   P(w) = emission_scale * 4 pi |w^4 A(w) / (exp((w - E_1)/T) - 1)|
   !> (P = 0 below E_1). d_l: see strengths; L: 'lineshape'.
   subroutine write_spectra(ev, d)
      real(dp), intent(in) :: ev(:), d(:)
      real(dp) :: omega, ax, bx, arg
      integer  :: i, ua, ue
      ua = open_new('absorption_0')
      ue = open_new('emission_0')
      do i = 0, n_omega - 1
         omega = omega_min + omega_step*i
         if (lineshape == 'legacy') then
            ax = sum(d/((omega - ev)**2 + gamma2))
         else
            ax = sum(d*(broadening/pi)/((omega - ev)**2 + broadening**2))
         end if
         write(ua,'(2es20.10e3)') omega, ax
         bx  = 0.0_dp
         arg = (omega - ev(1))/temperature_em
         if (omega > ev(1) .and. arg < 700.0_dp) &
            bx = 4.0_dp*pi*abs(omega**4*ax/(exp(arg) - 1.0_dp))
         write(ue,'(2es20.10e3)') omega, emission_scale*bx
      end do
      close(ue); close(ua)
   end subroutine write_spectra

end module bee_casida
