!> calculation = 'tddft' and 'qed_tddft'  (dynamics)
!>
!> Real-time TDDFT for the band density matrix rho_k(l,m) in a window of
!> bands (band_min..band_max) driven by a laser pulse (Alam, Ud Din, Chini
!> and Turkowski, PRB 106, 235124 (2022)):
!>
!>   i d rho_k/dt = [H_k(t), rho_k] - i Gamma o (rho_k - rho_k(0))
!>                  + i F(t) e . grad_k rho_k        (overlap_file)
!>   H_k(t)       = diag(eps_k) + coupling F(t) M_k + B_k(t)
!>   B_k(lm)(t)   = sum_{p,a,b} F(klm,pab) w(p) [rho_p(t) - rho_p(0)](a,b)
!> fxc_mode = 'kernel': F is a kernel of the exciton run (LR, Slater, local,
!>     corr, fxcG, vbar, f_xc poles; keywords of &casida), see bee_interaction.
!> fxc_mode = 'adiabatic', 'memory': F = G (contact integrals, g_file) and
!>     rho_p(t) - rho_p(0) is replaced by int dt' f_xc(t - t') [...](t').
!>
!> gauge = 'length'  : F = E(t), M = D . e with D the (Hermitian) dipole
!>                     matrix (as in the PRB 106, 235124 paper)
!> gauge = 'velocity': F = A(t), M = -i (hbar^2/m) D . e with
!>                     D = <l|grad|m> (anti-Hermitian), i.e. the A.p/m term
!>                     of minimal coupling
!> gauge = 'legacy'  : F = A(t), M = i D . e with D(c,v) = conj(D(v,c)),
!>                     as in the original BEE TDDFT code (M is not Hermitian)
!> e is the field polarisation. Gamma(l,m): 1/t2 for pairs of an occupied and
!> an empty band, 1/t2_intra for the other pairs, 1/t1 for the occupations.
!> The length gauge has two parts of the position operator: D between the
!> bands and, with overlap_file, the motion within the bands (bee_intraband).
!> Units: energies in eV, times in fs on input (hbar/eV internally), field
!> in V/A, A = -int E dt in (V/A) hbar/eV; dipoles are converted from
!> dipole_unit to A (position) or 1/A (nabla, momentum), so that E.D and
!> (hbar^2/m) A.D are in eV. The legacy gauge uses the file values
!> unchanged, as the original code did.
!> Observables: conduction/valence occupations, intraband current
!> J_intra = sum_k w sum_l v_l(k) (rho_ll - rho_ll(0)), interband current
!> ('trace': dP/dt with P = sum_k w Tr'[rho D]; 'velocity': sum_k w Tr'[rho v],
!> always used in the velocity gauge, where the diamagnetic current is added;
!> 'real_part': dP/dt with P = sum_k w sum_{l/=m} 2 Re(D_lm rho_lm)), the
!> emission spectrum I(w) = |e . J(w)|^2 together with |J(w)|^2, and the
!> dielectric function (weak fields). With overlap_file the current is
!> Tr[rho v] ('velocity'): J_intra then holds all elements within the groups
!> of bands, and dP/dt alone would miss the anomalous (Berry) current.
!>
!> qed_tddft (length gauge) adds n_modes photon modes q_a(t):
!>   q_a'' = -w_a^2 q_a + photon_classical w_a lambda P(t)
!>           - photon_quantum w_a lambda int K(t - t') Q(t') dt'
!>   P(t)  = sum_k w(k) Tr[(rho_k - rho_k(0)) e.D_k],  Q = lambda sum_b w_b q_b
!>   K(t)  = -2 exp(-Gamma t) sum_k w(k) sum_{v,c} |e.D_vc|^2 sin(Delta_cv t)
!> (sum_b N_ab q_b with N_ab = w_a w_b lambda^2 K), and the photon field
!> E_ph = -Q is added to E(t) in H_k (photon_feedback). photon_memory =
!> 'adiabatic' replaces K(t) by delta(t) int_0^inf K dt.
module bee_tddft
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io,  only: open_old, open_new, to_lower
   use bee_qe,  only: read_weights
   use bee_fft, only: time_to_frequency
   use bee_interaction
   use bee_intraband
   implicit none
   private
   public :: run_tddft

   real(dp), parameter :: hbar_evfs = 0.6582119569_dp   !< hbar in eV fs
   real(dp), parameter :: hb2m = 7.619964_dp            !< hbar^2/m_e, eV A^2

   integer  :: nb, nv, kfirst, klast, nmem
   real(dp) :: dt, f_ad, evec(3), adia(3,3), volume
   logical  :: use_b, intra
   integer,     allocatable :: group(:)              ! bands that touch
   real(dp),    allocatable :: wk(:), eps(:,:), gam(:,:,:)
   complex(dp), allocatable :: vmat(:,:,:,:)         ! velocity (eV A)
   complex(dp), allocatable :: ypole(:)              ! amplitudes of the f_xc poles
   real(dp),    allocatable :: ef(:), af(:)          ! E, A on half steps
   complex(dp), allocatable :: dip(:,:,:,:)          ! D(l,m,xyz,k)
   complex(dp), allocatable :: dk(:,:,:)             ! M_k = coupling op. . e
   real(dp),    allocatable :: fld(:)                ! E or A, half steps
   complex(dp), allocatable :: rho0(:,:)
   complex(dp), allocatable :: fmem(:), hist(:,:,:,:), umem(:,:,:)
   ! qed_tddft: photon modes
   logical  :: qed
   character(len=8) :: pre                       ! output prefix
   real(dp) :: kbar, umph
   real(dp),    allocatable :: wph(:), qph(:), pph(:), kmem(:), qhist(:)
   real(dp),    allocatable :: phobs(:,:)

contains

   subroutine run_tddft(with_photons)
      logical, intent(in) :: with_photons
      real(dp), allocatable :: obs(:,:), jt(:,:)
      complex(dp), allocatable :: rho(:,:,:)
      real(dp) :: phi, trace_err, herm_err
      integer  :: iphi, n, l, m, uf, ut, us, uh, up, ue

      qed = with_photons
      pre = 'tddft_'
      if (qed) pre = 'qed_'

      nb = band_max - band_min + 1
      nv = n_occ - band_min + 1
      dt = (t_max/hbar_evfs)/real(n_time, dp)
      call para_range(1, nk, kfirst, klast)

      intra = len_trim(overlap_file) > 0
      allocate(wk(nk), eps(nb, nk), vmat(nb, nb, 3, nk), dip(nb, nb, 3, nk), group(nb))
      call read_weights(weight_file, nk, wk)
      call read_band_energies()
      eps(nv+1:nb, :) = eps(nv+1:nb, :) + scissor
      call band_groups(eps, nv, group)
      call read_dipoles()
      if (intra) then
         call intraband_setup(nb, nv, group)
         do m = 1, nb                       ! contained in the overlaps
            do l = 1, nb
               if (group(l) == group(m)) dip(l,m,:,:) = zero
            end do
         end do
      end if
      call set_velocities()
      call set_rates()
      call setup_interaction()
      call setup_field()
      allocate(fld(0:2*n_time))
      if (gauge == 'length') then
         fld = ef
      else
         fld = af
      end if
      ! cell volume (A^3) for epsilon
      volume = cell_volume
      if (volume <= 0.0_dp .and. intra) volume = overlap_volume()
      if (volume <= 0.0_dp) volume = pair_volume()
      volume = volume*bohr_ang**3
      call set_diamagnetic()

      if (qed) call setup_photons()
      allocate(rho0(nb, nb), rho(nb, nb, nk), dk(nb, nb, nk))
      allocate(obs(0:n_time, 11), jt(0:n_time, 9), ypole(npole))
      rho0 = zero
      do l = 1, nv
         rho0(l,l) = (1.0_dp, 0.0_dp)
      end do

      if (ionode) then
         write(stdout,'(a,i0,a,i0,a,i0,a,i0)') ' bands ', band_min, '..', band_max, &
            '   occupied up to ', n_occ, '   k-points ', nk
         write(stdout,'(a,es12.4,a,es12.4,a)') ' time step ', dt*hbar_evfs, &
            ' fs = ', dt, ' hbar/eV'
         write(stdout,'(a)') ' gauge '//trim(gauge)//'   dipoles '//trim(dipole_kind)// &
            '   propagator '//trim(propagator)//'   current '//trim(current)// &
            '   B term '//trim(fxc_mode)
         uf = open_new(trim(pre)//'field.dat')
         write(uf,'(a)') '#   t (fs)              E(t)                A(t)'
         do n = 0, n_time
            write(uf,'(3es20.10e3)') n*dt*hbar_evfs, ef(2*n), af(2*n)
         end do
         close(uf)
         ut = open_new(trim(pre)//'time.dat')
         us = open_new(trim(pre)//'spectrum.dat')
         uh = open_new(trim(pre)//'harmonics.dat')
         ue = 0
         if (volume > 0.0_dp .and. gauge /= 'legacy') ue = open_new(trim(pre)//'epsilon.dat')
         if (qed) up = open_new('qed_photons.dat')
         write(uh,'(a,i0,a)') '# phi (deg), then I(N w0) = |e.J|^2 for N = 1..', &
                              n_harmonics, ', then |J|^2 for N = 1..n_harmonics'
      end if

      do iphi = 0, n_phi - 1
         phi = phi_min
         if (n_phi > 1) phi = phi_min + (phi_max - phi_min)*iphi/real(n_phi - 1, dp)
         evec = cos(phi*pi/180.0_dp)*pol_e1 + sin(phi*pi/180.0_dp)*pol_e2
         evec = evec/sqrt(sum(evec**2))
         do n = 1, nk
            dk(:,:,n) = evec(1)*dip(:,:,1,n) + evec(2)*dip(:,:,2,n) &
                      + evec(3)*dip(:,:,3,n)
            if (gauge == 'velocity') dk(:,:,n) = -zi*hb2m*dk(:,:,n)
            if (gauge == 'legacy')   dk(:,:,n) = zi*dk(:,:,n)
         end do

         rho = zero
         do n = kfirst, klast
            rho(:,:,n) = rho0
         end do
         if (nmem > 0) hist = zero
         ypole = zero
         if (qed) call start_photons(phi)
         obs = 0.0_dp
         call observables(rho, obs(0,:))
         if (qed) call photon_observables(0, rho)
         do n = 0, n_time - 1
            call step(n, rho)
            call observables(rho, obs(n+1,:))
            if (qed) call photon_observables(n+1, rho)
         end do
         call para_sum(obs)
         herm_err = 0.0_dp
         do n = kfirst, klast
            herm_err = max(herm_err, maxval(abs(rho(:,:,n) - conjg(transpose(rho(:,:,n))))))
         end do
         call para_sum(herm_err)

         ! total current J = J_intra + J_inter, columns 1-3; 4-6 intra; 7-9 inter
         jt(:,4:6) = obs(:,3:5)
         if (current == 'real_part' .or. (gauge /= 'velocity' .and. &
             current /= 'velocity')) then
            do l = 1, 3
               jt(1:n_time-1, 6+l) = (obs(2:n_time, 5+l) - obs(0:n_time-2, 5+l))/(2.0_dp*dt)
               jt(0, 6+l) = (obs(1, 5+l) - obs(0, 5+l))/dt
               jt(n_time, 6+l) = (obs(n_time, 5+l) - obs(n_time-1, 5+l))/dt
            end do
         else
            jt(:,7:9) = obs(:,6:8)
         end if
         if (gauge == 'velocity') then      ! diamagnetic current of the window
            do n = 0, n_time
               jt(n,7:9) = jt(n,7:9) + coupling*af(2*n)*matmul(adia, evec)
            end do
         end if
         jt(:,1:3) = jt(:,4:6) + jt(:,7:9)

         if (ionode) then
            trace_err = maxval(abs(obs(:,1) + obs(:,2) - obs(0,1) - obs(0,2)))
            write(stdout,'(a,f8.2,a,es10.3,a,es10.3,a,es12.4)') ' phi =', phi, &
               ' deg   max |dTr rho| =', trace_err, '   max |rho - rho^H| =', &
               herm_err, '   n_c(end) =', obs(n_time,1)
            call write_time(ut, phi, obs, jt)
            call write_spectrum(us, uh, phi, evec, jt)
            if (qed) call write_photons(up, phi)
            if (ue /= 0) call write_dielectric(ue, phi, obs(:,9:11), jt)
         end if
      end do

      if (ionode) then
         close(ut); close(us); close(uh)
         write(stdout,'(a)') ' written '//trim(pre)//'field.dat '//trim(pre)// &
            'time.dat '//trim(pre)//'spectrum.dat '//trim(pre)//'harmonics.dat'
         if (ue /= 0) then
            close(ue)
            write(stdout,'(a)') ' written '//trim(pre)//'epsilon.dat (weak fields only)'
         end if
         if (qed) then
            close(up)
            write(stdout,'(a)') ' written qed_photons.dat'
         end if
      end if
   end subroutine run_tddft

   ! =================================================== time propagation

   !> One step t_n -> t_n + dt for the local k-points.
   subroutine step(n, rho)
      integer,     intent(in)    :: n
      complex(dp), intent(inout) :: rho(:,:,:)
      complex(dp), allocatable :: k1(:,:,:), k2(:,:,:), k3(:,:,:), k4(:,:,:)
      complex(dp), dimension(npole) :: y1, y2, y3, y4
      allocate(k1, k2, k3, k4, mold=rho)
      if (nmem > 0) call memory_update(n, rho)
      if (qed) then
         call step_qed(n, rho, k1, k2, k3, k4)
         return
      end if
      select case (propagator)
      case ('heun')
         call deriv(2*n,   rho,         ypole,         k1, y1)
         call deriv(2*n+2, rho + dt*k1, ypole + dt*y1, k2, y2)
         rho = rho + 0.5_dp*dt*(k1 + k2)
         ypole = ypole + 0.5_dp*dt*(y1 + y2)
      case default
         call deriv(2*n,   rho,                ypole,                k1, y1)
         call deriv(2*n+1, rho + 0.5_dp*dt*k1, ypole + 0.5_dp*dt*y1, k2, y2)
         call deriv(2*n+1, rho + 0.5_dp*dt*k2, ypole + 0.5_dp*dt*y2, k3, y3)
         call deriv(2*n+2, rho + dt*k3,        ypole + dt*y3,        k4, y4)
         rho = rho + (dt/6.0_dp)*(k1 + 2.0_dp*k2 + 2.0_dp*k3 + k4)
         ypole = ypole + (dt/6.0_dp)*(y1 + 2.0_dp*y2 + 2.0_dp*y3 + y4)
      end select
   end subroutine step

   !> drho/dt = -i [H(t), rho] + E . grad_k rho - Gamma o (rho - rho0) at
   !> half-step index j, and dy/dt of the f_xc poles; eph is an extra field
   !> (photon field of qed_tddft) added to F(t).
   subroutine deriv(j, rho, y, drho, dy, eph)
      integer,     intent(in)  :: j
      complex(dp), intent(in)  :: rho(:,:,:), y(:)
      complex(dp), intent(out) :: drho(:,:,:), dy(:)
      real(dp),    intent(in), optional :: eph
      complex(dp), allocatable :: h(:,:), b(:,:,:), rall(:,:,:)
      real(dp) :: f
      integer  :: k, l
      f = coupling*fld(j)
      if (present(eph)) f = f + eph
      dy = zero
      if (use_b) then
         allocate(b(nb,nb,nk))
         call b_term(rho, y, b, dy)
         if (npole > 0) dy = -zi*(pole_e*y + dy) - (hbar_evfs/t2)*y
      end if
      if (intra) then                       ! neighbours in k of all ranks
         allocate(rall(nb,nb,nk))
         rall = zero
         rall(:,:,kfirst:klast) = rho(:,:,kfirst:klast)
         call para_sum_raw(rall, size(rall))
      end if
      allocate(h(nb,nb))
      drho = zero
      do k = kfirst, klast
         h = f*dk(:,:,k)
         do l = 1, nb
            h(l,l) = h(l,l) + eps(l,k)
         end do
         if (use_b) h = h + b(:,:,k)
         drho(:,:,k) = -zi*(matmul(h, rho(:,:,k)) - matmul(rho(:,:,k), h)) &
                       - gam(:,:,k)*(rho(:,:,k) - rho0)
         if (intra) call intraband_term(k, f*evec, rall, drho(:,:,k))
      end do
   end subroutine deriv

   !> B = sum F w U with U_p = f_ad (rho_p - rho0) (+ the memory part frozen
   !> during the step); src: driving term of the f_xc poles.
   subroutine b_term(rho, y, b, src)
      complex(dp), intent(in)  :: rho(:,:,:), y(:)
      complex(dp), intent(out) :: b(:,:,:), src(:)
      complex(dp), allocatable :: u(:,:,:)
      integer :: p
      allocate(u(nb,nb,nk))
      u = zero
      do p = kfirst, klast
         u(:,:,p) = f_ad*(rho(:,:,p) - rho0)
         if (nmem > 0) u(:,:,p) = u(:,:,p) + umem(:,:,p)
      end do
      call para_sum_raw(u, size(u))
      call interaction_apply(wk, u, b, y, src)
   end subroutine b_term

   !> Memory part of U at t_n (trapezoid, frozen during the step):
   !>   U_mem(t_n) = dt sum_{j=0}^{n_memory-1} c_j f(t_j) drho(t_n - t_j)
   subroutine memory_update(n, rho)
      integer,     intent(in) :: n
      complex(dp), intent(in) :: rho(:,:,:)
      integer :: j, slot, p
      do p = kfirst, klast
         hist(:,:,p, mod(n, nmem)) = rho(:,:,p) - rho0
      end do
      umem = zero
      do j = 0, min(n, nmem - 1)
         slot = mod(n - j, nmem)
         if (j == 0) then
            umem = umem + 0.5_dp*dt*fmem(j)*hist(:,:,:,slot)
         else
            umem = umem + dt*fmem(j)*hist(:,:,:,slot)
         end if
      end do
   end subroutine memory_update

   !> Observables of the local k-points at one time: 1 n_c, 2 n_v, 3-5 J_intra
   !> (diagonal; with overlap_file all elements within the groups of bands),
   !> 6-8 the other elements of J ('velocity', velocity gauge) or P, 9-11 P.
   subroutine observables(rho, o)
      complex(dp), intent(in)  :: rho(:,:,:)
      real(dp),    intent(out) :: o(:)
      complex(dp) :: r
      integer :: k, l, m, c
      logical :: inner
      o = 0.0_dp
      do k = kfirst, klast
         do l = 1, nb
            if (l <= nv) then
               o(2) = o(2) + wk(k)*real(rho(l,l,k))
            else
               o(1) = o(1) + wk(k)*real(rho(l,l,k))
            end if
         end do
         do m = 1, nb
            do l = 1, nb
               r = wk(k)*(rho(m,l,k) - rho0(m,l))
               inner = l == m .or. (intra .and. group(l) == group(m))
               do c = 1, 3
                  if (inner) o(2+c) = o(2+c) + real(r*vmat(l,m,c,k))
                  if (l == m) cycle
                  o(8+c) = o(8+c) + real(r*dip(l,m,c,k))
                  if (current == 'real_part' .or. gauge == 'legacy') then
                     o(5+c) = o(5+c) + wk(k)*2.0_dp*real(dip(l,m,c,k)*rho(l,m,k))
                  else if (current == 'velocity' .or. gauge == 'velocity') then
                     if (.not. inner) o(5+c) = o(5+c) + real(r*vmat(l,m,c,k))
                  else
                     o(5+c) = o(5+c) + real(r*dip(l,m,c,k))
                  end if
               end do
            end do
         end do
      end do
   end subroutine observables

   !> Velocity gauge: J_dia = adia . A(t), with the f-sum of the bands of the
   !> window in place of n_e hbar^2/m, so that a constant A gives no current:
   !>   adia_ij = sum_k w sum_vc 2 Re(v_vc^i v_cv^j)/(eps_c - eps_v).
   subroutine set_diamagnetic()
      integer :: k, v, c, i
      adia = 0.0_dp
      if (gauge /= 'velocity') return
      do k = 1, nk
         do v = 1, nv
            do c = nv + 1, nb
               do i = 1, 3
                  adia(:,i) = adia(:,i) + wk(k)*2.0_dp*real(vmat(v,c,:,k)*vmat(c,v,i,k)) &
                                          /(eps(c,k) - eps(v,k))
               end do
            end do
         end do
      end do
   end subroutine set_diamagnetic

   !> Dielectric function along the polarisation e from the response to the
   !> pulse: eps(w) = 1 - 4 pi 14.3996 e.P(w)/(V E(w)) (V in A^3, P in e A per
   !> cell, E in V/A), on the grid omega_min + j omega_step (&casida) where the
   !> pulse has weight. Valid for a weak field, and if the response has died
   !> out at t_max (t2 << t_max). In the velocity gauge P(w) = i J(w)/w; there
   !> the dephasing also acts on the part of rho that follows A(t), which adds
   !> to Im eps at small w (use the length gauge for spectra).
   subroutine write_dielectric(u, phi, p, jt)
      integer,  intent(in) :: u
      real(dp), intent(in) :: phi, p(0:,:), jt(0:,:)
      real(dp), allocatable :: pe(:)
      complex(dp) :: ew, pw, z, dz
      complex(dp), allocatable :: ez(:), pz(:)
      real(dp) :: w, emax
      integer  :: j, n
      allocate(pe(0:n_time), ez(n_omega), pz(n_omega))
      if (gauge == 'velocity') then
         do n = 0, n_time
            pe(n) = dot_product(jt(n,1:3), evec)
         end do
      else
         do n = 0, n_time
            pe(n) = dot_product(p(n,:), evec)
         end do
      end if
      !$omp parallel do private(w, z, dz, ew, pw, n)
      do j = 1, n_omega
         w = omega_min + (j-1)*omega_step
         z = (1.0_dp, 0.0_dp); dz = exp(zi*w*dt)
         ew = zero; pw = zero
         do n = 0, n_time
            ew = ew + z*ef(2*n)
            pw = pw + z*pe(n)
            z = z*dz
         end do
         if (gauge == 'velocity') pw = zi*pw/max(w, 1.0e-6_dp)      ! P = i J/w
         ez(j) = ew; pz(j) = pw
      end do
      emax = maxval(abs(ez))
      write(u,'(a,f10.4,a)') '# phi = ', phi, ' deg: dielectric function along the'// &
         ' polarisation (weak field)'
      write(u,'(a)') '#   w (eV)     Im eps        Re eps        |E(w)|/max'
      do j = 1, n_omega
         if (abs(ez(j)) < 1.0e-3_dp*emax) cycle
         z = 1.0_dp - 4.0_dp*pi*(hartree_ev*bohr_ang)*pz(j)/(coupling*volume*ez(j))
         write(u,'(f12.5,2es16.7e3,f10.5)') omega_min + (j-1)*omega_step, aimag(z), &
            real(z), abs(ez(j))/emax
      end do
      write(u,'(a)')
      write(u,'(a)')
   end subroutine write_dielectric

   ! ============================================== photons (qed_tddft)

   !> Mode energies (centres of n_modes equal intervals) and storage.
   subroutine setup_photons()
      integer :: a
      real(dp) :: dw
      allocate(wph(n_modes), qph(n_modes), pph(n_modes), &
               kmem(0:n_time), qhist(0:n_time), phobs(0:n_time, 5))
      dw = (omega_mode_max - omega_mode_min)/real(n_modes, dp)
      do a = 1, n_modes
         wph(a) = omega_mode_min + (a - 0.5_dp)*dw
      end do
      if (ionode) then
         write(stdout,'(a,i0,a,es12.4,a)') ' photons: ', n_modes, &
            ' modes, lambda =', photon_lambda, ' eV^(1/2)/A'
         write(stdout,'(a,1000f10.4)') ' mode energies (eV):', wph
         write(stdout,'(a,es10.3,a,es10.3,a,l1)') ' photon_classical =', &
            photon_classical, '   photon_quantum =', photon_quantum, &
            '   photon_feedback = ', photon_feedback
         write(stdout,'(a)') ' photon_memory = '//trim(photon_memory)
      end if
   end subroutine setup_photons

   !> Vacuum start q = dq/dt = 0, and the kernel K(t) for this polarisation:
   !>   K(t) = -2 exp(-Gamma t) sum_k w(k) sum_{v,c} |e.D_vc(k)|^2
   !>          sin((e_c - e_v) t),
   !>   kbar = int_0^inf K dt = -2 sum w |e.D_vc|^2 Delta/(Delta^2 + Gamma^2).
   subroutine start_photons(phi)
      real(dp), intent(in) :: phi
      real(dp) :: gam, de, amp
      complex(dp) :: z, zs
      integer :: k, v, c, j
      qph = 0.0_dp; pph = 0.0_dp; qhist = 0.0_dp; umph = 0.0_dp
      phobs = 0.0_dp
      gam = hbar_evfs/t2
      kmem = 0.0_dp; kbar = 0.0_dp
      do k = kfirst, klast
         do v = 1, nv
            do c = nv + 1, nb
               amp = wk(k)*abs(dk(v,c,k))**2
               if (amp == 0.0_dp) cycle
               de = eps(c,k) - eps(v,k)
               kbar = kbar - 2.0_dp*amp*de/(de**2 + gam**2)
               if (photon_memory /= 'memory') cycle
               zs = exp(cmplx(-gam*dt, de*dt, dp))
               z = (1.0_dp, 0.0_dp)
               do j = 0, n_time
                  kmem(j) = kmem(j) - 2.0_dp*amp*aimag(z)
                  z = z*zs
               end do
            end do
         end do
      end do
      call para_sum(kbar)
      if (photon_memory == 'memory') call para_sum(kmem)
      if (ionode) then
         write(stdout,'(a,f8.2,a,es14.6,a)') ' phi =', phi, &
            ' deg   int K dt =', kbar, ' eV A^2'
         ! diag(w_a^2) + c lambda^2 kbar w w^T has a negative eigenvalue
         ! (a mode that grows exponentially) when 1 + c lambda^2 kbar n < 0
         if (photon_memory /= 'none' .and. 1.0_dp + photon_quantum* &
             photon_lambda**2*kbar*n_modes <= 0.0_dp) write(stdout,'(a)') &
            ' WARNING: photon_quantum*photon_lambda^2*int K dt*n_modes < -1:'// &
            ' the photon modes are unstable (reduce photon_lambda)'
      end if
   end subroutine start_photons

   !> P(t) = sum_k w(k) Tr[(rho_k - rho_k(0)) e.D_k] (e A), all ranks.
   real(dp) function polarisation(rho) result(pol)
      complex(dp), intent(in) :: rho(:,:,:)
      integer :: k
      pol = 0.0_dp
      do k = kfirst, klast
         pol = pol + wk(k)*real(sum(transpose(rho(:,:,k) - rho0)*dk(:,:,k)))
      end do
      call para_sum(pol)
   end function polarisation

      !> Right-hand side of the coupled electron-photon equations.
   subroutine qed_rates(j, rho, q, p, drho, dq, dpq)
      integer,     intent(in)  :: j
      complex(dp), intent(in)  :: rho(:,:,:)
      real(dp),    intent(in)  :: q(:), p(:)
      complex(dp), intent(out) :: drho(:,:,:)
      real(dp),    intent(out) :: dq(:), dpq(:)
      real(dp) :: qq, eph, pol
      complex(dp) :: dy(npole)
      qq = photon_lambda*sum(wph*q)
      eph = 0.0_dp
      if (photon_feedback) eph = -qq
      call deriv(j, rho, ypole, drho, dy, eph)         ! no f_xc poles here
      pol = polarisation(rho)
      dq = p
      dpq = -wph**2*q + photon_classical*photon_lambda*wph*pol
      select case (photon_memory)
      case ('adiabatic')
         dpq = dpq - photon_quantum*photon_lambda*wph*kbar*qq
      case ('memory')
         dpq = dpq - photon_quantum*photon_lambda*wph*umph
      end select
   end subroutine qed_rates

   !> One step of the coupled system (same scheme as for rho alone).
   subroutine step_qed(n, rho, k1, k2, k3, k4)
      integer,     intent(in)    :: n
      complex(dp), intent(inout) :: rho(:,:,:)
      complex(dp), intent(inout) :: k1(:,:,:), k2(:,:,:), k3(:,:,:), k4(:,:,:)
      real(dp), dimension(n_modes) :: a1, a2, a3, a4, b1, b2, b3, b4
      integer :: j
      ! memory integral int_0^t K(t - t') Q(t') dt' (trapezoid; K(0) = 0),
      ! kept fixed during the step
      qhist(n) = photon_lambda*sum(wph*qph)
      if (photon_memory == 'memory') then
         umph = 0.0_dp
         do j = 0, n - 1
            umph = umph + kmem(n - j)*qhist(j)
         end do
         umph = dt*(umph - 0.5_dp*kmem(n)*qhist(0))
      end if
      select case (propagator)
      case ('heun')
         call qed_rates(2*n,   rho,         qph,         pph,         k1, a1, b1)
         call qed_rates(2*n+2, rho + dt*k1, qph + dt*a1, pph + dt*b1, k2, a2, b2)
         rho = rho + 0.5_dp*dt*(k1 + k2)
         qph = qph + 0.5_dp*dt*(a1 + a2)
         pph = pph + 0.5_dp*dt*(b1 + b2)
      case default
         call qed_rates(2*n,   rho, qph, pph, k1, a1, b1)
         call qed_rates(2*n+1, rho + 0.5_dp*dt*k1, qph + 0.5_dp*dt*a1, &
                        pph + 0.5_dp*dt*b1, k2, a2, b2)
         call qed_rates(2*n+1, rho + 0.5_dp*dt*k2, qph + 0.5_dp*dt*a2, &
                        pph + 0.5_dp*dt*b2, k3, a3, b3)
         call qed_rates(2*n+2, rho + dt*k3, qph + dt*a3, pph + dt*b3, k4, a4, b4)
         rho = rho + (dt/6.0_dp)*(k1 + 2.0_dp*k2 + 2.0_dp*k3 + k4)
         qph = qph + (dt/6.0_dp)*(a1 + 2.0_dp*a2 + 2.0_dp*a3 + a4)
         pph = pph + (dt/6.0_dp)*(b1 + 2.0_dp*b2 + 2.0_dp*b3 + b4)
      end select
   end subroutine step_qed

   !> Photon quantities at time step n: E_ph, P, sum q^2, energy, number.
   subroutine photon_observables(n, rho)
      integer,     intent(in) :: n
      complex(dp), intent(in) :: rho(:,:,:)
      real(dp) :: en(n_modes)
      en = 0.5_dp*(pph**2 + wph**2*qph**2)
      phobs(n,1) = -photon_lambda*sum(wph*qph)
      phobs(n,2) = polarisation(rho)
      phobs(n,3) = sum(qph**2)
      phobs(n,4) = sum(en)
      phobs(n,5) = sum(en/wph)
   end subroutine photon_observables

   subroutine write_photons(u, phi)
      integer,  intent(in) :: u
      real(dp), intent(in) :: phi
      integer :: n
      write(u,'(a,f10.4,a)') '# phi = ', phi, ' deg'
      write(u,'(a)') '#  t (fs)  E_ph (V/A)  P (e A)  sum_a q_a^2'// &
                     '  E_photons (eV)  N_photons'
      do n = 0, n_time, output_every
         write(u,'(6es16.7e3)') n*dt*hbar_evfs, phobs(n,1:5)
      end do
      write(u,'(a)')
      write(u,'(a)')
   end subroutine write_photons

   ! ============================================================ output

   subroutine write_time(u, phi, obs, jt)
      integer,  intent(in) :: u
      real(dp), intent(in) :: phi, obs(0:,:), jt(0:,:)
      integer :: n
      write(u,'(a,f10.4,a)') '# phi = ', phi, ' deg'
      write(u,'(a)') '#  t (fs)  n_c  n_v  J_x  J_y  J_z  Jintra_x  Jintra_y'// &
                     '  Jintra_z  Jinter_x  Jinter_y  Jinter_z'
      do n = 0, n_time, output_every
         write(u,'(12es16.7e3)') n*dt*hbar_evfs, obs(n,1), obs(n,2), jt(n,1:9)
      end do
      write(u,'(a)')
      write(u,'(a)')
   end subroutine write_time

   !> |J(w)|^2 and |e . J(w)|^2, and their values at N w0.
   subroutine write_spectrum(us, uh, phi, evec, jt)
      integer,  intent(in) :: us, uh
      real(dp), intent(in) :: phi, evec(3), jt(0:,:)
      complex(dp), allocatable :: fx(:), fy(:), fz(:)
      real(dp), allocatable :: itot(:), ipar(:)
      real(dp) :: dw, wmax
      integer  :: j, nh, jn
      call time_to_frequency(jt(:,1), dt, fft_window, fx, dw)
      call time_to_frequency(jt(:,2), dt, fft_window, fy, dw)
      call time_to_frequency(jt(:,3), dt, fft_window, fz, dw)
      allocate(itot(0:size(fx)-1), ipar(0:size(fx)-1))
      itot = abs(fx)**2 + abs(fy)**2 + abs(fz)**2
      ipar = abs(evec(1)*fx + evec(2)*fy + evec(3)*fz)**2
      wmax = (n_harmonics + 5)*omega0
      write(us,'(a,f10.4,a)') '# phi = ', phi, ' deg'
      write(us,'(a)') '#   w/w0          w (eV)        |e.J(w)|^2        |J(w)|^2'
      do j = 0, size(fx) - 1
         if (j*dw > wmax) exit
         write(us,'(4es18.8e3)') j*dw/omega0, j*dw, ipar(j), itot(j)
      end do
      write(us,'(a)')
      write(us,'(a)')
      write(uh,'(f10.4)', advance='no') phi
      do nh = 1, n_harmonics
         jn = min(nint(nh*omega0/dw), size(fx) - 1)
         write(uh,'(es16.7e3)', advance='no') ipar(jn)
      end do
      do nh = 1, n_harmonics
         jn = min(nint(nh*omega0/dw), size(fx) - 1)
         write(uh,'(es16.7e3)', advance='no') itot(jn)
      end do
      write(uh,'(a)')
   end subroutine write_spectrum

   ! ============================================================= input

   !> E(t) and A(t) = -int_0^t E on the half-step grid t_j = j dt/2.
   subroutine setup_field()
      real(dp) :: t, x, tc, tw, env
      integer  :: j
      allocate(ef(0:2*n_time), af(0:2*n_time))
      tc = t_center/hbar_evfs
      tw = tau/hbar_evfs
      do j = 0, 2*n_time
         t = 0.5_dp*dt*j
         x = t - tc
         select case (envelope)
         case ('gaussian')
            env = exp(-(x/tw)**2)
         case ('sech2')
            env = 1.0_dp/cosh(min(abs(x/tw), 300.0_dp))**2
         case default
            env = 0.0_dp
            if (abs(x) <= tw) env = cos(0.5_dp*pi*x/tw)**2
         end select
         ef(j) = e_max*env*cos(omega0*x)
      end do
      af(0) = 0.0_dp
      do j = 1, 2*n_time
         af(j) = af(j-1) - 0.25_dp*dt*(ef(j-1) + ef(j))
      end do
   end subroutine setup_field

   !> Band energies (eV) of the window from band_energy_file.
   subroutine read_band_energies()
      real(dp), allocatable :: e(:)
      character(len=512) :: line
      integer :: u, k, ios
      allocate(e(nbnd_total))
      if (ionode) then
         u = open_old(band_energy_file)
         do k = 1, nk
            if (energy_format == 'qe') then
               do                         ! skip to the block of k-point k
                  read(u,'(a)', iostat=ios) line
                  if (ios /= 0) call bee_error('read_band_energies', &
                     'fewer than nk "bands (ev)" blocks in '//trim(band_energy_file))
                  line = to_lower(adjustl(line))
                  if (index(line, 'bands (ev)') > 0 .or. line(1:3) == 'k =') exit
               end do
            end if
            read(u, *, iostat=ios) e
            if (ios /= 0) call bee_error('read_band_energies', &
               'cannot read nbnd_total energies for a k-point in '//trim(band_energy_file))
            eps(:, k) = e(band_min:band_max)
         end do
         close(u)
      end if
      call para_bcast(eps)
   end subroutine read_band_energies

   !> Read one number, real "x" or complex "(re,im)", from a line.
   complex(dp) function read_number(line) result(z)
      character(len=*), intent(in) :: line
      real(dp) :: x
      integer  :: ios
      if (index(line, '(') > 0) then
         read(line, *, iostat=ios) z
      else
         read(line, *, iostat=ios) x
         z = cmplx(x, 0.0_dp, dp)
      end if
      if (ios /= 0) call bee_error('read_dipoles', 'bad number: '//trim(line))
   end function read_number

   !> Dipole matrix elements of the window. Only the upper triangle l < m
   !> (and l = m for dipole_elements = 'all') is taken from the file; the
   !> rest follows from the symmetry of dipole_kind:
   !>   'position': D Hermitian (length gauge)
   !>   'nabla'   : D = <l|grad|m>, anti-Hermitian (velocity gauge)
   !>   'momentum': file holds p = -i grad (Hermitian), D = i p
   !> gauge = 'legacy' always uses D(m,l) = conj(D(l,m)) (original code).
   !> Values are then converted from dipole_unit to A or 1/A (not for
   !> gauge = 'legacy').
   subroutine read_dipoles()
      complex(dp), allocatable :: raw(:,:,:,:)
      logical,     allocatable :: have(:,:,:)
      character(len=512) :: line
      complex(dp) :: z(3)
      real(dp) :: v(8)
      integer :: u, k, j1, j2, c, ios, l, m, kk
      allocate(raw(nb,nb,3,nk), have(nb,nb,nk))
      raw = zero; have = .false.
      if (ionode) then
         u = open_old(dipole_file)
         if (dipole_format == 'blocks') then
            do k = 1, nk
               do j1 = 1, nbnd_total
                  do j2 = 1, nbnd_total
                     do c = 1, 3
                        read(u,'(a)', iostat=ios) line
                        if (ios /= 0) call bee_error('read_dipoles', &
                           'unexpected end of '//trim(dipole_file))
                        z(c) = read_number(line)
                     end do
                     call store(k, j1, j2, z)
                  end do
               end do
            end do
         else
            do
               read(u, *, iostat=ios) kk, j1, j2, v(1:6)
               if (ios /= 0) exit
               if (kk < 1 .or. kk > nk) cycle
               call store(kk, j1, j2, cmplx(v(1:5:2), v(2:6:2), dp))
            end do
         end if
         close(u)
      end if
      call para_bcast_raw(raw, size(raw))

      dip = zero
      do k = 1, nk
         do m = 1, nb
            do l = 1, m
               if (l == m .and. dipole_elements /= 'all') cycle
               if (dipole_elements == 'vc' .and. .not. (l <= nv .and. m > nv)) cycle
               if (gauge == 'legacy') then
                  dip(l,m,:,k) = raw(l,m,:,k)
                  dip(m,l,:,k) = conjg(raw(l,m,:,k))
                  cycle
               end if
               select case (dipole_kind)
               case ('position')
                  dip(l,m,:,k) = raw(l,m,:,k)
                  dip(m,l,:,k) = conjg(raw(l,m,:,k))
                  if (l == m) dip(l,l,:,k) = real(raw(l,l,:,k))
               case ('nabla')
                  dip(l,m,:,k) = raw(l,m,:,k)
                  dip(m,l,:,k) = -conjg(raw(l,m,:,k))
                  if (l == m) dip(l,l,:,k) = cmplx(0.0_dp, aimag(raw(l,l,:,k)), dp)
               case ('momentum')               ! D = i p, p Hermitian
                  dip(l,m,:,k) = zi*raw(l,m,:,k)
                  dip(m,l,:,k) = zi*conjg(raw(l,m,:,k))
                  if (l == m) dip(l,l,:,k) = zi*real(raw(l,l,:,k))
               end select
            end do
         end do
      end do
      if (gauge /= 'legacy' .and. dipole_unit == 'bohr') then
         if (dipole_kind == 'position') then
            dip = dip*bohr_ang                 ! bohr -> A
         else
            dip = dip/bohr_ang                 ! 1/bohr -> 1/A
         end if
      end if
      if (ionode .and. gauge == 'legacy') write(stdout,'(a)') ' WARNING: '// &
         'gauge = ''legacy'' makes i A.D non-Hermitian (Tr rho not conserved)'
   contains
      subroutine store(k, j1, j2, z)
         integer,     intent(in) :: k, j1, j2
         complex(dp), intent(in) :: z(3)
         if (j1 < band_min .or. j1 > band_max .or. j2 < band_min .or. &
             j2 > band_max) return
         raw(j1-band_min+1, j2-band_min+1, :, k) = z
         have(j1-band_min+1, j2-band_min+1, k) = .true.
      end subroutine store
   end subroutine read_dipoles

   !> Velocity matrix v(l,m) (eV A) for the current. velocity_file holds the
   !> full matrix of the import run (lines "(re,im)", 1/bohr) or lines
   !> "ik band vx vy vz" (diagonal, eV A). Without it: p = -i D in the velocity
   !> gauge, else i (eps_l - eps_m) D_lm with a zero diagonal.
   subroutine set_velocities()
      character(len=512) :: line
      real(dp) :: v(3), x(1)
      integer :: u, ios, k, ib, jb, c, l, m
      logical :: full, off
      full = .false.
      vmat = zero
      if (gauge == 'velocity') vmat = -zi*hb2m*dip
      if (len_trim(velocity_file) > 0) then
         if (ionode) then
            u = open_old(velocity_file)
            read(u, '(a)') line
            full = index(line, '(') > 0
            rewind(u)
            if (full) then
               do k = 1, nk
                  do ib = 1, nbnd_total
                     do jb = 1, nbnd_total
                        do c = 1, 3
                           read(u, '(a)', iostat=ios) line
                           if (ios /= 0) call bee_error('set_velocities', &
                              'unexpected end of '//trim(velocity_file))
                           if (min(ib,jb) < band_min .or. max(ib,jb) > band_max) cycle
                           vmat(ib-band_min+1, jb-band_min+1, c, k) = &
                              read_number(line)*hb2m/bohr_ang
                        end do
                     end do
                  end do
               end do
            else
               do
                  read(u, *, iostat=ios) k, ib, v
                  if (ios /= 0) exit
                  if (k < 1 .or. k > nk .or. ib < band_min .or. ib > band_max) cycle
                  vmat(ib-band_min+1, ib-band_min+1, :, k) = v
               end do
            end if
            close(u)
         end if
         x = merge(1.0_dp, 0.0_dp, full)
         call para_bcast(x)
         full = x(1) > 0.5_dp
         call para_bcast_raw(vmat, size(vmat))
      else if (ionode .and. .not. (gauge == 'velocity' .and. dipole_elements == 'all')) then
         write(stdout,'(a)') ' note: no velocity_file: the intraband current'// &
            ' is zero'
      end if
      if (gauge == 'velocity') return
      ! between different groups v = i [H, r], with the energies of this run
      off = .false.
      do m = 1, nb
         do l = 1, nb
            if (l == m) cycle
            if (group(l) == group(m) .and. intra) then
               off = .true.
               cycle
            end if
            do k = 1, nk
               vmat(l,m,:,k) = zi*(eps(l,k) - eps(m,k))*dip(l,m,:,k)
            end do
         end do
      end do
      if (off .and. .not. full .and. ionode) write(stdout,'(a)') ' WARNING: groups of'// &
         ' several bands need the full velocity matrix (velocity_matrix.dat of the'// &
         ' import run) as velocity_file; their current is incomplete'
   end subroutine set_velocities

   !> Dephasing and decay rates (hbar/eV)^-1: g(l,m,k) damps rho_lm - rho0_lm.
   !> 1/t2 for v-c pairs, 1/t2_intra for v-v and c-c pairs, 1/t1 for the
   !> occupations and for pairs that are degenerate at k (they mix freely with
   !> the occupations when the degenerate states are rotated). t2_file: lines
   !> "l m T2(fs)" for single pairs of bands.
   subroutine set_rates()
      real(dp), parameter :: degenerate = 1.0e-3_dp       ! eV
      real(dp), allocatable :: r(:,:)
      real(dp) :: t, r1
      integer  :: l, m, k, u, ios
      allocate(gam(nb, nb, nk), r(nb, nb))
      r1 = 0.0_dp
      if (t1 > 0.0_dp) r1 = hbar_evfs/t1
      r = hbar_evfs/t2
      if (t2_intra > 0.0_dp) then
         r(1:nv, 1:nv) = hbar_evfs/t2_intra
         r(nv+1:, nv+1:) = hbar_evfs/t2_intra
      end if
      if (len_trim(t2_file) > 0) then
         if (ionode) then
            u = open_old(t2_file)
            do
               read(u, *, iostat=ios) l, m, t
               if (ios /= 0) exit
               if (min(l,m) < band_min .or. max(l,m) > band_max .or. l == m) cycle
               if (t <= 0.0_dp) call bee_error('set_rates', 'T2 <= 0 in '//trim(t2_file))
               r(l-band_min+1, m-band_min+1) = hbar_evfs/t
               r(m-band_min+1, l-band_min+1) = hbar_evfs/t
            end do
            close(u)
         end if
         call para_bcast(r)
      end if
      do k = 1, nk
         gam(:,:,k) = r
         do m = 1, nb
            do l = 1, nb
               if (l == m .or. ((l <= nv .eqv. m <= nv) .and. &
                   abs(eps(l,k) - eps(m,k)) < degenerate)) gam(l,m,k) = r1
            end do
         end do
      end do
      if (ionode) then
         write(stdout,'(a,f10.4,a,f10.4,a)') ' dephasing: T2 =', t2, ' fs (v-c), ', &
            merge(t2_intra, t2, t2_intra > 0.0_dp), ' fs (v-v, c-c)'
         if (t1 > 0.0_dp) then
            write(stdout,'(a,f12.4,a)') ' decay of the occupations: T1 =', t1, ' fs'
         else
            write(stdout,'(a)') ' decay of the occupations: none (t1 = 0)'
         end if
         if (t1 > 0.0_dp .and. minval(r) < 0.5_dp*r1*(1.0_dp - 1.0e-9_dp)) &
            write(stdout,'(a)') ' WARNING: a dephasing time is longer than 2 t1:'// &
            ' occupations outside 0..1 are possible'
      end if
   end subroutine set_rates

   !> f_xc, the memory kernel and the pair kernels of the B term.
   subroutine setup_interaction()
      real(dp), allocatable :: w(:), fr(:), fi(:)
      real(dp) :: x
      integer :: u, ios, nw, i, j, i0
      use_b = (fxc_mode /= 'none')
      nmem  = 0
      if (.not. use_b) return
      call interaction_setup(fxc_mode /= 'kernel', nv)
      f_ad = 1.0_dp
      if (fxc_mode == 'kernel') return

      ! f_xc(w) from an fxc run (w, Re f, Im f), or fxc_static
      f_ad = fxc_static
      if (len_trim(fxc_file) > 0) then
         if (ionode) then
            u = open_old(fxc_file)
            nw = 0
            do
               read(u, *, iostat=ios) x
               if (ios /= 0) exit
               nw = nw + 1
            end do
            close(u)
         end if
         call para_bcast_int(nw)
         if (nw < 2) call bee_error('setup_interaction', 'fxc_file has < 2 lines')
         allocate(w(nw), fr(nw), fi(nw))
         if (ionode) then
            u = open_old(fxc_file)
            do i = 1, nw
               read(u, *) w(i), fr(i), fi(i)
            end do
            close(u)
         end if
         call para_bcast(w); call para_bcast(fr); call para_bcast(fi)
         i0 = minloc(abs(w), 1)
         f_ad = fr(i0)
         if (fxc_mode == 'memory') then
            nmem = n_memory
            allocate(fmem(0:nmem-1), hist(nb,nb,kfirst:klast,0:nmem-1), &
                     umem(nb,nb,kfirst:klast))
            ! f(t) = (1/2pi) int dw f(w) e^{-iwt}; a causal response
            ! kernel is real in time, so the real part is kept (this
            ! keeps B, and therefore rho, Hermitian)
            do j = 0, nmem - 1
               fmem(j) = zero
               do i = 1, nw - 1
                  fmem(j) = fmem(j) + cmplx(fr(i), fi(i), dp) &
                            *exp(-zi*w(i)*j*dt)*(w(i+1) - w(i))
               end do
               fmem(j) = cmplx(real(fmem(j))/(2.0_dp*pi), 0.0_dp, dp)
            end do
            f_ad = 0.0_dp               ! the instantaneous part is in fmem
         end if
      end if
      f_ad = f_ad + fxc_shift
      if (ionode) write(stdout,'(a,es14.6,a,i0)') ' B term: f_xc(adiabatic) =', &
                                     f_ad, '   memory steps = ', nmem
   contains
      subroutine para_bcast_int(n)
         integer, intent(inout) :: n
         real(dp) :: x(1)
         x(1) = real(n, dp)
         call para_bcast(x)
         n = nint(x(1))
      end subroutine para_bcast_int
   end subroutine setup_interaction

end module bee_tddft
