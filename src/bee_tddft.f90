!> calculation = 'tddft'  (dynamics, part 3)
!>
!> Real-time TDDFT for the band density matrix rho_k(l,m) in a window of
!> bands (band_min..band_max) driven by a laser pulse (Alam, Ud Din, Chini
!> and Turkowski, PRB 106, 235124 (2022); Eqs. 7-19 of the notes):
!>
!>   i d rho_k/dt = [H_k(t), rho_k] - i Gamma o rho_k
!>   H_k(t)       = diag(eps_k) + coupling F(t) M_k + B_k(t)
!>   B_k(lm)(t)   = sum_{p,a,b} G(l,m,a,b,k,p) U_p(a,b)(t) w(p)      (Eq. 8)
!>   U_p(t)       = int dt' f_xc(t - t') [rho_p(t') - rho_p(0)]       (Eq. 9)
!>
!> gauge = 'length'  : F = E(t), M = D . e with D the (Hermitian) dipole
!>                     matrix (as in the PRB 106, 235124 paper)
!> gauge = 'velocity': F = A(t), M = -i (hbar^2/m) D . e with
!>                     D = <l|grad|m> (anti-Hermitian), i.e. the A.p/m term
!>                     of Eq. 7 of the code notes
!> gauge = 'legacy'  : F = A(t), M = i D . e with D(c,v) = conj(D(v,c)),
!>                     as in BEE_TDDFT_model.f90 (M is not Hermitian)
!> e is the field polarisation, Gamma(l,m) = 1/t2 for l /= m (dephasing).
!> The equation contains Eqs. 10-15 of the notes as its (v,c), (c,c),
!> (v,v) blocks and diagonal. Units: energies in eV, times in fs on input
!> (hbar/eV internally), field in V/A, A = -int E dt in (V/A) hbar/eV;
!> dipoles are converted from dipole_unit to A (position) or 1/A (nabla,
!> momentum), so that E.D and (hbar^2/m) A.D are in eV. The legacy gauge
!> uses the file values unchanged, as the original code did.
!> Observables (Eqs. 16-19): conduction/valence occupations, intraband
!> current J_intra = sum_k w sum_l v_l(k) (rho_ll - rho_ll(0)), interband
!> current ('trace': dP/dt with P = sum_k w Tr'[rho D] in the length gauge,
!> J = sum_k w Tr'[rho (-i D)] in the velocity gauge; 'eq19': dP/dt with
!> P = sum_k w sum_{l/=m} 2 Re(D_lm rho_lm)), and the emission spectrum
!> I(w) = |e . J(w)|^2 (Eq. 16) together with |J(w)|^2.
module bee_tddft
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io,  only: open_old, open_new, to_lower
   use bee_qe,  only: read_weights
   use bee_fft, only: time_to_frequency
   implicit none
   private
   public :: run_tddft

   real(dp), parameter :: hbar_evfs = 0.6582119569_dp   !< hbar in eV fs
   real(dp), parameter :: hb2m = 7.619964_dp            !< hbar^2/m_e, eV A^2

   integer  :: nb, nv, kfirst, klast, nmem
   real(dp) :: dt, f_ad
   logical  :: use_b
   real(dp),    allocatable :: wk(:), eps(:,:), vel(:,:,:)
   real(dp),    allocatable :: ef(:), af(:)          ! E, A on half steps
   complex(dp), allocatable :: dip(:,:,:,:)          ! D(l,m,xyz,k)
   complex(dp), allocatable :: obm(:,:,:,:)          ! current/polarisation op.
   complex(dp), allocatable :: dk(:,:,:)             ! M_k = coupling op. . e
   real(dp),    allocatable :: fld(:)                ! E or A, half steps
   complex(dp), allocatable :: gten(:,:,:,:)         ! G(lm,ab,k,p)
   complex(dp), allocatable :: rho0(:,:)
   complex(dp), allocatable :: fmem(:), hist(:,:,:,:), umem(:,:,:)

contains

   subroutine run_tddft()
      real(dp), allocatable :: obs(:,:), jt(:,:)
      complex(dp), allocatable :: rho(:,:,:)
      real(dp) :: phi, evec(3), trace_err, herm_err
      integer  :: iphi, n, l, uf, ut, us, uh

      nb = band_max - band_min + 1
      nv = n_occ - band_min + 1
      dt = (t_max/hbar_evfs)/real(n_time, dp)
      call para_range(1, nk, kfirst, klast)

      allocate(wk(nk), eps(nb, nk), vel(nb, 3, nk), dip(nb, nb, 3, nk), &
               obm(nb, nb, 3, nk))
      call read_weights(weight_file, nk, wk)
      call read_band_energies()
      eps(nv+1:nb, :) = eps(nv+1:nb, :) + scissor
      call read_dipoles()
      call set_velocities()
      call setup_interaction()
      call setup_field()
      allocate(fld(0:2*n_time))
      if (gauge == 'length') then
         fld = ef
         obm = dip                          ! P = Tr[rho D]
      else
         fld = af
         obm = -zi*dip                      ! J = Tr[rho (-i D)] (velocity)
      end if
      if (current == 'eq19' .or. gauge == 'legacy') obm = dip

      allocate(rho0(nb, nb), rho(nb, nb, nk), dk(nb, nb, nk))
      allocate(obs(0:n_time, 8), jt(0:n_time, 9))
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
         uf = open_new('tddft_field.dat')
         write(uf,'(a)') '#   t (fs)              E(t)                A(t)'
         do n = 0, n_time
            write(uf,'(3es20.10e3)') n*dt*hbar_evfs, ef(2*n), af(2*n)
         end do
         close(uf)
         ut = open_new('tddft_time.dat')
         us = open_new('tddft_spectrum.dat')
         uh = open_new('tddft_harmonics.dat')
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
         obs = 0.0_dp
         call observables(rho, obs(0,:))
         do n = 0, n_time - 1
            call step(n, rho)
            call observables(rho, obs(n+1,:))
         end do
         call para_sum(obs)
         herm_err = 0.0_dp
         do n = kfirst, klast
            herm_err = max(herm_err, maxval(abs(rho(:,:,n) - conjg(transpose(rho(:,:,n))))))
         end do
         call para_sum(herm_err)

         ! total current J = J_intra + J_inter, columns 1-3; 4-6 intra; 7-9 inter
         jt(:,4:6) = obs(:,3:5)
         if (current == 'eq19' .or. gauge /= 'velocity') then
            do l = 1, 3
               jt(1:n_time-1, 6+l) = (obs(2:n_time, 5+l) - obs(0:n_time-2, 5+l))/(2.0_dp*dt)
               jt(0, 6+l) = (obs(1, 5+l) - obs(0, 5+l))/dt
               jt(n_time, 6+l) = (obs(n_time, 5+l) - obs(n_time-1, 5+l))/dt
            end do
         else
            jt(:,7:9) = obs(:,6:8)
         end if
         jt(:,1:3) = jt(:,4:6) + jt(:,7:9)

         if (ionode) then
            trace_err = maxval(abs(obs(:,1) + obs(:,2) - obs(0,1) - obs(0,2)))
            write(stdout,'(a,f8.2,a,es10.3,a,es10.3,a,es12.4)') ' phi =', phi, &
               ' deg   max |dTr rho| =', trace_err, '   max |rho - rho^H| =', &
               herm_err, '   n_c(end) =', obs(n_time,1)
            call write_time(ut, phi, obs, jt)
            call write_spectrum(us, uh, phi, evec, jt)
         end if
      end do

      if (ionode) then
         close(ut); close(us); close(uh)
         write(stdout,'(a)') ' written tddft_field.dat tddft_time.dat '// &
                             'tddft_spectrum.dat tddft_harmonics.dat'
      end if
   end subroutine run_tddft

   ! =================================================== time propagation

   !> One step t_n -> t_n + dt for the local k-points.
   subroutine step(n, rho)
      integer,     intent(in)    :: n
      complex(dp), intent(inout) :: rho(:,:,:)
      complex(dp), allocatable :: k1(:,:,:), k2(:,:,:), k3(:,:,:), k4(:,:,:)
      allocate(k1, k2, k3, k4, mold=rho)
      if (nmem > 0) call memory_update(n, rho)
      select case (propagator)
      case ('heun')
         call deriv(2*n,   rho,           k1)
         call deriv(2*n+2, rho + dt*k1,   k2)
         rho = rho + 0.5_dp*dt*(k1 + k2)
      case default
         call deriv(2*n,   rho,                 k1)
         call deriv(2*n+1, rho + 0.5_dp*dt*k1,  k2)
         call deriv(2*n+1, rho + 0.5_dp*dt*k2,  k3)
         call deriv(2*n+2, rho + dt*k3,         k4)
         rho = rho + (dt/6.0_dp)*(k1 + 2.0_dp*k2 + 2.0_dp*k3 + k4)
      end select
   end subroutine step

   !> drho/dt = -i [H(t), rho] - Gamma o rho at half-step index j.
   subroutine deriv(j, rho, drho)
      integer,     intent(in)  :: j
      complex(dp), intent(in)  :: rho(:,:,:)
      complex(dp), intent(out) :: drho(:,:,:)
      complex(dp), allocatable :: h(:,:), b(:,:,:)
      integer :: k, l
      real(dp) :: gam
      allocate(h(nb,nb))
      if (use_b) then
         allocate(b(nb,nb,nk))
         call b_term(rho, b)
      end if
      gam = hbar_evfs/t2
      drho = zero
      do k = kfirst, klast
         h = coupling*fld(j)*dk(:,:,k)
         do l = 1, nb
            h(l,l) = h(l,l) + eps(l,k)
         end do
         if (use_b) h = h + b(:,:,k)
         drho(:,:,k) = -zi*(matmul(h, rho(:,:,k)) - matmul(rho(:,:,k), h))
         do l = 1, nb
            drho(:,l,k) = drho(:,l,k) - gam*rho(:,l,k)
            drho(l,l,k) = drho(l,l,k) + gam*rho(l,l,k)   ! no decay of rho_ll
         end do
      end do
   end subroutine deriv

   !> B_k = sum_p G(:,:,k,p) U_p w(p), with U_p = f_ad (rho_p - rho0)
   !> (+ the memory part frozen during the step).
   subroutine b_term(rho, b)
      complex(dp), intent(in)  :: rho(:,:,:)
      complex(dp), intent(out) :: b(:,:,:)
      complex(dp), allocatable :: u(:,:,:)
      integer :: k, p
      allocate(u(nb,nb,nk))
      u = zero
      do p = kfirst, klast
         u(:,:,p) = f_ad*(rho(:,:,p) - rho0)
      end do
      call para_sum_raw(u, size(u))
      if (nmem > 0) u = u + umem
      b = zero
      do k = kfirst, klast
         do p = 1, nk
            b(:,:,k) = b(:,:,k) + wk(p)*reshape(matmul(gten(:,:,k,p), &
                       reshape(u(:,:,p), [nb*nb])), [nb, nb])
         end do
      end do
   end subroutine b_term

   !> Memory part of U at t_n (trapezoid, frozen during the step):
   !>   U_mem(t_n) = dt sum_{j=0}^{n_memory-1} c_j f(t_j) drho(t_n - t_j)
   subroutine memory_update(n, rho)
      integer,     intent(in) :: n
      complex(dp), intent(in) :: rho(:,:,:)
      complex(dp), allocatable :: d(:,:,:)
      integer :: j, slot, p
      allocate(d(nb,nb,nk))
      d = zero
      do p = kfirst, klast
         d(:,:,p) = rho(:,:,p) - rho0
      end do
      call para_sum_raw(d, size(d))
      hist(:,:,:, mod(n, nmem)) = d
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

   !> Observables of the local k-points at one time:
   !> 1 n_c, 2 n_v, 3-5 J_intra, 6-8 J_inter (velocity gauge) or P.
   subroutine observables(rho, o)
      complex(dp), intent(in)  :: rho(:,:,:)
      real(dp),    intent(out) :: o(:)
      integer :: k, l, m, c
      o = 0.0_dp
      do k = kfirst, klast
         do l = 1, nb
            if (l <= nv) then
               o(2) = o(2) + wk(k)*real(rho(l,l,k))
            else
               o(1) = o(1) + wk(k)*real(rho(l,l,k))
            end if
            o(3:5) = o(3:5) + wk(k)*vel(l,:,k)*(real(rho(l,l,k)) - real(rho0(l,l)))
         end do
         do c = 1, 3
            do m = 1, nb
               do l = 1, nb
                  if (l == m) cycle
                  if (current == 'eq19' .or. gauge == 'legacy') then
                     o(5+c) = o(5+c) + wk(k)*2.0_dp*real(obm(l,m,c,k)*rho(l,m,k))
                  else
                     o(5+c) = o(5+c) + wk(k)*real(rho(m,l,k)*obm(l,m,c,k))
                  end if
               end do
            end do
         end do
      end do
   end subroutine observables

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

   !> |J(w)|^2 and |e . J(w)|^2 (Eq. 16), and their values at N w0.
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
         if (dipole_format == 'legacy') then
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

   !> Band velocities for J_intra: velocity_file ("ik band vx vy vz"),
   !> else (velocity gauge, dipole_elements = 'all') the diagonal of
   !> p = -i D, else 0.
   subroutine set_velocities()
      integer :: u, ios, k, ib, l
      real(dp) :: v(3)
      vel = 0.0_dp
      if (len_trim(velocity_file) > 0) then
         if (ionode) then
            u = open_old(velocity_file)
            do
               read(u, *, iostat=ios) k, ib, v
               if (ios /= 0) exit
               if (k < 1 .or. k > nk .or. ib < band_min .or. ib > band_max) cycle
               vel(ib-band_min+1, :, k) = v
            end do
            close(u)
         end if
         call para_bcast(vel(:,1,:)); call para_bcast(vel(:,2,:))
         call para_bcast(vel(:,3,:))
      else if (dipole_elements == 'all' .and. gauge == 'velocity') then
         do k = 1, nk
            do l = 1, nb
               vel(l,:,k) = real(-zi*dip(l,l,:,k))
            end do
         end do
      else if (ionode) then
         write(stdout,'(a)') ' note: no velocity_file: the intraband current'// &
            ' is zero'
      end if
   end subroutine set_velocities

   !> G tensor, f_xc and the memory kernel for the B term.
   subroutine setup_interaction()
      real(dp), allocatable :: w(:), fr(:), fi(:)
      real(dp) :: x
      character(len=512) :: line
      complex(dp) :: z
      integer :: u, ios, k, p, l, m, a, b, nw, i, j, i0
      use_b = (fxc_mode /= 'none')
      nmem  = 0
      if (.not. use_b) return
      allocate(gten(nb*nb, nb*nb, nk, nk))
      gten = zero
      if (ionode) then
         u = open_old(g_file)
         do
            read(u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
            read(line, *, iostat=ios) k, p, l, m, a, b, z
            if (ios /= 0) call bee_error('setup_interaction', 'bad line in '// &
                                         trim(g_file)//': '//trim(line))
            if (min(l,m,a,b) < band_min .or. max(l,m,a,b) > band_max) cycle
            l = l - band_min + 1; m = m - band_min + 1
            a = a - band_min + 1; b = b - band_min + 1
            gten(l + nb*(m-1), a + nb*(b-1), k, p) = z
         end do
         close(u)
      end if
      call para_bcast_raw(gten, size(gten))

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
            allocate(fmem(0:nmem-1), hist(nb,nb,nk,0:nmem-1), umem(nb,nb,nk))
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
