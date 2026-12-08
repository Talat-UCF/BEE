!> @file bee_dmft.f90
!> calculation = 'dmft'  (dynamics, part 1)
!>
!> Single-site DMFT on the Matsubara axis for one correlated site of a
!> supercell (all other sites keep a constant broadening), with the
!> iterated-perturbation-theory (IPT) impurity solver:
!>   G_loc(iw)   = int deps D(eps) / (iw + mu - eps - Sigma(iw))
!>   G_0(iw)     = [G_loc^-1 + Sigma]^-1                (Weiss field)
!>   Sigma_2(iw) = -T^2 sum_{m,m'} U^2 G_0(iw_m) G_0(iw_m') G_0(iw_m+iw_m'-iw)
!>   Sigma(iw)   = Sigma_HF + alpha_u * A Sigma_2 / (1 - B Sigma_2)
!> Orbital-spin index l = (spin-1)*n_orb + orbital.
module bee_dmft
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io, only: open_old, open_new
   implicit none
   private
   public :: run_dmft

   integer :: nso                                   !< 2*n_orb
   real(dp),    allocatable :: eps(:)               !< (n_eps)
   real(dp),    allocatable :: dos(:,:,:,:)         !< (site,orb,spin,eps)
   real(dp),    allocatable :: n_shift(:,:)         !< (site,l)
   real(dp)                 :: n_states_half        !< sum of n_shift

contains

   subroutine run_dmft()
      complex(dp), allocatable :: sig1(:,:,:), sig2(:,:,:), gloc(:,:,:), &
                                  g0(:,:,:), sig0(:,:,:), sig_mf(:)
      real(dp),    allocatable :: umat(:,:), dens0(:,:), dens(:,:)
      real(dp) :: u_val, j_val, dsig, w_mix, mu1, mu2
      integer  :: nw, iu, iter, k, l
      logical  :: converged
      character(len=32) :: tag

      nso = 2*n_orb
      nw  = n_matsubara
      call read_dos()
      call dos_diagnostics()

      allocate(sig1(n_site,nso,-nw:nw-1), sig2(n_site,nso,-nw:nw-1),   &
               gloc(n_site,nso,-nw:nw-1), g0(n_site,nso,-3*nw:3*nw),    &
               sig0(nso,nso,-nw:nw-1), sig_mf(nso), umat(nso,nso),      &
               dens0(n_site,nso), dens(n_site,nso))

      ! starting point (kept across the U scan, as in the original code)
      sig1 = -zi*sigma_init
      sig2 = sig1
      do k = -3*nw, 3*nw
         g0(:,:,k) = -zi/matsubara(k)
      end do
      mu1 = mu

      do iu = 0, n_u - 1
         u_val = u_start + u_step*iu
         j_val = j_over_u*u_val
         call build_umatrix(u_val, j_val, umat)
         write(tag,'(f0.3)') u_val
         converged = .false.

         do iter = 1, max_iter
            call local_green(mu1, sig1, gloc)
            call weiss_field(gloc, sig1, g0)
            call densities(gloc, g0, dens0, dens)
            if (ionode .and. verbosity > 0) call print_densities(dens)
            call ipt_sigma2(umat, g0, sig0)
            call new_sigma(umat, dens0, dens, gloc, sig1, sig0, sig_mf, sig2)

            dsig = 0.0_dp
            do l = 1, nso
               if (.not. is_corr(l)) cycle
               dsig = dsig + sum(abs(real(sig2(imp_site,l,:) - sig1(imp_site,l,:)))) &
                           + sum(abs(aimag(sig2(imp_site,l,:) - sig1(imp_site,l,:))))
            end do
            w_mix = mix
            if (dsig < mix_switch) w_mix = mix_late

            mu2 = mu1
            if (update_mu) call find_mu(sig2, mu1, mu2)
            if (ionode) write(stdout,'(a,i6,a,f10.4,a,es12.4,a,f14.8)') &
               ' iter', iter, '  U =', u_val, '  dSigma =', dsig, '  mu =', mu2

            if (dsig <= tol_sigma .and. abs(mu2 - mu1) <= tol_mu) then
               converged = .true.
               exit
            end if
            do l = 1, nso
               if (is_corr(l)) sig1(imp_site,l,:) = (1.0_dp - w_mix)*sig1(imp_site,l,:) &
                                                 + w_mix*sig2(imp_site,l,:)
            end do
            mu1 = mu2
         end do

         if (ionode) then
            if (converged) then
               write(stdout,'(a)') ' convergence achieved for U = '//trim(tag)
            else
               write(stdout,'(a)') ' WARNING: max_iter reached for U = '//trim(tag)
            end if
            call write_sigma(trim(tag), sig_mf, sig2)
            call write_gw(trim(tag), gloc)
         end if
      end do
   end subroutine run_dmft

   pure real(dp) function matsubara(k)
      integer, intent(in) :: k
      matsubara = pi*temperature*(2*k + 1)
   end function matsubara

   pure logical function is_corr(l)
      integer, intent(in) :: l
      is_corr = (mod(l - 1, n_orb) + 1 <= n_corr)
   end function is_corr

   !> dos_file: for each site, a header line + n_eps lines (spin up) and a
   !> header line + n_eps lines (spin down, stored negative).
   !> Each line: eps, then one column per orbital; column c goes to orbital
   !> dos_column_map(c).
   subroutine read_dos()
      integer :: u, is, i, c, ios
      real(dp) :: row(n_orb)
      allocate(eps(n_eps), dos(n_site, n_orb, 2, n_eps))
      u = open_old(dos_file)
      do is = 1, n_site
         read(u, *)
         do i = 1, n_eps
            read(u, *, iostat=ios) eps(i), row
            if (ios /= 0) call bee_error('read_dos', 'error in '//trim(dos_file))
            do c = 1, n_orb
               dos(is, dos_column_map(c), 1, i) = row(c)
            end do
         end do
         read(u, *)
         do i = 1, n_eps
            read(u, *, iostat=ios) eps(i), row
            if (ios /= 0) call bee_error('read_dos', 'error in '//trim(dos_file))
            do c = 1, n_orb
               dos(is, dos_column_map(c), 2, i) = -row(c)
            end do
         end do
      end do
      close(u)

      ! n_shift = 1/2 of the weight of each orbital: the 1/2 that the
      ! Matsubara sum misses (G ~ 1/iw tail)
      allocate(n_shift(n_site, nso))
      do is = 1, n_site
         do c = 1, n_orb
            n_shift(is, c)         = 0.5_dp*sum(dos(is,c,1,:))*d_eps
            n_shift(is, c + n_orb) = 0.5_dp*sum(dos(is,c,2,:))*d_eps
         end do
      end do
      n_states_half = sum(n_shift)
   end subroutine read_dos

   !> Integrated DOS checks (states, electrons, magnetisation) and the
   !> projected DOS of the correlated site.
   subroutine dos_diagnostics()
      integer :: u, is, c, s, ifermi, i
      if (.not. ionode) return
      ifermi = i_fermi
      if (ifermi == 0) then
         ifermi = count(eps <= mu)
      end if
      u = open_new('norm')
      do is = 1, n_site
         do c = 1, n_orb
            do s = 1, 2
               write(u,'(3i6,es20.10)') is, c, s, sum(dos(is,c,s,:))*d_eps
            end do
         end do
      end do
      close(u)
      write(stdout,'(a,f14.6)') ' number of states            ', sum(dos)*d_eps
      write(stdout,'(a,f14.6)') ' number of electrons         ', &
           sum(dos(:,:,:,1:ifermi))*d_eps
      write(stdout,'(a,f14.6)') ' electrons on impurity site  ', &
           sum(dos(imp_site,:,:,1:ifermi))*d_eps
      write(stdout,'(a,f14.6)') ' total magnetization         ', &
           (sum(dos(:,:,1,1:ifermi)) - sum(dos(:,:,2,1:ifermi)))*d_eps
      write(stdout,'(a,f14.6)') ' impurity-site magnetization ', &
           (sum(dos(imp_site,:,1,1:ifermi)) - sum(dos(imp_site,:,2,1:ifermi)))*d_eps

      u = open_new('dos_imp_up.dat')
      do i = 1, n_eps
         write(u,'(*(es16.7))') eps(i), dos(imp_site,:,1,i)
      end do
      close(u)
      u = open_new('dos_imp_down.dat')
      do i = 1, n_eps
         write(u,'(*(es16.7))') eps(i), -dos(imp_site,:,2,i)
      end do
      close(u)
   end subroutine dos_diagnostics

   !> Kanamori-type interaction among the n_corr correlated orbitals:
   !> same orbital, opposite spin U; different orbitals, opposite spin
   !> U - J; different orbitals, same spin U - 2J.
   subroutine build_umatrix(u_val, j_val, umat)
      real(dp), intent(in)  :: u_val, j_val
      real(dp), intent(out) :: umat(:,:)
      integer :: i, j, si, sj, l1, l2
      umat = 0.0_dp
      do i = 1, n_corr
         do si = 1, 2
            l1 = (si - 1)*n_orb + i
            do j = 1, n_corr
               do sj = 1, 2
                  l2 = (sj - 1)*n_orb + j
                  if (i == j .and. si /= sj) umat(l1,l2) = u_val
                  if (i /= j .and. si /= sj) umat(l1,l2) = u_val - j_val
                  if (i /= j .and. si == sj) umat(l1,l2) = u_val - 2.0_dp*j_val
               end do
            end do
         end do
      end do
   end subroutine build_umatrix

   !> G_loc(site,l,iw) = d_eps sum_eps D(eps)/(iw - eps + mu - Sigma)
   subroutine local_green(mu_x, sig, gloc)
      real(dp),    intent(in)  :: mu_x
      complex(dp), intent(in)  :: sig(:,:,-n_matsubara:)
      complex(dp), intent(out) :: gloc(:,:,-n_matsubara:)
      integer :: k, k0, k1, is, c, s, l
      gloc = zero
      call para_range(-n_matsubara, n_matsubara - 1, k0, k1)
      do k = k0, k1
         do is = 1, n_site
            do s = 1, 2
               do c = 1, n_orb
                  l = (s - 1)*n_orb + c
                  gloc(is,l,k) = d_eps*sum(dos(is,c,s,:) / &
                     (zi*matsubara(k) - eps + mu_x - sig(is,l,k)))
               end do
            end do
         end do
      end do
      call para_sum(gloc)
   end subroutine local_green

   !> Weiss field G_0 = G_loc/(1 + G_loc Sigma) on -n..n-1 (outside this
   !> window G_0 keeps its free form -i/w).
   subroutine weiss_field(gloc, sig, g0)
      complex(dp), intent(in)    :: gloc(:,:,-n_matsubara:), sig(:,:,-n_matsubara:)
      complex(dp), intent(inout) :: g0(:,:,-3*n_matsubara:)
      integer :: k
      do k = -n_matsubara, n_matsubara - 1
         g0(:,:,k) = gloc(:,:,k)/(1.0_dp + gloc(:,:,k)*sig(:,:,k))
      end do
   end subroutine weiss_field

   !> n = n_shift + T sum_iw Re G(iw)
   subroutine densities(gloc, g0, dens0, dens)
      complex(dp), intent(in)  :: gloc(:,:,-n_matsubara:), g0(:,:,-3*n_matsubara:)
      real(dp),    intent(out) :: dens0(:,:), dens(:,:)
      dens0 = n_shift + temperature*sum(real(g0(:,:,-n_matsubara:n_matsubara-1)), dim=3)
      dens  = n_shift + temperature*sum(real(gloc), dim=3)
   end subroutine densities

   subroutine print_densities(dens)
      real(dp), intent(in) :: dens(:,:)
      write(stdout,'(a,f14.6)') ' total number of electrons ', sum(dens)
      write(stdout,'(a,f14.6)') ' total magnetization       ', &
           sum(dens(:,1:n_orb)) - sum(dens(:,n_orb+1:nso))
      write(stdout,'(a,f14.6)') ' impurity electrons        ', sum(dens(imp_site,:))
      write(stdout,'(a,f14.6)') ' impurity magnetization    ', &
           sum(dens(imp_site,1:n_orb)) - sum(dens(imp_site,n_orb+1:nso))
   end subroutine print_densities

   !> Second-order (IPT) self-energy of the impurity site:
   !> Sigma0(l1,l2,iw) = -T^2 U(l1,l2)^2 sum_{m,m'} G0_l1(m) G0_l2(m') G0_l2(m+m'-n)
   subroutine ipt_sigma2(umat, g0, sig0)
      real(dp),    intent(in)  :: umat(:,:)
      complex(dp), intent(in)  :: g0(:,:,-3*n_matsubara:)
      complex(dp), intent(out) :: sig0(:,:,-n_matsubara:)
      integer :: k, k0, k1, m1, m2, l1, l2, nw
      complex(dp) :: acc
      nw = n_matsubara
      sig0 = zero
      call para_range(-nw, nw - 1, k0, k1)
      do k = k0, k1
         do l2 = 1, nso
            do l1 = 1, nso
               if (umat(l1,l2) == 0.0_dp) cycle
               acc = zero
               do m2 = -nw, nw - 1
                  do m1 = -nw, nw - 1
                     acc = acc + g0(imp_site,l1,m1)*g0(imp_site,l2,m2) &
                                *g0(imp_site,l2,m1 + m2 - k)
                  end do
               end do
               sig0(l1,l2,k) = -temperature**2*umat(l1,l2)**2*acc
            end do
         end do
      end do
      call para_sum(sig0)
   end subroutine ipt_sigma2

   !> Hartree term plus (optionally interpolated) second-order term.
   subroutine new_sigma(umat, dens0, dens, gloc, sig1, sig0, sig_mf, sig2)
      real(dp),    intent(in)    :: umat(:,:), dens0(:,:), dens(:,:)
      complex(dp), intent(in)    :: gloc(:,:,-n_matsubara:), sig1(:,:,-n_matsubara:)
      complex(dp), intent(in)    :: sig0(:,:,-n_matsubara:)
      complex(dp), intent(out)   :: sig_mf(:)
      complex(dp), intent(inout) :: sig2(:,:,-n_matsubara:)
      real(dp) :: amat(nso,nso), bmat(nso,nso), dd, n0, n1
      complex(dp) :: num, den
      integer :: l1, l2, k, is
      is = imp_site
      amat = 1.0_dp
      bmat = 0.0_dp
      if (ipt_interpolation) then
         ! Kajueter-Kotliar-type interpolation coefficients
         do l1 = 1, nso
            if (.not. is_corr(l1)) cycle
            n1 = dens(is,l1); n0 = dens0(is,l1)
            do l2 = 1, nso
               dd = 0.0_dp
               if (umat(l1,l2) > 0.0_dp) dd = temperature/umat(l1,l2) &
                   * sum(real(sig1(is,l1,:)*gloc(is,l1,:)))
               amat(l1,l2) = 0.0_dp
               if (l1 /= l2) amat(l1,l2) = (n1*(1.0_dp - 2.0_dp*n1) + dd) &
                                           / (n0*(1.0_dp - n0))
               bmat(l1,l2) = 0.0_dp
               if (umat(l1,l2) > 1.0e-4_dp) bmat(l1,l2) = (1.0_dp - 2.0_dp*n1) &
                   / (2.0_dp*umat(l1,l2)*n0*(1.0_dp - n0))
            end do
         end do
      end if

      sig_mf = zero
      do l1 = 1, nso
         if (.not. is_corr(l1)) cycle
         sig_mf(l1) = sum(umat(l1,:)*dens(is,:))
         do k = -n_matsubara, n_matsubara - 1
            num = sum(amat(l1,:)*sig0(l1,:,k))
            den = 1.0_dp - sum(bmat(l1,:)*sig0(l1,:,k))
            sig2(is,l1,k) = sig_mf(l1) + alpha_u*num/den
         end do
      end do
   end subroutine new_sigma

   !> Newton search of mu such that N(mu) = n_electrons (damped update).
   subroutine find_mu(sig, mu_init, mu_out)
      complex(dp), intent(in)  :: sig(:,:,-n_matsubara:)
      real(dp),    intent(in)  :: mu_init
      real(dp),    intent(out) :: mu_out
      real(dp) :: x1, x2, f, df
      integer  :: it
      x1 = mu_init
      x2 = x1
      do it = 1, 100000
         call count_electrons(x1, sig, f, df)
         x2 = x1 - f/df
         if (abs(x1 - x2) <= tol_mu) exit
         if (ionode .and. verbosity > 1) write(stdout,'(a,i8,2es16.8)') &
            ' newton', it, x2, abs(x1 - x2)
         x1 = (1.0_dp - mu_damping)*x1 + mu_damping*x2
      end do
      mu_out = x2
   end subroutine find_mu

   !> f(mu) = N(mu) - n_electrons and df/dmu, all sites and orbitals.
   subroutine count_electrons(x, sig, f, df)
      real(dp),    intent(in)  :: x
      complex(dp), intent(in)  :: sig(:,:,-n_matsubara:)
      real(dp),    intent(out) :: f, df
      complex(dp), allocatable :: den(:)
      integer :: k, k0, k1, is, c, s, l
      allocate(den(n_eps))
      f = 0.0_dp; df = 0.0_dp
      call para_range(-n_matsubara, n_matsubara - 1, k0, k1)
      do k = k0, k1
         do is = 1, n_site
            do s = 1, 2
               do c = 1, n_orb
                  l = (s - 1)*n_orb + c
                  den = zi*matsubara(k) - eps + x - sig(is,l,k)
                  f  = f  + real(sum(dos(is,c,s,:)/den))*d_eps
                  df = df - real(sum(dos(is,c,s,:)/den**2))*d_eps
               end do
            end do
         end do
      end do
      call para_sum(f); call para_sum(df)
      f  = temperature*f + n_states_half - n_electrons
      df = temperature*df
   end subroutine count_electrons

   subroutine write_sigma(tag, sig_mf, sig2)
      character(len=*), intent(in) :: tag
      complex(dp),      intent(in) :: sig_mf(:), sig2(:,:,-n_matsubara:)
      integer :: u, c, s, l, k
      u = open_new('Sigma_MF_U'//tag//'.dat')
      do c = 1, n_corr
         do s = 1, 2
            l = (s - 1)*n_orb + c
            write(u,'(3i6,2es22.12)') imp_site, c, s, real(sig_mf(l)), aimag(sig_mf(l))
         end do
      end do
      close(u)
      u = open_new('Sigma_U'//tag//'.dat')
      do c = 1, n_corr
         do s = 1, 2
            l = (s - 1)*n_orb + c
            do k = -n_matsubara, n_matsubara - 1
               write(u,'(3i6,3es22.12)') imp_site, c, s, matsubara(k), &
                    real(sig2(imp_site,l,k) - sig_mf(l)), aimag(sig2(imp_site,l,k) - sig_mf(l))
            end do
         end do
      end do
      close(u)
   end subroutine write_sigma

   subroutine write_gw(tag, gloc)
      character(len=*), intent(in) :: tag
      complex(dp),      intent(in) :: gloc(:,:,-n_matsubara:)
      integer :: u, c, s, l, k
      u = open_new('Gw_imp_U'//tag//'.dat')
      do c = 1, n_corr
         do s = 1, 2
            l = (s - 1)*n_orb + c
            do k = -n_matsubara, n_matsubara - 1
               write(u,'(2i6,3es22.12)') c, s, matsubara(k), &
                    real(gloc(imp_site,l,k)), aimag(gloc(imp_site,l,k))
            end do
         end do
      end do
      close(u)
   end subroutine write_gw

end module bee_dmft
