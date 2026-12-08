!> calculation = 'fxc'  (dynamics, part 2)
!>
!> Frequency-dependent exchange-correlation kernel from a real-frequency
!> (DMFT) self-energy (Turkowski and Rahman, JPCM 29, 455601 (2017)).
!> For every orbital l and spin s, with the local Green functions
!>   G_ls (w) = int deps D_ls(eps) / (w + mu  - eps - Sigma_ls(w) + i delta)
!>   G0_ls(w) = int deps D_ls(eps) / (w + mu0 - eps                + i delta)
!> the bubbles (Eq. 10 of the paper, a = (l,s), b = (l,s'))
!>   chi_l^{ss'}(W) = dw/(2 pi) sum_w' G_ls(W + w') G_ls'(w')
!> (w' over the whole grid, or w' >= 0 with bubble_range = 'positive' as
!> in the original code) give, through chi = chi0 + chi0 f_xc chi,
!>   f_xc(W) = 1/chi0(W) - 1/chi(W).
!> Written: channels summed over orbitals, up-up (11), down-up (23),
!> up-down (32), down-down (44), and the charge channel (tot) from
!> chi_11 + chi_44 (Eq. 8: sum over l and s). The paper writes Eq. 7 as
!> f = chi^-1 - chi0^-1 with the opposite sign convention for chi.
module bee_fxc
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io, only: open_old, open_new
   implicit none
   private
   public :: run_fxc

contains

   subroutine run_fxc()
      real(dp),    allocatable :: eps(:), dos(:,:,:), omega(:), skip(:)
      complex(dp), allocatable :: sig(:,:,:), gl(:,:,:), gl0(:,:,:)
      complex(dp), allocatable :: chi(:,:,:), chi0(:,:,:)
      real(dp) :: dw, de, sr, si
      integer  :: u, i, o, s, k, k0, k1, kk, kk0, ios, nlo, nhi
      character(len=16) :: tag

      allocate(eps(n_eps), dos(n_orb,2,n_eps), skip(max(skip_cols,1)))
      allocate(sig(n_orb,2,-n_w:n_w-1))
      nlo = -2*n_w; nhi = 2*n_w        ! G is needed at W + w' in this range
      allocate(omega(nlo:nhi), gl(n_orb,2,nlo:nhi), gl0(n_orb,2,nlo:nhi))

      ! ---- DOS: eps, skip_cols ignored columns, then (up, down) per orbital
      u = open_old(dos_file)
      do i = 1, n_eps
         if (skip_cols > 0) then
            read(u, *, iostat=ios) eps(i), skip(1:skip_cols), &
                                   ((dos(o,s,i), s = 1, 2), o = 1, n_orb)
         else
            read(u, *, iostat=ios) eps(i), ((dos(o,s,i), s = 1, 2), o = 1, n_orb)
         end if
         if (ios /= 0) call bee_error('run_fxc', 'error in '//trim(dos_file))
      end do
      close(u)
      de = eps(2) - eps(1)

      ! ---- real-frequency self-energy, 2*n_w lines per (orbital, spin)
      u = open_old(sigma_file)
      do o = 1, n_orb
         do s = 1, 2
            do k = -n_w, n_w - 1
               read(u, *, iostat=ios) omega(k), sr, si
               if (ios /= 0) call bee_error('run_fxc', 'error in '//trim(sigma_file))
               sig(o,s,k) = cmplx(a_sr*sr, -a_si*abs(si), dp)  ! causal: Im <= 0
            end do
         end do
      end do
      close(u)
      dw = omega(1) - omega(0)
      if (ionode .and. abs(omega(0)) > 1.0e-6_dp*max(dw, 1.0_dp)) write(stdout,'(a)') &
         ' WARNING: sigma_file grid is not w(k) = k*dw; BEE assumes it is.'
      do k = nlo, nhi
         omega(k) = dw*k
      end do

      ! ---- local Green functions (free 1/w tail outside -n_w..n_w-1)
      gl = zero; gl0 = zero
      do k = nlo, nhi
         if (k /= 0) then
            gl(:,:,k) = 1.0_dp/omega(k); gl0(:,:,k) = 1.0_dp/omega(k)
         end if
      end do
      do k = -n_w, n_w - 1
         do s = 1, 2
            do o = 1, n_orb
               gl(o,s,k)  = de*sum(dos(o,s,:)/(omega(k) + mu  - eps - sig(o,s,k) + zi*delta))
               gl0(o,s,k) = de*sum(dos(o,s,:)/(omega(k) + mu0 - eps + zi*delta))
            end do
         end do
      end do

      ! ---- bubbles per orbital: channel 1=11, 2=23, 3=32, 4=44
      kk0 = -n_w
      if (bubble_range == 'positive') kk0 = 0
      allocate(chi(n_orb,-n_w:n_w-1,4), chi0(n_orb,-n_w:n_w-1,4))
      chi = zero; chi0 = zero
      call para_range(-n_w, n_w - 1, k0, k1)
      do k = k0, k1
         do kk = kk0, n_w - 1
            chi(:,k,1)  = chi(:,k,1)  + gl (:,1,k+kk)*gl (:,1,kk)
            chi(:,k,2)  = chi(:,k,2)  + gl (:,2,k+kk)*gl (:,1,kk)
            chi(:,k,3)  = chi(:,k,3)  + gl (:,1,k+kk)*gl (:,2,kk)
            chi(:,k,4)  = chi(:,k,4)  + gl (:,2,k+kk)*gl (:,2,kk)
            chi0(:,k,1) = chi0(:,k,1) + gl0(:,1,k+kk)*gl0(:,1,kk)
            chi0(:,k,2) = chi0(:,k,2) + gl0(:,2,k+kk)*gl0(:,1,kk)
            chi0(:,k,3) = chi0(:,k,3) + gl0(:,1,k+kk)*gl0(:,2,kk)
            chi0(:,k,4) = chi0(:,k,4) + gl0(:,2,k+kk)*gl0(:,2,kk)
         end do
      end do
      call para_sum(chi); call para_sum(chi0)
      chi  = chi *dw/(2.0_dp*pi)
      chi0 = chi0*dw/(2.0_dp*pi)

      if (.not. ionode) return
      ! summed over orbitals (Eq. 8)
      call write_channels('', sum(chi, dim=1), sum(chi0, dim=1))
      if (write_orbital) then
         do o = 1, n_orb
            write(tag,'(a,i0)') '_orb', o
            call write_channels(trim(tag), chi(o,:,:), chi0(o,:,:))
         end do
      end if
      write(stdout,'(a)') ' written fxc_11 fxc_23 fxc_32 fxc_44 fxc_tot'
      if (write_orbital) write(stdout,'(a)') ' and the same per orbital (*_orbN)'

   contains

      !> f_xc = 1/chi0 - 1/chi for the 4 spin channels and the charge
      !> channel; the spin-flip files follow the original naming
      !> (fxc_23 from chi(3,2), fxc_32 from chi(2,3)).
      subroutine write_channels(sfx, c, c0)
         character(len=*), intent(in) :: sfx
         complex(dp),      intent(in) :: c(-n_w:,:), c0(-n_w:,:)
         character(len=*), parameter :: fname(5) = [character(len=8) :: &
              'fxc_11', 'fxc_23', 'fxc_32', 'fxc_44', 'fxc_tot']
         complex(dp) :: fx(-n_w:n_w-1,5)
         integer :: j, kw, uu
         fx(:,1) = 1.0_dp/c0(:,1) - 1.0_dp/c(:,1)
         fx(:,2) = 1.0_dp/c0(:,3) - 1.0_dp/c(:,3)
         fx(:,3) = 1.0_dp/c0(:,2) - 1.0_dp/c(:,2)
         fx(:,4) = 1.0_dp/c0(:,4) - 1.0_dp/c(:,4)
         fx(:,5) = 1.0_dp/(c0(:,1) + c0(:,4)) - 1.0_dp/(c(:,1) + c(:,4))
         do j = 1, 5
            uu = open_new(trim(fname(j))//sfx)
            do kw = -n_w, n_w - 1
               write(uu,'(3es22.12)') omega(kw), real(fx(kw,j)), aimag(fx(kw,j))
            end do
            close(uu)
         end do
      end subroutine write_channels

   end subroutine run_fxc

end module bee_fxc
