!> calculation = 'fxc'  (dynamics, part 2)
!>
!> Frequency-dependent exchange-correlation kernel from a real-frequency
!> (DMFT) self-energy. With the interacting and bare local Green functions
!>   G (w) = int deps D(eps) / (w + mu  - eps - Sigma(w) + i delta)
!>   G0(w) = int deps D(eps) / (w + mu0 - eps            + i delta)
!> the spin-resolved bubbles
!>   chi_ss'(W) = dw/(2 pi) sum_{w>=0} sum_orb G_s(W + w) G_s'(w)
!> give, through the Dyson equation chi = chi0 + chi0 f_xc chi,
!>   f_xc(W) = 1/chi0(W) - 1/chi(W)
!> for the channels up-up (11), down-down (44), the two spin-flip
!> channels (23, 32) and the total charge channel (11 + 44).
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
      complex(dp), allocatable :: chi(:,:), chi0(:,:), fx(:,:)
      real(dp) :: dw, de, sr, si
      integer  :: u, i, o, s, k, k0, k1, kk, ios
      character(len=*), parameter :: fname(5) = [character(len=8) :: &
           'fxc_11', 'fxc_23', 'fxc_32', 'fxc_44', 'fxc_tot']

      allocate(eps(n_eps), dos(n_orb,2,n_eps), skip(max(skip_cols,1)))
      allocate(sig(n_orb,2,-n_w:n_w-1), omega(-n_w:2*n_w))
      allocate(gl(n_orb,2,-n_w:2*n_w), gl0(n_orb,2,-n_w:2*n_w))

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
      do k = -n_w, 2*n_w
         omega(k) = dw*k
      end do

      ! ---- local Green functions (free 1/w tail outside -n_w..n_w-1)
      gl = zero; gl0 = zero
      do k = -n_w, 2*n_w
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
      if (all(copy_to > 0) .and. all(copy_from > 0)) then
         ! replaces one channel of G by another (original code: 5 down <- 3 down)
         gl(copy_to(1),copy_to(2),-n_w:n_w-1) = gl(copy_from(1),copy_from(2),-n_w:n_w-1)
      end if

      ! ---- bubbles: columns 1=11, 2=23, 3=32, 4=44
      allocate(chi(-n_w:n_w-1,4), chi0(-n_w:n_w-1,4), fx(-n_w:n_w-1,5))
      chi = zero; chi0 = zero
      call para_range(-n_w, n_w - 1, k0, k1)
      do k = k0, k1
         do kk = 0, n_w - 1
            chi(k,1)  = chi(k,1)  + sum(gl (:,1,k+kk)*gl (:,1,kk))
            chi(k,2)  = chi(k,2)  + sum(gl (:,2,k+kk)*gl (:,1,kk))
            chi(k,3)  = chi(k,3)  + sum(gl (:,1,k+kk)*gl (:,2,kk))
            chi(k,4)  = chi(k,4)  + sum(gl (:,2,k+kk)*gl (:,2,kk))
            chi0(k,1) = chi0(k,1) + sum(gl0(:,1,k+kk)*gl0(:,1,kk))
            chi0(k,2) = chi0(k,2) + sum(gl0(:,2,k+kk)*gl0(:,1,kk))
            chi0(k,3) = chi0(k,3) + sum(gl0(:,1,k+kk)*gl0(:,2,kk))
            chi0(k,4) = chi0(k,4) + sum(gl0(:,2,k+kk)*gl0(:,2,kk))
         end do
      end do
      call para_sum(chi); call para_sum(chi0)
      chi  = chi *dw/(2.0_dp*pi)
      chi0 = chi0*dw/(2.0_dp*pi)

      fx(:,1) = 1.0_dp/chi0(:,1) - 1.0_dp/chi(:,1)
      fx(:,2) = 1.0_dp/chi0(:,3) - 1.0_dp/chi(:,3)   ! f_xc(2,3) from chi(3,2)
      fx(:,3) = 1.0_dp/chi0(:,2) - 1.0_dp/chi(:,2)   ! f_xc(3,2) from chi(2,3)
      fx(:,4) = 1.0_dp/chi0(:,4) - 1.0_dp/chi(:,4)
      fx(:,5) = 1.0_dp/(chi0(:,1) + chi0(:,4)) - 1.0_dp/(chi(:,1) + chi(:,4))

      if (.not. ionode) return
      do i = 1, 5
         u = open_new(trim(fname(i)))
         do k = -n_w, n_w - 1
            write(u,'(3es22.12)') omega(k), real(fx(k,i)), aimag(fx(k,i))
         end do
         close(u)
      end do
      write(stdout,'(a)') ' written fxc_11 fxc_23 fxc_32 fxc_44 fxc_tot'
   end subroutine run_fxc

end module bee_fxc
