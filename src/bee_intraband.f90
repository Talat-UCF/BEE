!> Motion of the electrons within the bands in the length gauge of 'tddft'.
!>
!> The position operator has an interband part, the dipole matrix D, and an
!> intraband part i d/dk + xi. With H = E . r the second one adds
!>   d rho_k/dt = ... + E(t) . grad_k^cov rho_k                (dk/dt = -E)
!> to the equation of motion. The covariant derivative is taken by finite
!> differences on the k mesh, E . grad_k = sum_d (E . a_d/2 pi) d/dx_d, after
!> the neighbouring density matrices were transported to k:
!>   rho_(k+b) -> U_k rho_(k+b) U_k^H,
!> U_k = unitary part of the overlaps <u_nk|u_m,k+b> (overlap_file) within
!> groups of bands. This holds for any phases of the wavefunctions and for
!> bands that touch or cross within a group; the dipole matrix elements
!> inside a group, which diverge where bands touch, are contained in U and
!> not used. 4th order differences (2nd order for less than 5 k-points along
!> a direction).
module bee_intraband
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io, only: open_old
   implicit none
   private
   public :: intraband_setup, intraband_term, band_groups, overlap_volume

   integer :: ndir = 0
   integer,     allocatable :: nmesh(:), dirs(:), kp1(:,:), km1(:,:), kp2(:,:), km2(:,:)
   real(dp) :: avec(3,3) = 0.0_dp
   complex(dp), allocatable :: u1(:,:,:,:), u2(:,:,:,:)   ! (n,m,k,direction)

contains

   !> Groups of bands of the window: neighbouring bands (both occupied or both
   !> empty) whose smallest gap over the k mesh is below group_tol.
   subroutine band_groups(eps, nv, group)
      real(dp), intent(in)  :: eps(:,:)
      integer,  intent(in)  :: nv
      integer,  intent(out) :: group(:)
      integer :: l
      group(1) = 1
      do l = 2, size(group)
         group(l) = group(l-1)
         if (l == nv + 1 .or. minval(eps(l,:) - eps(l-1,:)) > group_tol) &
            group(l) = group(l) + 1
      end do
   end subroutine band_groups

   !> Read overlap_file and prepare the links within the groups.
   subroutine intraband_setup(nb, group)
      integer, intent(in) :: nb, group(:)
      complex(dp), allocatable :: s(:,:,:), sw(:,:,:)
      real(dp),    allocatable :: x(:)
      character(len=8) :: tag
      integer(i4) :: h(4), hd(2)
      integer(i4), allocatable :: kn(:)
      real(dp) :: smin, sv, y(14)
      integer  :: u, ios, d, k, lo, nf, g, i0, i1
      y = 0.0_dp
      if (ionode) then
         open(newunit=u, file=overlap_file, access='stream', form='unformatted', &
              status='old', action='read', iostat=ios)
         if (ios /= 0) call bee_error('intraband_setup', 'cannot open '//trim(overlap_file)// &
            ' (kernel run with kernels = ''overlap'')')
         read(u, iostat=ios) tag, h, avec
         if (ios /= 0 .or. tag /= 'BEEOVL01') call bee_error('intraband_setup', &
            trim(overlap_file)//' is not an overlap file')
         y(1:4) = real(h, dp)
         y(5:13) = reshape(avec, [9])
      end if
      call para_bcast(y)
      lo = nint(y(2)); nf = nint(y(3)); ndir = nint(y(4))
      avec = reshape(y(5:13), [3,3])
      if (nint(y(1)) /= nk) call bee_error('intraband_setup', trim(overlap_file)// &
                                           ' has another number of k-points')
      if (lo > band_min .or. lo + nf - 1 < band_max) call bee_error('intraband_setup', &
         trim(overlap_file)//' does not hold all bands band_min..band_max')
      allocate(nmesh(ndir), dirs(ndir), kp1(nk,ndir), km1(nk,ndir), kp2(nk,ndir), &
               km2(nk,ndir), u1(nb,nb,nk,ndir), u2(nb,nb,nk,ndir), kn(nk), x(nk+2))
      if (ionode) allocate(s(nf, nf, nk))
      smin = 2.0_dp
      do d = 1, ndir
         allocate(sw(nb, nb, nk))
         if (ionode) then
            read(u, iostat=ios) hd, kn, s
            if (ios /= 0) call bee_error('intraband_setup', trim(overlap_file)//' is truncated')
            x = [real(hd, dp), real(kn, dp)]
            i0 = band_min - lo
            sw = s(i0+1:i0+nb, i0+1:i0+nb, :)
         end if
         call para_bcast(x)
         call para_bcast_raw(sw, size(sw))
         dirs(d) = nint(x(1)); nmesh(d) = nint(x(2)); kp1(:,d) = nint(x(3:))
         do k = 1, nk
            km1(kp1(k,d), d) = k
         end do
         do k = 1, nk
            kp2(k,d) = kp1(kp1(k,d), d)
            km2(k,d) = km1(km1(k,d), d)
         end do
         u1(:,:,:,d) = zero
         do k = 1, nk
            i0 = 1
            do while (i0 <= nb)
               g = group(i0)
               i1 = i0
               do while (i1 < nb)
                  if (group(i1+1) /= g) exit
                  i1 = i1 + 1
               end do
               call unitary_part(sw(i0:i1, i0:i1, k), u1(i0:i1, i0:i1, k, d), sv)
               smin = min(smin, sv)
               i0 = i1 + 1
            end do
         end do
         do k = 1, nk
            u2(:,:,k,d) = matmul(u1(:,:,k,d), u1(:,:,kp1(k,d),d))
         end do
         deallocate(sw)
      end do
      if (ionode) then
         close(u)
         write(stdout,'(a,3(i0,1x))') ' motion within the bands: k mesh along the'// &
            ' periodic directions ', nmesh
         write(stdout,'(a,100i4)') '   groups of bands: ', group
         write(stdout,'(a,f7.4)') '   smallest singular value of the overlaps =', smin
         if (smin < 0.5_dp) write(stdout,'(a)') '   WARNING: overlaps far from'// &
            ' unitary: use a denser k mesh, a larger group_tol, or a window of bands'// &
            ' that does not cut touching bands'
      end if
   end subroutine intraband_setup

   !> d <- d + E . grad_k rho at k-point k; e in V/A, rho on all k-points.
   subroutine intraband_term(k, e, rho, d)
      integer,     intent(in)    :: k
      real(dp),    intent(in)    :: e(3)
      complex(dp), intent(in)    :: rho(:,:,:)
      complex(dp), intent(inout) :: d(:,:)
      real(dp) :: c
      integer  :: i
      do i = 1, ndir
         c = bohr_ang*dot_product(e, avec(:,dirs(i)))/(2.0_dp*pi)*nmesh(i)
         if (c == 0.0_dp) cycle
         if (nmesh(i) >= 5) then
            d = d + (c*2.0_dp/3.0_dp)*(from_plus(u1, kp1) - from_minus(u1, km1)) &
                  - (c/12.0_dp)*(from_plus(u2, kp2) - from_minus(u2, km2))
         else
            d = d + (0.5_dp*c)*(from_plus(u1, kp1) - from_minus(u1, km1))
         end if
      end do
   contains
      function from_plus(ul, kn) result(r)
         complex(dp), intent(in) :: ul(:,:,:,:)
         integer,     intent(in) :: kn(:,:)
         complex(dp) :: r(size(d,1), size(d,1))
         r = matmul(ul(:,:,k,i), matmul(rho(:,:,kn(k,i)), conjg(transpose(ul(:,:,k,i)))))
      end function from_plus
      function from_minus(ul, kn) result(r)
         complex(dp), intent(in) :: ul(:,:,:,:)
         integer,     intent(in) :: kn(:,:)
         complex(dp) :: r(size(d,1), size(d,1))
         integer :: q
         q = kn(k,i)
         r = matmul(conjg(transpose(ul(:,:,q,i))), matmul(rho(:,:,q), ul(:,:,q,i)))
      end function from_minus
   end subroutine intraband_term

   !> s = W S V^H -> q = W V^H; smin = smallest singular value.
   subroutine unitary_part(s, q, smin)
      complex(dp), intent(in)  :: s(:,:)
      complex(dp), intent(out) :: q(:,:)
      real(dp),    intent(out) :: smin
      complex(dp) :: a(size(s,1),size(s,1)), w(size(s,1),size(s,1)), &
                     vh(size(s,1),size(s,1)), work(8*size(s,1)+8)
      real(dp) :: sv(size(s,1)), rwork(5*size(s,1))
      integer  :: n, info
      n = size(s, 1)
      a = s
      call zgesvd('A', 'A', n, n, a, n, sv, w, n, vh, n, work, size(work), rwork, info)
      if (info /= 0) call bee_error('unitary_part', 'ZGESVD failed')
      q = matmul(w, vh)
      smin = sv(n)
   end subroutine unitary_part

   !> Cell volume (bohr^3) from overlap_file (after intraband_setup), else 0.
   real(dp) function overlap_volume() result(v)
      v = abs(avec(1,1)*(avec(2,2)*avec(3,3) - avec(3,2)*avec(2,3)) &
            - avec(2,1)*(avec(1,2)*avec(3,3) - avec(3,2)*avec(1,3)) &
            + avec(3,1)*(avec(1,2)*avec(2,3) - avec(2,2)*avec(1,3)))
   end function overlap_volume

end module bee_intraband
