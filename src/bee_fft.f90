!> Fast Fourier transform used by the TDDFT spectra. Own implementation
!> (iterative radix-2 Cooley-Tukey), written for BEE so that the package
!> contains no third-party code with an incompatible licence.
module bee_fft
   use bee_kinds
   implicit none
   private
   public :: fft_radix2, next_pow2, time_to_frequency, fft_many

contains

   !> Smallest power of 2 >= n.
   pure integer function next_pow2(n)
      integer, intent(in) :: n
      next_pow2 = 1
      do while (next_pow2 < n)
         next_pow2 = 2*next_pow2
      end do
   end function next_pow2

   !> In-place DFT of length n = 2^m:
   !>   z(j) <- sum_l z(l) exp(isign * 2 pi i j l / n),  j, l = 0..n-1
   subroutine fft_radix2(z, isign)
      complex(dp), intent(inout) :: z(0:)
      integer,     intent(in)    :: isign
      integer :: n, i, j, k, m, len2
      complex(dp) :: t, w, wl
      n = size(z)
      if (n < 2) return
      if (iand(n, n - 1) /= 0) error stop 'fft_radix2: length is not 2^m'
      j = 0                                   ! bit-reversal permutation
      do i = 0, n - 2
         if (i < j) then
            t = z(i); z(i) = z(j); z(j) = t
         end if
         k = n/2
         do while (k <= j)
            j = j - k; k = k/2
         end do
         j = j + k
      end do
      len2 = 1                                ! butterflies
      do while (len2 < n)
         wl = exp(cmplx(0.0_dp, isign*pi/len2, dp))
         do i = 0, n - 1, 2*len2
            w = (1.0_dp, 0.0_dp)
            do m = 0, len2 - 1
               t = w*z(i + m + len2)
               z(i + m + len2) = z(i + m) - t
               z(i + m) = z(i + m) + t
               w = w*wl
            end do
         end do
         len2 = 2*len2
      end do
   end subroutine fft_radix2

   !> nv simultaneous DFTs of length n = 2^m along the second index:
   !>   a(i,j) <- sum_l a(i,l) exp(isign * 2 pi i (j-1)(l-1) / n)
   !> (Stockham autosort, no bit reversal; w is work space).
   subroutine fft_many(a, w, nv, n, isign)
      integer,     intent(in)    :: nv, n, isign
      complex(dp), intent(inout) :: a(nv,0:n-1), w(nv,0:n-1)
      integer     :: half, l, s, j, k
      logical     :: in_a
      real(dp)    :: c, si
      if (iand(n, n - 1) /= 0) error stop 'fft_many: length is not 2^m'
      half = n/2
      l = half; s = 1; in_a = .true.
      do while (l >= 1)
         do j = 0, l - 1
            c = cos(pi*j/l); si = isign*sin(pi*j/l)
            do k = 0, s - 1
               if (in_a) then
                  call butterfly(a(1,k+j*s), a(1,k+j*s+half), w(1,k+2*j*s), w(1,k+2*j*s+s))
               else
                  call butterfly(w(1,k+j*s), w(1,k+j*s+half), a(1,k+2*j*s), a(1,k+2*j*s+s))
               end if
            end do
         end do
         in_a = .not. in_a
         l = l/2; s = 2*s
      end do
      if (.not. in_a) a = w
   contains
      subroutine butterfly(x, y, p, q)
         complex(dp), intent(in)  :: x(nv), y(nv)
         complex(dp), intent(out) :: p(nv), q(nv)
         real(dp) :: dr, di
         integer  :: i
         do i = 1, nv
            dr = real(x(i)) - real(y(i)); di = aimag(x(i)) - aimag(y(i))
            p(i) = x(i) + y(i)
            q(i) = cmplx(dr*c - di*si, dr*si + di*c, dp)
         end do
      end subroutine butterfly
   end subroutine fft_many

   !> F(w_j) = dt sum_l f(t_l) exp(i w_j t_l), w_j = 2 pi j/(n_pad dt),
   !> j = 0..n_pad/2, with the signal zero-padded to a power of 2 and an
   !> optional Hann window ('hann').
   subroutine time_to_frequency(f, dt, window, fw, dw)
      real(dp),                 intent(in)  :: f(:), dt
      character(len=*),         intent(in)  :: window
      complex(dp), allocatable, intent(out) :: fw(:)
      real(dp),                 intent(out) :: dw
      complex(dp), allocatable :: z(:)
      integer :: n, np, l
      n  = size(f)
      np = next_pow2(n)
      allocate(z(0:np-1))
      z = zero
      do l = 1, n
         z(l-1) = f(l)
         if (window == 'hann') z(l-1) = z(l-1) * &
            0.5_dp*(1.0_dp - cos(2.0_dp*pi*(l-1)/real(max(n-1,1), dp)))
      end do
      call fft_radix2(z, +1)
      dw = 2.0_dp*pi/(np*dt)
      allocate(fw(0:np/2))
      fw = dt*z(0:np/2)
   end subroutine time_to_frequency

end module bee_fft
