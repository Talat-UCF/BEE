!> Local exchange-correlation kernels f_xc(n) = d^2 E_xc / dn^2 used to
!> build the electron-hole kernel matrices. All functions are pure and
!> elemental, in Hartree atomic units. Formulas are transcribed from the
!> original F_tr_kq_local.f; see docs/bee_subroutines.tex.
!> Arguments: n = density, np = density gradient term, npp = Laplacian
!> term (as stored in density.dat), nmin = density cut-off.
!> Only n <= 0 is guarded in PW91, PBE and PW92 (as in the original code,
!> where only the LDA part was cut at nmin), so old results are reproduced.
module bee_xc
   use bee_kinds
   implicit none
   private
   public :: fx_local, fx_lda, fx_gea, fx_pw91, fx_pbe, fc_pw92, xc_kernel

   real(dp), parameter :: third = 1.0_dp/3.0_dp

contains

   !> Dispatch by name: 'local','lda','gea','pw91','pbe','corr'.
   elemental function xc_kernel(name, n, np, npp, nmin) result(f)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: n, np, npp, nmin
      real(dp) :: f
      select case (name)
      case ('local'); f = fx_local()
      case ('lda');   f = fx_lda(n, nmin)
      case ('gea');   f = fx_gea(n, np, npp, nmin)
      case ('pw91');  f = fx_pw91(n, np, npp, nmin)
      case ('pbe');   f = fx_pbe(n, np, npp, nmin)
      case ('corr');  f = fc_pw92(n, nmin)
      case default;   f = 0.0_dp
      end select
   end function xc_kernel

   !> Contact (delta-function) model kernel, f = -4*pi.
   pure function fx_local() result(f)
      real(dp) :: f
      f = -4.0_dp*pi
   end function fx_local

   !> LDA exchange kernel, f_x = -(9 pi)^(-1/3) n^(-2/3).
   elemental function fx_lda(n, nmin) result(f)
      real(dp), intent(in) :: n, nmin
      real(dp) :: f
      f = 0.0_dp
      if (n > nmin) f = -(9.0_dp*pi)**(-third) * n**(-2.0_dp*third)
   end function fx_lda

   !> Reduced gradient s and Laplacian t, as defined in the original code.
   elemental subroutine reduced_st(n, np, npp, s, t)
      real(dp), intent(in)  :: n, np, npp
      real(dp), intent(out) :: s, t
      s = (1.0_dp/(4.0_dp*(3.0_dp*pi**2)**third)) * np/n**(4.0_dp*third)
      t = (1.0_dp/(16.0_dp*(3.0_dp*pi**2)**(2.0_dp*third))) &
          * npp/n**(5.0_dp*third)
   end subroutine reduced_st

   !> Gradient-expansion (GEA) exchange kernel.
   elemental function fx_gea(n, np, npp, nmin) result(f)
      real(dp), intent(in) :: n, np, npp, nmin
      real(dp) :: f, s, t
      f = 0.0_dp
      if (n <= nmin) return
      call reduced_st(n, np, npp, s, t)
      f = fx_lda(n, nmin) * (1.0_dp - (280.0_dp/81.0_dp)*s**2 &
                                    + (80.0_dp/27.0_dp)*t)
   end function fx_gea

   !> Common GGA assembly: f = fLDA F - 2 VLDA F'' G + ELDA F'''' G^2
   !>                          - ELDA F'' H
   elemental function gga_assemble(n, nmin, s, t, fs, fs2, fs4) result(f)
      real(dp), intent(in) :: n, nmin, s, t, fs, fs2, fs4
      real(dp) :: f, g, h, vx, ex
      g  = (1.0_dp/n)*(t - (4.0_dp/3.0_dp)*s**2)
      h  = (1.0_dp/n**2)*(-(8.0_dp/3.0_dp)*t + (44.0_dp/9.0_dp)*s**2)
      vx = -(3.0_dp/pi)**third * n**third
      ex = -(3.0_dp/4.0_dp)*(3.0_dp/pi)**third * n**(4.0_dp*third)
      f  = fx_lda(n, nmin)*fs - 2.0_dp*vx*fs2*g + ex*fs4*g**2 - ex*fs2*h
   end function gga_assemble

   !> PW91 exchange kernel (enhancement factor F(s) = A/B).
   elemental function fx_pw91(n, np, npp, nmin) result(f)
      real(dp), intent(in) :: n, np, npp, nmin
      real(dp) :: f, s, t, q, r, e
      real(dp) :: a, ap, app, appp, apppp, b, bp, bpp, bppp
      real(dp) :: fs, fs2, fs4
      real(dp), parameter :: c1 = 0.19645_dp, c2 = 7.79560_dp, &
                             c3 = 0.27430_dp, c4 = 0.15080_dp, c5 = 0.00400_dp
      f = 0.0_dp
      if (n <= 0.0_dp) return   ! original: only the LDA part is cut at nmin
      call reduced_st(n, np, npp, s, t)
      q = (c2*s)**2 + 1.0_dp
      r = c1*s*log(sqrt(q) + c2*s)
      e = exp(-100.0_dp*s**2)

      a     = 1.0_dp + r + (c3 - c4*e)*s**2
      ap    = c1/sqrt(q) + 2.0_dp*c3*s + (200.0_dp*s**3 - 2.0_dp*s)*c4*e
      app   = -(c1*c2**2*s/q**1.5_dp) + 2.0_dp*c3 &
              + (-(200.0_dp**2)*s**4 + 1000.0_dp*s**2 - 2.0_dp)*c4*e
      appp  = ((-2.0_dp*(c2*s)**2 + 1.0_dp)*c1*c2**2/q**2.5_dp) &
              + ((200.0_dp**3)*s**5 - 9.0_dp*(200.0_dp**2)*s**3 &
                 + 12.0_dp*200.0_dp*s)*c4*e
      apppp = ((6.0_dp*(c2*s)**2 - 9.0_dp)*c1*c2**2*s/q**3.5_dp) &
              + (-(200.0_dp**4)*s**6 + 14.0_dp*(200.0_dp**3)*s**4 &
                 - 39.0_dp*(200.0_dp**2)*s**2 + 12.0_dp*200.0_dp)*c4*e

      b     = 1.0_dp + r + c5*s**4
      bp    = c1/sqrt(q) + 4.0_dp*c5*s**3
      bpp   = -(c1*c2**2*s/q**1.5_dp) + 12.0_dp*c5*s**2
      bppp  = ((-2.0_dp*(c2*s)**2 + 1.0_dp)*c1*c2**2/q**2.5_dp) + 24.0_dp*c5*s

      fs  = a/b
      fs2 = (app*b**2 - 2.0_dp*ap*bp*b + 2.0_dp*a*bp**2 - a*bpp*b)/b**3
      fs4 = (apppp*b**4 - 4.0_dp*appp*b**3                               &
             - 6.0_dp*app*bpp*b**3 + 12.0_dp*app*bp*b**2                  &
             - 4.0_dp*ap*bppp*b**3                                        &
             + 12.0_dp*ap*bpp*bp*b**2 + 12.0_dp*ap*bpp*b**2               &
             - 24.0_dp*ap*bp**2*b - a*bppp*b**3                           &
             + 4.0_dp*a*bppp*bp*b**2 + 4.0_dp*a*bppp*b**2                 &
             + 6.0_dp*a*bpp**2*b**2 - 12.0_dp*a*bpp*bp**2*b               &
             - 24.0_dp*a*bpp*bp*b + 24.0_dp*a*bp**3)/b**5
      f = gga_assemble(n, nmin, s, t, fs, fs2, fs4)
   end function fx_pw91

   !> PBE exchange kernel (F(s) = 1 + kappa - kappa/(1 + mu s^2/kappa)).
   elemental function fx_pbe(n, np, npp, nmin) result(f)
      real(dp), intent(in) :: n, np, npp, nmin
      real(dp) :: f, s, t, c, a, ap, app, b, bp, bpp, fs, fs2, fs4
      real(dp), parameter :: beta = 0.066725_dp, kappa = 0.804_dp
      f = 0.0_dp
      if (n <= 0.0_dp) return   ! original: only the LDA part is cut at nmin
      call reduced_st(n, np, npp, s, t)
      c   = 4.0_dp*beta*pi**2/3.0_dp
      a   = 1.0_dp + (1.0_dp/kappa + 1.0_dp)*c*s**2
      ap  = (1.0_dp/kappa + 1.0_dp)*2.0_dp*c*s
      app = (1.0_dp/kappa + 1.0_dp)*2.0_dp*c
      b   = 1.0_dp + (c/kappa)*s**2
      bp  = (2.0_dp*c/kappa)*s
      bpp = (2.0_dp*c/kappa)
      fs  = a/b
      fs2 = (app*b**2 - 2.0_dp*ap*bp*b + 2.0_dp*a*bp**2 - a*bpp*b)/b**3
      fs4 = (-6.0_dp*app*bpp*b**3 + 12.0_dp*app*bp*b**2                  &
             + 12.0_dp*ap*bpp*bp*b**2 + 12.0_dp*ap*bpp*b**2               &
             - 24.0_dp*ap*bp**2*b + 6.0_dp*a*bpp**2*b**2                  &
             - 12.0_dp*a*bpp*bp**2*b - 24.0_dp*a*bpp*bp*b                 &
             + 24.0_dp*a*bp**3)/b**5
      f = gga_assemble(n, nmin, s, t, fs, fs2, fs4)
   end function fx_pbe

   !> PW92 correlation kernel (spin-unpolarised), chain rule in r_s.
   elemental function fc_pw92(n, nmin) result(f)
      real(dp), intent(in) :: n, nmin
      real(dp) :: f, rs, rsp, rspp, g, gp, gpp, d, ecp, ecpp
      real(dp), parameter :: a = 0.031091_dp, alpha1 = 0.2137_dp, &
           beta1 = 7.5957_dp, beta2 = 3.5876_dp, beta3 = 1.6382_dp, &
           beta4 = 0.49294_dp
      f = 0.0_dp
      if (n <= 0.0_dp .or. nmin < 0.0_dp) return   ! original had no cut-off
      rs   = (3.0_dp/(4.0_dp*pi))**third / n**third
      rsp  = -(1.0_dp/(36.0_dp*pi))**third / n**(4.0_dp*third)
      rspp = (4.0_dp/3.0_dp)*(1.0_dp/(36.0_dp*pi))**third / n**(7.0_dp*third)
      g   = beta1*sqrt(rs) + beta2*rs + beta3*rs**1.5_dp + beta4*rs**2
      gp  = 0.5_dp*beta1/sqrt(rs) + beta2 + 1.5_dp*beta3*sqrt(rs) &
            + 2.0_dp*beta4*rs
      gpp = -0.25_dp*beta1*rs**(-1.5_dp) + 0.75_dp*beta3/sqrt(rs) &
            + 2.0_dp*beta4
      d    = g**2 + a*g/2.0_dp
      ecp  = -2.0_dp*a*alpha1*log(1.0_dp + a/(2.0_dp*g)) &
             + a**2*(1.0_dp + alpha1*rs)*gp/d
      ecpp = a**2*(2.0_dp*alpha1*gp + (1.0_dp + alpha1*rs)*gpp)/d &
             - a**2*(1.0_dp + alpha1*rs)*(2.0_dp*g + a/2.0_dp)*gp**2/d**2
      f = ecpp*rsp**2 + ecp*rspp
   end function fc_pw92

end module bee_xc
