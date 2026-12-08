!> Local exchange-correlation kernels f_xc(r) used to build the
!> electron-hole kernel matrices (Hartree atomic units).
!>
!> Arguments: n = density, gn = |grad n|, ln = Laplacian of n (as in
!> density.dat written by calculation = 'density'), nmin = cut-off:
!> every kernel is set to 0 where n <= nmin.
!>
!> xc_form = 'standard' (default)
!>   Reduced gradient and Laplacian with the usual definitions
!>     s = |grad n| / (2 (3 pi^2)^(1/3) n^(4/3))
!>     q = lap n    / (4 (3 pi^2)^(2/3) n^(5/3))
!>   For an exchange GGA, e_x = e_x^LDA(n) F(s), the kernel is
!>   f = d v_x / d n at fixed grad n and lap n, which gives
!>     f = f_x^LDA(n) [ F - s F' - 3 s^2 F'' - 4 s^3 F''' + 3 q F'' ]
!>   (derivation in docs/bee_subroutines.tex). It is exact for the
!>   gradient expansion and reduces to f_x^LDA for F = 1.
!>     GEA : F = 1 + (10/81) s^2           -> 1 - (70/81) s^2 + (20/27) q
!>     PW91: Perdew-Wang 1991 exchange enhancement factor
!>     PBE : F = 1 + kappa - kappa/(1 + mu s^2/kappa)
!>   corr: PW92 correlation kernel f_c = d^2 (n eps_c) / d n^2.
!> xc_form = 'legacy'
!>   The formulas of the original F_tr_kq_local.f, kept only to
!>   reproduce old results (see the LaTeX notes for what is wrong).
module bee_xc
   use bee_kinds
   implicit none
   private
   public :: xc_kernel, fx_local, fx_lda, gga_factor, fc_pw92

   real(dp), parameter :: third = 1.0_dp/3.0_dp

contains

   !> Dispatch by name: 'local','lda','gea','pw91','pbe','corr'.
   elemental function xc_kernel(name, form, n, gn, ln, nmin) result(f)
      character(len=*), intent(in) :: name, form
      real(dp), intent(in) :: n, gn, ln, nmin
      real(dp) :: f
      f = 0.0_dp
      if (name == 'local') then
         f = fx_local(); return
      end if
      if (n <= nmin) return
      if (form == 'legacy') then
         f = xc_legacy(name, n, gn, ln)
         return
      end if
      select case (name)
      case ('lda');               f = fx_lda(n)
      case ('gea', 'pw91', 'pbe'); f = fx_lda(n)*gga_factor(name, n, gn, ln)
      case ('corr');              f = fc_pw92(n)
      end select
   end function xc_kernel

   !> Contact (delta-function) model kernel, f = -4*pi.
   pure function fx_local() result(f)
      real(dp) :: f
      f = -4.0_dp*pi
   end function fx_local

   !> LDA exchange kernel, f_x = -(9 pi)^(-1/3) n^(-2/3) = d^2 e_x/dn^2.
   elemental function fx_lda(n) result(f)
      real(dp), intent(in) :: n
      real(dp) :: f
      f = -(9.0_dp*pi)**(-third) * n**(-2.0_dp*third)
   end function fx_lda

   !> f/f_LDA = F - s F' - 3 s^2 F'' - 4 s^3 F''' + 3 q F''.
   elemental function gga_factor(name, n, gn, ln) result(k)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: n, gn, ln
      real(dp) :: k, s, q, d(0:3)
      s = gn/(2.0_dp*(3.0_dp*pi**2)**third * n**(4.0_dp*third))
      q = ln/(4.0_dp*(3.0_dp*pi**2)**(2.0_dp*third) * n**(5.0_dp*third))
      select case (name)
      case ('gea');  d = enh_gea(s)
      case ('pw91'); d = enh_pw91(s)
      case ('pbe');  d = enh_pbe(s)
      case default;  d = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
      end select
      k = d(0) - s*d(1) - 3.0_dp*s**2*d(2) - 4.0_dp*s**3*d(3) + 3.0_dp*q*d(2)
   end function gga_factor

   !> Second-order gradient expansion, F = 1 + mu s^2, mu = 10/81.
   pure function enh_gea(s) result(d)
      real(dp), intent(in) :: s
      real(dp) :: d(0:3)
      real(dp), parameter :: mu = 10.0_dp/81.0_dp
      d = [1.0_dp + mu*s**2, 2.0_dp*mu*s, 2.0_dp*mu, 0.0_dp]
   end function enh_gea

   !> PBE exchange (Perdew, Burke, Ernzerhof 1996): F and 3 derivatives.
   pure function enh_pbe(s) result(d)
      real(dp), intent(in) :: s
      real(dp) :: d(0:3), dd
      real(dp), parameter :: kappa = 0.804_dp, mu = 0.2195149727645171_dp
      dd   = 1.0_dp + mu*s**2/kappa
      d(0) = 1.0_dp + kappa - kappa/dd
      d(1) = 2.0_dp*mu*s/dd**2
      d(2) = 2.0_dp*mu/dd**2 - 8.0_dp*mu**2*s**2/(kappa*dd**3)
      d(3) = -24.0_dp*mu**2*s/(kappa*dd**3) + 48.0_dp*mu**3*s**3/(kappa**2*dd**4)
   end function enh_pbe

   !> PW91 exchange (Perdew, Wang 1991): F = A/B and 3 derivatives,
   !> A = 1 + c1 s asinh(c2 s) + (c3 - c4 exp(-b s^2)) s^2,
   !> B = 1 + c1 s asinh(c2 s) + c5 s^4.
   pure function enh_pw91(s) result(d)
      real(dp), intent(in) :: s
      real(dp) :: d(0:3), a(0:3), b(0:3), r(0:3), g(0:3), qq, e
      real(dp), parameter :: c1 = 0.19645_dp, c2 = 7.7956_dp, c3 = 0.2743_dp, &
                             c4 = 0.1508_dp, c5 = 0.004_dp, bb = 100.0_dp
      qq = 1.0_dp + (c2*s)**2
      e  = exp(-bb*s**2)
      ! R = c1 s asinh(c2 s)
      r(0) = c1*s*asinh(c2*s)
      r(1) = c1*asinh(c2*s) + c1*c2*s/sqrt(qq)
      r(2) = c1*c2*(qq**(-0.5_dp) + qq**(-1.5_dp))
      r(3) = -c1*c2**3*s*(qq**(-1.5_dp) + 3.0_dp*qq**(-2.5_dp))
      ! g = s^2 exp(-b s^2)
      g(0) = s**2*e
      g(1) = e*(2.0_dp*s - 2.0_dp*bb*s**3)
      g(2) = e*(2.0_dp - 10.0_dp*bb*s**2 + 4.0_dp*bb**2*s**4)
      g(3) = e*(-24.0_dp*bb*s + 36.0_dp*bb**2*s**3 - 8.0_dp*bb**3*s**5)
      a = r - c4*g + [1.0_dp + c3*s**2, 2.0_dp*c3*s, 2.0_dp*c3, 0.0_dp]
      b = r + [1.0_dp + c5*s**4, 4.0_dp*c5*s**3, 12.0_dp*c5*s**2, 24.0_dp*c5*s]
      ! Leibniz rule on A = F B
      d(0) = a(0)/b(0)
      d(1) = (a(1) - d(0)*b(1))/b(0)
      d(2) = (a(2) - 2.0_dp*d(1)*b(1) - d(0)*b(2))/b(0)
      d(3) = (a(3) - 3.0_dp*d(2)*b(1) - 3.0_dp*d(1)*b(2) - d(0)*b(3))/b(0)
   end function enh_pw91

   !> PW92 correlation kernel (Perdew, Wang 1992, spin-unpolarised):
   !>   eps_c = -2 A (1 + a1 rs) ln[1 + 1/(2 A G)],
   !>   G = b1 rs^(1/2) + b2 rs + b3 rs^(3/2) + b4 rs^2,
   !>   f_c = d^2(n eps_c)/dn^2 = 2 eps_c' + n eps_c''  (' = d/dn).
   elemental function fc_pw92(n) result(f)
      real(dp), intent(in) :: n
      real(dp) :: f, rs, rsp, rspp, g, gp, gpp, x, xp, xpp, l, lp, lpp
      real(dp) :: p, pp, e1, e2, den, dn1, dn2
      real(dp), parameter :: a = 0.031091_dp, a1 = 0.21370_dp, &
           b1 = 7.5957_dp, b2 = 3.5876_dp, b3 = 1.6382_dp, b4 = 0.49294_dp
      rs   = (3.0_dp/(4.0_dp*pi*n))**third
      rsp  = -rs/(3.0_dp*n)
      rspp = 4.0_dp*rs/(9.0_dp*n**2)
      g   = b1*sqrt(rs) + b2*rs + b3*rs**1.5_dp + b4*rs**2
      gp  = 0.5_dp*b1/sqrt(rs) + b2 + 1.5_dp*b3*sqrt(rs) + 2.0_dp*b4*rs
      gpp = -0.25_dp*b1*rs**(-1.5_dp) + 0.75_dp*b3/sqrt(rs) + 2.0_dp*b4
      ! L = ln(1 + x), x = 1/(2 A G)
      x   = 1.0_dp/(2.0_dp*a*g)
      xp  = -x*gp/g
      xpp = x*(2.0_dp*gp**2/g**2 - gpp/g)
      l   = log(1.0_dp + x)
      lp  = xp/(1.0_dp + x)
      lpp = xpp/(1.0_dp + x) - xp**2/(1.0_dp + x)**2
      ! eps_c = P L, P = -2 A (1 + a1 rs)
      p  = -2.0_dp*a*(1.0_dp + a1*rs)
      pp = -2.0_dp*a*a1
      e1 = pp*l + p*lp                       ! d eps / d rs
      e2 = 2.0_dp*pp*lp + p*lpp              ! d^2 eps / d rs^2
      dn1 = e1*rsp                           ! d eps / d n
      dn2 = e2*rsp**2 + e1*rspp              ! d^2 eps / d n^2
      den = 2.0_dp*dn1 + n*dn2
      f = den
   end function fc_pw92

   ! ------------------------------------------------------------------
   !  Legacy formulas (xc_form = 'legacy'), transcribed from the
   !  original F_tr_kq_local.f. Not recommended: the GGA assembly does
   !  not reduce to the gradient expansion, PW91 is evaluated at s/2
   !  and the PW92 kernel misses the 2 d eps/dn term.
   ! ------------------------------------------------------------------
   elemental function xc_legacy(name, n, np, npp) result(f)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: n, np, npp
      real(dp) :: f
      select case (name)
      case ('lda');  f = fx_lda(n)
      case ('gea');  f = fx_gea_legacy(n, np, npp)
      case ('pw91'); f = fx_pw91_legacy(n, np, npp)
      case ('pbe');  f = fx_pbe_legacy(n, np, npp)
      case ('corr'); f = fc_pw92_legacy(n)
      case default;  f = 0.0_dp
      end select
   end function xc_legacy

   elemental subroutine reduced_st_legacy(n, np, npp, s, t)
      real(dp), intent(in)  :: n, np, npp
      real(dp), intent(out) :: s, t
      s = (1.0_dp/(4.0_dp*(3.0_dp*pi**2)**third)) * np/n**(4.0_dp*third)
      t = (1.0_dp/(16.0_dp*(3.0_dp*pi**2)**(2.0_dp*third))) &
          * npp/n**(5.0_dp*third)
   end subroutine reduced_st_legacy

   elemental function fx_gea_legacy(n, np, npp) result(f)
      real(dp), intent(in) :: n, np, npp
      real(dp) :: f, s, t
      call reduced_st_legacy(n, np, npp, s, t)
      f = fx_lda(n) * (1.0_dp - (280.0_dp/81.0_dp)*s**2 + (80.0_dp/27.0_dp)*t)
   end function fx_gea_legacy

   elemental function gga_assemble_legacy(n, s, t, fs, fs2, fs4) result(f)
      real(dp), intent(in) :: n, s, t, fs, fs2, fs4
      real(dp) :: f, g, h, vx, ex
      g  = (1.0_dp/n)*(t - (4.0_dp/3.0_dp)*s**2)
      h  = (1.0_dp/n**2)*(-(8.0_dp/3.0_dp)*t + (44.0_dp/9.0_dp)*s**2)
      vx = -(3.0_dp/pi)**third * n**third
      ex = -(3.0_dp/4.0_dp)*(3.0_dp/pi)**third * n**(4.0_dp*third)
      f  = fx_lda(n)*fs - 2.0_dp*vx*fs2*g + ex*fs4*g**2 - ex*fs2*h
   end function gga_assemble_legacy

   elemental function fx_pw91_legacy(n, np, npp) result(f)
      real(dp), intent(in) :: n, np, npp
      real(dp) :: f, s, t, q, r, e
      real(dp) :: a, ap, app, appp, apppp, b, bp, bpp, bppp, fs, fs2, fs4
      real(dp), parameter :: c1 = 0.19645_dp, c2 = 7.79560_dp, &
                             c3 = 0.27430_dp, c4 = 0.15080_dp, c5 = 0.00400_dp
      call reduced_st_legacy(n, np, npp, s, t)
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
      f = gga_assemble_legacy(n, s, t, fs, fs2, fs4)
   end function fx_pw91_legacy

   elemental function fx_pbe_legacy(n, np, npp) result(f)
      real(dp), intent(in) :: n, np, npp
      real(dp) :: f, s, t, c, a, ap, app, b, bp, bpp, fs, fs2, fs4
      real(dp), parameter :: beta = 0.066725_dp, kappa = 0.804_dp
      call reduced_st_legacy(n, np, npp, s, t)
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
      f = gga_assemble_legacy(n, s, t, fs, fs2, fs4)
   end function fx_pbe_legacy

   elemental function fc_pw92_legacy(n) result(f)
      real(dp), intent(in) :: n
      real(dp) :: f, rs, rsp, rspp, g, gp, gpp, d, ecp, ecpp
      real(dp), parameter :: a = 0.031091_dp, alpha1 = 0.2137_dp, &
           beta1 = 7.5957_dp, beta2 = 3.5876_dp, beta3 = 1.6382_dp, &
           beta4 = 0.49294_dp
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
   end function fc_pw92_legacy

end module bee_xc
