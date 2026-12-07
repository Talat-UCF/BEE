      program generation
      implicit real*8 a-z
      integer*8 n_G,n_G1,n_bands,n_k,i,j,k,k1,k2,k3,l, i_b,n_omega_max,
     1        i_F,n_v,n_c,
     1        n_1_max,n_2_max,n_3_max, i1, i2, i3, i1p,i2p,i3p
      parameter(n_G=5387,n_bands=21,n_k=217,n_v=9,n_c=10,
     1          n_1_max=10,n_2_max=10,n_3_max=50) 
      complex*16 ii,Cx, C_G(n_k,n_bands,n_G),
     1                  C_G_conj(n_k,n_bands,n_G),
     1           psi(n_k,n_bands,n_1_max,n_2_max,n_3_max),
     1 dx,dy,dz, d_x(n_bands,n_bands),d_y(n_bands,n_bands),
     1 d_z(n_bands,n_bands),P_x, nk(n_k,n_1_max,n_2_max,n_3_max),
     1 F_kq_local(n_k,n_k),F_kq_LDA(n_k,n_k),F_kq_GEA(n_k,n_k),
     1 F_kq_PW91(n_k,n_k),F_kq_PBE(n_k,n_k),F_kq_c(n_k,n_k),
     1 Wx,psi_x
      real*8 G_x(n_G), G_y(n_G),G_z(n_G),E(n_k,n_bands),
     1       n(n_1_max,n_2_max,n_3_max),
     1       n_p(n_1_max,n_2_max,n_3_max),
     1       n_pp(n_1_max,n_2_max,n_3_max)
      character*100 text1,text2,
     1              text3,
     1              text4,text5,text6,
     1              t1,t2,t3,t4,t5,t6,t7,t8,t9,t10,t11,t12,
     1              k_a, kx,ky,kz,
     1              t13,t14,t15,t16,k4,t17,t18
      external sub_fx_local, sub_fx_LDA, sub_fx_GEA, sub_fx_PW91, 
     1         sub_fx_PBE, sub_fc


      pi=4.0d0*datan(1.0d0)
      ii=dcmplx(0.0d0,1.0d0)
      Hartree=27.211d0
      a_B=0.52917d0
      k3=217

      n_min=0.000000000001d0

c     atomic units

      a1x=6.010300000000000    
      a1y=0.000000000000000    
      a1z=0.000000000000000
      a2x=-3.005150000000000    
      a2y=5.205072484365981    
      a2z=0.000000000000000
      a3x=0.000000000000000    
      a3y=0.000000000000000   
      a3z=34.358456938800003


       Volume= a1x*(a2y*a3z-a2z*a3y)
     1        -a1y*(a2x*a3z-a2z*a3x)
     1        +a1z*(a2x*a3y-a2y*a3x)
       write(*,*) Volume


      open(1,File='../../1_wf/psi_10_10_50.dat')
        do i=1,n_k
           do j=1,n_c
              do i1=1,n_1_max
                 do i2=1,n_2_max
                    do i3=1,n_3_max
                     read(1,*) psi_x
                     psi(i,j,i1,i2,i3)=psi_x
                     write(*,*) i,j,i1,i2,i3,psi(i,j,i1,i2,i3)
                    end do
                 end do
             end do
          end do
       end do
      close(1)

      open(1,File='../../1_wf/density.dat')
      do i1=1,n_1_max
         do i2=1,n_2_max
            do i3=1,n_3_max
               read(1,*) n(i1,i2,i3), n_p(i1,i2,i3),n_pp(i1,i2,i3)
            end do
         end do
      end do
      close(1)

      open(1,File='F_tr_kq_localx.dat')
      open(2,File='F_tr_kq_LDAx.dat')
      open(3,File='F_tr_kq_GEAx.dat')
      open(4,File='F_tr_kq_PW91x.dat')
      open(5,File='F_tr_kq_PBEx.dat')
      open(6,File='F_tr_kq_corr.dat')

         do i=1,n_k
            do j=1,n_k
          
            F_kq_local(i,j)=0.0d0
            F_kq_LDA(i,j)=0.0d0
            F_kq_GEA(i,j)=0.0d0
            F_kq_PW91(i,j)=0.0d0 
            F_kq_PBE(i,j)=0.0d0
            F_kq_c(i,j)=0.0d0

         do i1=1,n_1_max
            do i2=1,n_2_max
               do i3=1,n_3_max

         nx=n(i1,i2,i3)
         nx_p=n_p(i1,i2,i3)
         nx_pp=n_pp(i1,i2,i3)

         call sub_fx_local(nx,fx_local)         
         call sub_fx_LDA(nx,n_min,fx_LDA)
         call sub_fx_GEA(nx,nx_p,nx_pp,n_min,fx_GEA)
         call sub_fx_PW91(nx,nx_p,nx_pp,n_min,fx_PW91)
         call sub_fx_PBE(nx,nx_p,nx_pp,n_min,fx_PBE)
         call sub_fc(nx,fcorr)


       F_kq_local(i,j)=F_kq_local(i,j)
     1 +dcmplx(dreal(psi(i,n_c,i1,i2,i3)),-dimag(psi(i,n_c,i1,i2,i3)))
     1 *psi(k3,n_v,i1,i2,i3)
     1 *fx_local
     1 *psi(j,n_c,i1,i2,i3)
     1 *dcmplx(dreal(psi(k3,n_v,i1,i2,i3)),-dimag(psi(k3,n_v,i1,i2,i3)))


       F_kq_LDA(i,j)=F_kq_LDA(i,j)
     1 +dcmplx(dreal(psi(i,n_c,i1,i2,i3)),-dimag(psi(i,n_c,i1,i2,i3)))
     1 *psi(k3,n_v,i1,i2,i3)
     1 *fx_LDA
     1 *psi(j,n_c,i1,i2,i3)
     1 *dcmplx(dreal(psi(k3,n_v,i1,i2,i3)),-dimag(psi(k3,n_v,i1,i2,i3)))

       F_kq_GEA(i,j)=F_kq_GEA(i,j)
     1 +dcmplx(dreal(psi(i,n_c,i1,i2,i3)),-dimag(psi(i,n_c,i1,i2,i3)))
     1 *psi(k3,n_v,i1,i2,i3)
     1 *fx_GEA
     1 *psi(j,n_c,i1,i2,i3)
     1 *dcmplx(dreal(psi(k3,n_v,i1,i2,i3)),-dimag(psi(k3,n_v,i1,i2,i3)))

       F_kq_PW91(i,j)=F_kq_PW91(i,j)
     1 +dcmplx(dreal(psi(i,n_c,i1,i2,i3)),-dimag(psi(i,n_c,i1,i2,i3)))
     1 *psi(k3,n_v,i1,i2,i3)
     1 *fx_PW91
     1 *psi(j,n_c,i1,i2,i3)
     1 *dcmplx(dreal(psi(k3,n_v,i1,i2,i3)),-dimag(psi(k3,n_v,i1,i2,i3)))

       F_kq_PBE(i,j)=F_kq_PBE(i,j)
     1 +dcmplx(dreal(psi(i,n_c,i1,i2,i3)),-dimag(psi(i,n_c,i1,i2,i3)))
     1 *psi(k3,n_v,i1,i2,i3)
     1 *fx_PBE
     1 *psi(j,n_c,i1,i2,i3)
     1 *dcmplx(dreal(psi(k3,n_v,i1,i2,i3)),-dimag(psi(k3,n_v,i1,i2,i3)))

       F_kq_c(i,j)=F_kq_c(i,j)
     1 +dcmplx(dreal(psi(i,n_c,i1,i2,i3)),-dimag(psi(i,n_c,i1,i2,i3)))
     1 *psi(k3,n_v,i1,i2,i3)
     1 *fcorr
     1 *psi(j,n_c,i1,i2,i3)
     1 *dcmplx(dreal(psi(k3,n_v,i1,i2,i3)),-dimag(psi(k3,n_v,i1,i2,i3)))

               end do
            end do
          end do

      F_kq_local(i,j)=F_kq_local(i,j)*(Volume/(n_1_max*n_2_max*n_3_max))
      F_kq_LDA(i,j)=F_kq_LDA(i,j)*(Volume/(n_1_max*n_2_max*n_3_max))
      F_kq_GEA(i,j)=F_kq_GEA(i,j)*(Volume/(n_1_max*n_2_max*n_3_max))
      F_kq_PW91(i,j)=F_kq_PW91(i,j)*(Volume/(n_1_max*n_2_max*n_3_max))
      F_kq_PBE(i,j)=F_kq_PBE(i,j)*(Volume/(n_1_max*n_2_max*n_3_max))
      F_kq_c(i,j)=F_kq_c(i,j)*(Volume/(n_1_max*n_2_max*n_3_max))



         write(1,*) i,j,F_kq_local(i,j)
         write(2,*) i,j,F_kq_LDA(i,j)
         write(3,*) i,j,F_kq_GEA(i,j)
         write(4,*) i,j,F_kq_PW91(i,j)
         write(5,*) i,j,F_kq_PBE(i,j)
         write(6,*) i,j,F_kq_c(i,j)

        write(*,*) i,j,'F=',F_kq_local(i,j),F_kq_LDA(i,j),F_kq_GEA(i,j)
        write(*,*)          F_kq_PW91(i,j),F_kq_PBE(i,j),F_kq_c(i,j)
      end do
      end do
      close(6)
      close(5)
      close(4)
      close(3)
      close(2)
      close(1)

      stop 
      end



      subroutine sub_fx_local(n,fx_local)
      implicit real*8 a-z
      pi=4.0d0*datan(1.0d0)

      fx_local=-4.0d0*pi
      return
      end

      

      subroutine sub_fx_LDA(n,n_min,fx_LDA)
      implicit real*8 a-z
      pi=4.0d0*datan(1.0d0)

      fx_LDA=0.0d0
         if(n.gt.n_min)
     1   fx_LDA=-((9.0d0*pi)**(-1.0d0/3.0d0))
     1            *(n**(-2.0d0/3.0d0))

      return
      end




      subroutine sub_fx_GEA(n,n_p,n_pp,n_min,fx_GEA)
      implicit real*8 a-z
      pi=4.0d0*datan(1.0d0)


      s=(1.0d0/(4.0d0*((3.0d0*(pi**2.0d0))**(1.0d0/3.0d0))))
     1  *n_p/(n**(4.0d0/3.0d0))
      t=(1.0d0/(16.0d0*((3.0d0*(pi**2.0d0))**(2.0d0/3.0d0))))
     1  *n_pp/(n**(5.0d0/3.0d0))

      fx_GEA=0.0d0
         if(n.gt.n_min)
     1   fx_GEA=-((9.0d0*pi)**(-1.0d0/3.0d0))
     1          *(n**(-2.0d0/3.0d0))*(1.0d0-(280.0d0/81.0d0)*(s**2.0d0)
     1            +(80.0d0/27.0d0)*t)

      return
      end


      subroutine sub_fx_PW91(n,n_p,n_pp,n_min,fx_PW91)
      implicit real*8 a-z
      pi=4.0d0*datan(1.0d0)
    
      a1=0.19645d0
      a2=7.79560d0
      a3=0.27430d0
      a4=0.15080d0
      a5=0.00400d0
 
      s=(1.0d0/(4.0d0*((3.0d0*(pi**2.0d0))**(1.0d0/3.0d0))))
     1  *n_p/(n**(4.0d0/3.0d0))
      t=(1.0d0/(16.0d0*((3.0d0*(pi**2.0d0))**(2.0d0/3.0d0))))
     1  *n_pp/(n**(5.0d0/3.0d0))

      G=(1.0d0/n)*(t-(4.0d0/3.0d0)*(s**2.0d0))
      H=(1.0d0/(n**2.0d0))*(-(8.0d0/3.0d0)*t+(44.0d0/9.0d0)*(s**2.0d0))  

      fx_LDA=0.0d0
         if(n.gt.n_min)
     1   fx_LDA=-((9.0d0*pi)**(-1.0d0/3.0d0))
     1            *(n**(-2.0d0/3.0d0))
      Vx_LDA=-((3.0d0/pi)**(1.0d0/3.0d0))
     1            *(n**(1.0d0/3.0d0))
      Ex_LDA=-(3.0d0/4.0d0)*((3.0d0/pi)**(1.0d0/3.0d0))
     1            *(n**(4.0d0/3.0d0))

      A=1.0d0+a1*s*dlog(dsqrt((a2*s)**2.0d0+1.0d0)+a2*s)
     1  +(a3-a4*dexp(-100.0d0*(s**2.0d0)))*(s**2.0d0)
      A_p=(a1/dsqrt((a2*s)**2.0d0+1.0d0))+2.0d0*a3*s
     1  +(200.0d0*(s**3.0d0)-2.0d0*s)*a4*dexp(-100.0d0*(s**2.0d0))
      A_pp=-(a1*(a2**2.0d0)*s/(((a2*s)**2.0d0+1.0d0)**(3.0d0/2.0d0)))
     1  +2.0d0*a3+(-(200.0d0**2.0d0)*(s**4.0d0)
     1          +1000.0d0*(s**2.0d0)-2.0d0)*a4*dexp(-100.0d0*(s**2.0d0))  
      A_ppp=((-2.0d0*((a2*s)**2.0d0)+1.0d0)*a1*(a2**2.0d0)
     1      /(((a2*s)**2.0d0+1.0d0)**(5.0d0/2.0d0)))
     1  +((200.0d0**3.0d0)*(s**5.0d0)-9.0d0*(200.0d0**2.0d0)*(s**3.0d0)
     1          +12.0d0*200.0d0*s)*a4*dexp(-100.0d0*(s**2.0d0))
      A_pppp=((6.0d0*((a2*s)**2.0d0)-9.0d0)*a1*(a2**2.0d0)*s
     1      /(((a2*s)**2.0d0+1.0d0)**(7.0d0/2.0d0)))
     1 +(-(200.0d0**4.0d0)*(s**6.0d0)+14.0d0*(200.0d0**3.0d0)*(s**4.0d0)
     1 -39.0d0*(200.0d0**2.0d0)*(s**2.0d0)
     1          +12.0d0*200.0d0)*a4*dexp(-100.0d0*(s**2.0d0))

 
      B=1.0d0+a1*s*dlog(dsqrt((a2*s)**2.0d0+1.0d0)+a2*s)+a5*(s**4.0d0)
      B_p=(a1/dsqrt((a2*s)**2.0d0+1.0d0))+4.0d0*a5*(s**3.0d0)
      B_pp=-(a1*(a2**2.0d0)*s/(((a2*s)**2.0d0+1.0d0)**(3.0d0/2.0d0)))
     1     +12.0d0*a5*(s**2.0d0)
      B_ppp=((-2.0d0*(a2*s)**2.0d0+1.0d0)*a1*(a2**2.0d0)
     1      /(((a2*s)**2.0d0+1.0d0)**(5.0d0/2.0d0)))
     1      +24.0d0*a5*s
      B_pppp=((6.0d0*((a2*s)**2.0d0)-9.0d0)*a1*(a2**2.0d0)*s
     1       /(((a2*s)**2.0d0+1.0d0)**(7.0d0/2.0d0)))
     1       +24.0d0*a5

      F=A/B
      F_pp=(B**(-3.0d0))*(A_pp*(B**2.0d0)-2.0d0*A_p*B_p*B
     1                    +2.0d0*A*(B_p**2.0d0)-A*B_pp*B)
      F_pppp=(B**(-5.0d0))*(A_pppp*(B**4.0d0)-4.0d0*A_ppp*(B**3.0d0)
     1   -6.0d0*A_pp*B_pp*(B**3.0d0)+12.0d0*A_pp*B_p*(B**2.0d0)
     1   -4.0d0*A_p*B_ppp*(B**3.0d0)
     1   +12.0d0*A_p*B_pp*B_p*(B**2.0d0)+12.0d0*A_p*B_pp*(B**2.0d0)
     1   -24.0d0*A_p*(B_p**2.0d0)*B-A*B_ppp*(B**3.0d0)
     1   +4.0d0*A*B_ppp*B_p*(B**2.0d0)+4.0d0*A*B_ppp*(B**2.0d0)
     1   +6.0d0*A*(B_pp**2.0d0)*(B**2.0d0)-12.0d0*A*B_pp*(B_p**2.0d0)*B
     1   -24.0d0*A*B_pp*B_p*B+24.0d0*A*(B_p**3.0d0)
     1                   )

      fx_PW91=fx_LDA*F-2.0d0*Vx_LDA*F_pp*G+Ex_LDA*F_pppp*(G**2.0d0)
     1         -Ex_LDA*F_pp*H
      return
      end




      subroutine sub_fx_PBE(n,n_p,n_pp,n_min,fx_PBE)
      implicit real*8 a-z
      pi=4.0d0*datan(1.0d0)

      beta=0.066725d0
      kappa=0.804
   

      s=(1.0d0/(4.0d0*((3.0d0*(pi**2.0d0))**(1.0d0/3.0d0))))
     1  *n_p/(n**(4.0d0/3.0d0))
      t=(1.0d0/(16.0d0*((3.0d0*(pi**2.0d0))**(2.0d0/3.0d0))))
     1  *n_pp/(n**(5.0d0/3.0d0))

      G=(1.0d0/n)*(t-(4.0d0/3.0d0)*(s**2.0d0))
      H=(1.0d0/(n**2.0d0))*(-(8.0d0/3.0d0)*t+(44.0d0/9.0d0)*(s**2.0d0))

      fx_LDA=0.0d0
         if(n.gt.n_min)
     1   fx_LDA=-((9.0d0*pi)**(-1.0d0/3.0d0))
     1            *(n**(-2.0d0/3.0d0))
      Vx_LDA=-((3.0d0/pi)**(1.0d0/3.0d0))
     1            *(n**(1.0d0/3.0d0))
      Ex_LDA=-(3.0d0/4.0d0)*((3.0d0/pi)**(1.0d0/3.0d0))
     1            *(n**(4.0d0/3.0d0))

      A=1.0d0
     1  +((1.0d0/kappa)+1.0d0)*(4.0d0*beta*(pi**2.0d0)/3.0d0)*(s**2.0d0)
      A_p=((1.0d0/kappa)+1.0d0)*(8.0d0*beta*(pi**2.0d0)/3.0d0)*s     
      A_pp=((1.0d0/kappa)+1.0d0)*(8.0d0*beta*(pi**2.0d0)/3.0d0)

      B=1.0d0+(4.0d0*beta*(pi**2.0d0)/(3.0d0*kappa))*(s**2.0d0)
      B_p=(8.0d0*beta*(pi**2.0d0)/(3.0d0*kappa))*s
      B_pp=(8.0d0*beta*(pi**2.0d0)/(3.0d0*kappa))

      F=A/B
      F_pp=(B**(-3.0d0))*(A_pp*(B**2.0d0)-2.0d0*A_p*B_p*B
     1                    +2.0d0*A*(B_p**2.0d0)-A*B_pp*B)
      F_pppp=(B**(-5.0d0))*(
     1   -6.0d0*A_pp*B_pp*(B**3.0d0)+12.0d0*A_pp*B_p*(B**2.0d0)
     1   +12.0d0*A_p*B_pp*B_p*(B**2.0d0)+12.0d0*A_p*B_pp*(B**2.0d0)
     1   -24.0d0*A_p*(B_p**2.0d0)*B+6.0d0*A*(B_pp**2.0d0)*(B**2.0d0)
     1   -12.0d0*A*B_pp*(B_p**2.0d0)*B
     1   -24.0d0*A*B_pp*B_p*B+24.0d0*A*(B_p**3.0d0)
     1                      )

      fx_PBE=fx_LDA*F-2.0d0*Vx_LDA*F_pp*G+Ex_LDA*F_pppp*(G**2.0d0)
     1         -Ex_LDA*F_pp*H
      return
      end




      subroutine sub_fc(n,fcorr)
      implicit real*8 a-z
      pi=4.0d0*datan(1.0d0)

      A=0.031091d0
      alpha1=0.2137d0
      beta1=7.5957d0
      beta2=3.5876d0
      beta3=1.6382d0
      beta4=0.49294d0 

      rs=((3.0d0/(4.0d0*pi))**(1.0d0/3.0d0))/(n**(1.0d0/3.0d0))
      rs_p=-((1.0d0/(36.0d0*pi))**(1.0d0/3.0d0))/(n**(4.0d0/3.0d0))
      rs_pp=(4.0d0/3.0d0)
     1      *((1.0d0/(36.0d0*pi))**(1.0d0/3.0d0))/(n**(7.0d0/3.0d0))

      g=beta1*(rs**(1.0d0/2.0d0))+beta2*rs
     1  +beta3*(rs**(3.0d0/2.0d0))+beta4*(rs**2.0d0)
      g_p=(1.0d0/2.0d0)*beta1*(rs**(-1.0d0/2.0d0))+beta2
     1    +(3.0d0/2.0d0)*beta3*(rs**(1.0d0/2.0d0))+2.0d0*beta4*rs
      g_pp=-(1.0d0/4.0d0)*beta1*(rs**(-3.0d0/2.0d0))
     1     +(3.0d0/4.0d0)*beta3*(rs**(-1.0d0/2.0d0))+2.0d0*beta4

      ec_p=-2.0d0*A*alpha1*dlog(1.0d0+(A/(2.0d0*g)))
     1     +((A**2.0d0)*(1.0d0+alpha1*rs)*g_p
     1      /(g**2.0d0+(A*g/2.0d0))
     1       ) 
      
      ec_pp=((A**2.0d0)*(2.0d0*alpha1*g_p+(1.0d0+alpha1*rs)*g_pp)
     1      /(g**2.0d0+(A*g/2.0d0))
     1   -((A**2.0d0)*(1.0d0+alpha1*rs)*(2.0d0*g+(A/2.0d0))*(g_p**2.0d0)
     1    /((g**2.0d0+(A*g/2.0d0))**2.0d0)))

      fcorr=ec_pp*(rs_p**2.0d0)+ec_p*rs_pp 

      return
      end
