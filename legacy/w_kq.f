      program generation
      implicit real a-z
      integer n_G,n_G1,n_bands,n_k,i,j,k,k1,k2,k3,l, i_b,n_omega_max,
     1        i_F,n_v,n_c,
     1        n_1_max,n_2_max,n_3_max, i1, i2, i3, i1p,i2p,i3p
      parameter(n_G=5387,n_bands=21,n_k=217,n_v=9,n_c=10,
     1          n_1_max=10,n_2_max=10,n_3_max=50) 
      complex*16 ii,Cx, C_G(n_k,n_bands,n_G),
     1                  C_G_conj(n_k,n_bands,n_G),
     1           psi(n_k,n_bands,n_1_max,n_2_max,n_3_max),
     1 dx,dy,dz, d_x(n_bands,n_bands),d_y(n_bands,n_bands),
     1 d_z(n_bands,n_bands),P_x, nk(n_k,n_1_max,n_2_max,n_3_max),
     1 W(n_1_max,n_2_max,n_3_max,n_k),W_kq(n_k,n_k),Wx,psi_x
      real*8 G_x(n_G), G_y(n_G),G_z(n_G),E(n_k,n_bands),
     1       n(n_1_max,n_2_max,n_3_max)
      character*100 text1,text2,
     1              text3,
     1              text4,text5,text6,
     1              t1,t2,t3,t4,t5,t6,t7,t8,t9,t10,t11,t12,
     1              k_a, kx,ky,kz,
     1              t13,t14,t15,t16,k4,t17,t18



      pi=4.0d0*datan(1.0d0)
      ii=dcmplx(0.0d0,1.0d0)
      Hartree=27.211d0
      a_B=0.52917d0
      k3=217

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



      do i1=1,n_1_max
         v1=(1.0d0/n_1_max)*i1
         do i2=1,n_2_max
            v2=(1.0d0/n_2_max)*i2
            do i3=1,n_3_max
               v3=(1.0d0/n_3_max)*i3
               W(i1,i2,i3,k3)=0.0d0
               do i1p=1,n_1_max
                  v1p=(1.0d0/n_1_max)*i1p
                  do i2p=1,n_2_max
                     v2p=(1.0d0/n_2_max)*i2p
                     do i3p=1,n_3_max
                        v3p=(1.0d0/n_3_max)*i3p

          rx=v1*a1x+v2*a2x+v3*a3x
          ry=v1*a1y+v2*a2y+v3*a3y
          rz=v1*a1z+v2*a2z+v3*a3z
         
          rxp=v1p*a1x+v2p*a2x+v3p*a3x
          ryp=v1p*a1y+v2p*a2y+v3p*a3y
          rzp=v1p*a1z+v2p*a2z+v3p*a3z

          rl=dsqrt((rx-rxp)**2.0d0+(ry-ryp)**2.0d0+(rz-rzp)**2.0d0)
 

          fxc=0.0d0
          if(i1.ne.i1p.or.i2.ne.i2p.or.i3.ne.i3p) then
          fxc=1.0d0/rl

        W(i1,i2,i3,k3)=W(i1,i2,i3,k3)
     1               +fxc*(dreal(psi(k3,n_c,i1p,i2p,i3p))**2.0d0
     1               +dimag(psi(k3,n_c,i1p,i2p,i3p))**2.0d0)
            end if
                end do
               end do
              end do
              write(*,*) 'W',i1,i2,i3
              end do
             end do
            end do


        do i=1,n_k
         do j=1,n_k
         Wx=0.0d0
         do i1=1,n_1_max
            do i2=1,n_2_max
               do i3=1,n_3_max
         Wx=Wx
     1 +dcmplx(dreal(psi(i,n_c,i1,i2,i3)),-dimag(psi(i,n_c,i1,i2,i3)))   
     1         *psi(j,n_c,i1,i2,i3)
     1         *W(i1,i2,i3,k3)
               end do
            end do
          end do
         W_kq(i,j)=Wx*(Volume*Volume/(n_1_max*n_1_max
     1             *n_2_max*n_2_max*n_3_max*n_3_max))

         write(*,*) i,j,'W=',W_kq(i,j)
      end do
      end do

cccccccccccccccccccc add diagonal part cccccccccccccccccccccccccccccccccccc


      open(1,File='W_kq.dat')
         do i=1,n_k
            do j=1,n_k
         do i1=1,n_1_max
            do i2=1,n_2_max
               do i3=1,n_3_max

         W_kq(i,j)=W_kq(i,j)
     1        +2.0d0*pi*((3.0d0/(4.0d0*pi))**(2.0d0/3.0d0))
     1        *((Volume/(n_1_max*n_2_max*n_3_max))**(5.0d0/3.0d0))
     1   *dcmplx(dreal(psi(i,n_c,i1,i2,i3)),-dimag(psi(i,n_c,i1,i2,i3)))
     1        *psi(j,n_c,i1,i2,i3)
     1        *(dreal(psi(k3,n_c,i1,i2,i3))**2.0d0
     1               +dimag(psi(k3,n_c,i1,i2,i3))**2.0d0)
               end do
            end do
          end do
         write(1,*) i,j,W_kq(i,j)
         write(*,*) i,j,'W=',W_kq(i,j)
      end do
      end do
      close(1)

      stop 
      end
