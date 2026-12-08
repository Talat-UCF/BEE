      program chargedensity

      implicit real*8 (a-z)

      integer*8 ::  n_G1,i,j,k,k1,k2,k3,l,i_b,n_omega_max,i_F,                      &
                    i1, i2, i3, i1p,i2p,i3p,                                        &
                    i1_shift1,i2_shift1,i3_shift1,                                  &
                    i1_shift2,i2_shift2,i3_shift2

      integer*8, parameter :: n_bands=27,n_k=16,n_v=9,n_c=10,             &
                n_1_max=10,n_2_max=10,n_3_max=50

      complex*16 ii, Cx, psi_x

      complex*16, dimension (n_k,n_bands,n_1_max,n_2_max,n_3_max) :: psi

      complex*16, dimension (n_1_max,n_2_max,n_3_max,n_1_max,n_2_max,n_3_max)   :: n_nonloc


      real*8, dimension (n_k,n_bands) :: E

      real*8, dimension (n_1_max,n_2_max,n_3_max) :: n, n_p, n_pp

      real*8, dimension (n_k) :: weight 

      real*8, dimension (3,3) :: A, B, n_l_pp

      character*100 :: text1,text2, text3,text4,text5,text6,             &
                       t1,t2,t3,t4,t5,t6,t7,t8,t9,t10,t11,t12,           &
                       k_a, kx,ky,kz,                                    &
                       t13,t14,t15,t16,k4,t17,t18
      external sub_inverse


      pi=4.0d0*datan(1.0d0)
      ii=dcmplx(0.0d0,1.0d0)
      Hartree=27.211d0
      a_B=0.52917d0
      k3=217

!     atomic units
!     defines the unit cell and calculates the volume and the mesh


      a1x= 5.989300000000000    
      a1y= 0.000000000000000    
      a1z= 0.000000000000000
   
      a2x=-2.994650000000000    
      a2y=5.186885950886506    
      a2z=0.000000000000000
    
      a3x=0.000000000000000    
      a3y= 0.000000000000000   
      a3z=34.335846702832868


       Volume= a1x*(a2y*a3z-a2z*a3y)                                     &
              -a1y*(a2x*a3z-a2z*a3x)                                     &
              +a1z*(a2x*a3y-a2y*a3x)
       write(*,*) Volume

       L1=dsqrt(a1x**2.0d0+a1y**2.0d0+a1z**2.0d0)
       L2=dsqrt(a2x**2.0d0+a2y**2.0d0+a2z**2.0d0)
       L3=dsqrt(a3x**2.0d0+a3y**2.0d0+a3z**2.0d0)

       delta_l1=L1/n_1_max 
       delta_l2=L2/n_2_max
       delta_l3=L3/n_3_max


       A(1,1)=a1x/L1
       A(1,2)=a2x/L2
       A(1,3)=a3x/L3

       A(2,1)=a1y/L1
       A(2,2)=a2y/L2
       A(2,3)=a3y/L3

       A(3,1)=a1z/L1
       A(3,2)=a2z/L2
       A(3,3)=a3z/L3


       call sub_inverse(A,B)


!     read the wave function

      open(1,File='psi.dat')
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


!     read the momentum weights

      open(1,File='weight.dat')
      do i=1,n_k
         read(1,*) kx,ky,kz,weight_x
         weight(i)=weight_x
         write(*,*) i,weight_x
       end do
      close(1)
      


!     calculates the charge density

      do i1=1,n_1_max
         do i2=1,n_2_max
            do i3=1,n_3_max
               n(i1,i2,i3)=0.0d0 
               do i=1,n_k
                  do j=1,n_v
              n(i1,i2,i3)=n(i1,i2,i3)+                                        &    
         +dcmplx(dreal(psi(i,j,i1,i2,i3)),-dimag(psi(i,j,i1,i2,i3)))          &
         *psi(i,j,i1,i2,i3)*weight(i)
                  end do
               end do
       write(*,*) i1,i2,i3,n(i1,i2,i3)
            end do
         end do
      end do

!     checks the number of electrons

      Ax=0.0d0
      do i1=1,n_1_max
         do i2=1,n_2_max
            do i3=1,n_3_max
              Ax=Ax+n(i1,i2,i3)
            end do
         end do
      end do      
  
      Ax=Volume*Ax/(n_1_max*n_2_max*n_3_max)

!     calculates the density gradients

      do i1=1,n_1_max
         i1_shift1=i1+1
         if(i1_shift1.eq.n_1_max+1) i1_shift1=1
         do i2=1,n_2_max
            i2_shift1=i2+1
            if(i2_shift1.eq.n_2_max+1) i2_shift1=1
            do i3=1,n_3_max
               i3_shift1=i3+1
               if(i3_shift1.eq.n_3_max+1) i3_shift1=1

            n_pl1=(n(i1_shift1,i2,i3)-n(i1,i2,i3))/delta_l1
            n_pl2=(n(i1,i2_shift1,i3)-n(i1,i2,i3))/delta_l2
            n_pl3=(n(i1,i2,i3_shift1)-n(i1,i2,i3))/delta_l3


            n_px=B(1,1)*n_pl1+B(2,1)*n_pl2+B(3,1)*n_pl3
            n_py=B(1,2)*n_pl1+B(2,2)*n_pl2+B(3,2)*n_pl3
            n_pz=B(1,3)*n_pl1+B(2,3)*n_pl2+B(3,3)*n_pl3

            n_p(i1,i2,i3)=dsqrt(n_px**2.0d0+n_py**2.0d0+n_pz**2.0d0)
            
            end do
         end do
      end do

! calculates the second derivative (nambla) of density

      do i1=1,n_1_max
         i1_shift1=i1+1
         if(i1_shift1.eq.n_1_max+1) i1_shift1=1
         i1_shift2=i1+2
         if(i1_shift2.eq.n_1_max+1) i1_shift2=1
         if(i1_shift2.eq.n_1_max+2) i1_shift2=2
         do i2=1,n_2_max
            i2_shift1=i2+1
            if(i2_shift1.eq.n_2_max+1) i2_shift1=1
            i2_shift2=i2+2
            if(i2_shift2.eq.n_2_max+1) i2_shift2=1
            if(i2_shift2.eq.n_2_max+2) i2_shift2=2
            do i3=1,n_3_max
               i3_shift1=i3+1
               if(i3_shift1.eq.n_3_max+1) i3_shift1=1
               i3_shift2=i3+2
               if(i3_shift2.eq.n_3_max+1) i3_shift2=1
               if(i3_shift2.eq.n_3_max+2) i3_shift2=2

      n_l_pp(1,1)=( n(i1_shift2,i2,i3)+n(i1,i2,i3)                                &
             -2.0d0*n(i1_shift1,i2,i3))/(delta_l1*delta_l1)
      n_l_pp(1,2)=( n(i1_shift1,i2_shift1,i3)+n(i1,i2,i3)                         &
             -n(i1_shift1,i2,i3)-n(i1,i2_shift1,i3))/(delta_l1*delta_l2)           
      n_l_pp(1,3)=( n(i1_shift1,i2,i3_shift1)+n(i1,i2,i3)                         &
             -n(i1_shift1,i2,i3)-n(i1,i2,i3_shift1))/(delta_l1*delta_l3)

      n_l_pp(2,1)=n_l_pp(1,2)
      n_l_pp(2,2)=( n(i1,i2_shift2,i3)+n(i1,i2,i3)                                &
             -2.0d0*n(i1,i2_shift1,i3))/(delta_l2*delta_l2)
      n_l_pp(2,3)=( n(i1,i2_shift1,i3_shift1)+n(i1,i2,i3)                         &
             -n(i1,i2_shift1,i3)-n(i1,i2,i3_shift1))/(delta_l2*delta_l3)

      n_l_pp(3,1)=n_l_pp(1,3)
      n_l_pp(3,2)=n_l_pp(2,3) 
      n_l_pp(3,3)=( n(i1,i2,i3_shift2)+n(i1,i2,i3)                                &
             -2.0d0*n(i1,i2,i3_shift1))/(delta_l3*delta_l3)

           
            n_pp_xx=0.0d0
            n_pp_yy=0.0d0
            n_pp_zz=0.0d0

            do i=1,3
               do j=1,3
               n_pp_xx=n_pp_xx+B(i,1)*B(j,1)*n_l_pp(i,j)
               n_pp_yy=n_pp_yy+B(i,2)*B(j,2)*n_l_pp(i,j)
               n_pp_zz=n_pp_zz+B(i,3)*B(j,3)*n_l_pp(i,j) 
               end do
            end do

           n_pp(i1,i2,i3)= n_pp_xx**2.0d0+ n_pp_yy**2.0d0+n_pp_zz**2.0d0

            end do
         end do
      end do



!     write density and derivatives


      open(1,File='density.dat')
      do i1=1,n_1_max
         do i2=1,n_2_max
            do i3=1,n_3_max
             
       write(1,*) n(i1,i2,i3), n_p(i1,i2,i3),n_pp(i1,i2,i3)
       write(*,*) n(i1,i2,i3), n_p(i1,i2,i3),n_pp(i1,i2,i3)

            end do
         end do
      end do
      close(1)


! writes the nonlocal density function

      open(1,File='density_nonloc.dat')
      do i1=1,n_1_max
         do i2=1,n_2_max
            do i3=1,n_3_max
               do i1p=1,n_1_max
                  do i2p=1,n_2_max
                     do i3p=1,n_3_max
       n_nonloc(i1,i2,i3,i1p,i2p,i3p)=0.0d0
               do i=1,n_k
                  do j=1,n_v
       n_nonloc(i1,i2,i3,i1p,i2p,i3p)=n_nonloc(i1,i2,i3,i1p,i2p,i3p)                &
       +psi(i,j,i1,i2,i3)                                                           &
      *dcmplx(dreal(psi(i,j,i1p,i2p,i3p)),-dimag(psi(i,j,i1p,i2p,i3p)))             &
       *weight(i) 
                  end do
               end do
       write(1,*) dreal(n_nonloc(i1,i2,i3,i1p,i2p,i3p))**2.0d0                      &
                 +dimag(n_nonloc(i1,i2,i3,i1p,i2p,i3p))**2.0d0
       write(*,*) 'n_nonloc',i1,i2,i3,i1,i2,i3,                                     &
                  dreal(n_nonloc(i1,i2,i3,i1p,i2p,i3p))**2.0d0                      &
                 +dimag(n_nonloc(i1,i2,i3,i1p,i2p,i3p))**2.0d0
                     end do
                  end do
               end do
            end do
         end do
      end do
      close(1)

      write(*,*) 'number of electrons=',Ax

      stop 
      end








      subroutine sub_inverse(A,B)
      implicit real*8 (a-z)
      integer*8 :: i,j 
      real*8, dimension (3,3) :: A, D, B

      det= A(1,1)*(A(2,2)*A(3,3)-A(2,3)*A(3,2))  &
          -A(1,2)*(A(2,1)*A(3,3)-A(2,3)*A(3,1))  &
          +A(1,3)*(A(2,1)*A(3,2)-A(2,2)*A(3,1))

      D(1,1)= (A(2,2)*A(3,3)-A(2,3)*A(3,2))
      D(1,2)=-(A(2,1)*A(3,3)-A(2,3)*A(3,1))
      D(1,3)= (A(2,1)*A(3,2)-A(2,2)*A(3,1))

      D(2,1)=-(A(1,2)*A(3,3)-A(1,3)*A(3,2))
      D(2,2)= (A(1,1)*A(3,3)-A(1,3)*A(3,1))
      D(2,3)=-(A(1,1)*A(3,2)-A(1,2)*A(3,1))

      D(3,1)= (A(1,2)*A(2,3)-A(1,3)*A(2,2))
      D(3,2)=-(A(1,1)*A(2,3)-A(1,3)*A(2,1))
      D(3,3)= (A(1,1)*A(2,2)-A(1,2)*A(2,1))

      do i=1,3
         do j=1,3 
            B(i,j)=D(j,i)/det
         end do
      end do

      return
      end 
