      program dmft
      implicit real*8 (a-z)

      integer*8 :: i,iiii,j,jjjj,k,k_site,i1,i2,j1,k1,l,m,l1,n1,m1,l2,n2,m2,i4,i_U,iter,k2,k3, lx,ly,lz


      integer*8, parameter :: n_w_max=50, n_eps_max=2000, n_site=57, n_orb=9,n_spin=2,                              &
                              n_e_min=2858, n_e_max=5716, n_eps_step=1
      real*8, parameter :: n_el=133.525901850010, delta_Sigma=0.1d0, delta_mu=0.000001, U_local=4.0d0, J_int=1.00d0, U_p=U_local-J_int, &
                           U_pp=U_local-2.0d0*J_int, delta_eps=0.015d0, alpha_U=1.0d0
       
      real*8, dimension (n_eps_max):: eps,dos_up, dos_down,x,y
      real*8, dimension (57):: Axx,nel

      real*8, dimension (n_site,n_orb,n_spin,n_eps_max) :: dos
      real*8, dimension (n_site,n_orb,n_spin) :: norm_orb


      complex*16 :: ii, n_x, d_x

      complex*16, dimension (n_site,n_orb*2,-n_w_max:n_w_max-1):: Sigma_1,Sigma_2, Sigma_3, G_loc

      complex*16, dimension (n_site,n_orb*2,-3*n_w_max:3*n_w_max):: G_MF

      complex*16, dimension (n_site,n_orb*2,n_orb*2,-n_w_max:n_w_max-1) :: Sigma_0

      real*8, dimension (n_site,n_orb*2):: density_0, density, n_shift!, Sigma_MF
      complex*16, dimension (n_site,n_orb*2)::Sigma_MF
 
      real*8, dimension (n_site,n_orb*2,n_orb*2):: A_Sigma, B_Sigma, D 

      real*8, dimension (n_orb*2,n_orb*2):: U

      real*8, dimension (n_site,n_orb,2):: state_weight

      external f_mu

      pi=4.0d0*atan(1.0d0)
      ii=dcmplx(0.0d0,1.0d0)

      delta_kx=pi/n_kx_max
      delta_ky=pi/n_ky_max
      delta_kz=pi/n_kz_max

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      do k1=1,n_site
         do i=1,n_orb
            do j=1,2
               state_weight(k1,i,j)=1.0d0
            end do
         end do
      end do


      do k1=1,40
         do i=1,5
            do j=1,2
!               state_weight(k1,i,j)=0.0d0
            end do
         end do
      end do


      do k1=41,56
         do i=1,5
            do j=1,2
!              state_weight(k1,i,j)=0.0d0
            end do
         end do
      end do


      do k1=41,56
         do i=7,9
            do j=1,2
!              state_weight(k1,i,j)=0.0d0
            end do
         end do
      end do

      do k1=57,57
         do i=7,9
            do j=1,2
!              state_weight(k1,i,j)=0.0d0
            end do
         end do
      end do
 
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      do i=1,n_orb
         do i1=1,2
            l1=(i1-1)*n_orb+i
         do j=1,n_orb
            do j1=1,2
               l2=(j1-1)*n_orb+j

               U(l1,l2)=0.0d0

               end do
            end do
         end do
      end do
   
!CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC




      open(1,File='../Total_DOS.dat')
      do k_site = 1,n_site   
            read(1,*)
         do i=1,n_eps_max
            read(1,*) eps(i),dos(k_site,6,1,i),        &
                             dos(k_site,7,1,i),        &
                             dos(k_site,8,1,i),        &
                             dos(k_site,9,1,i),        &
                             dos(k_site,1,1,i),        &
                             dos(k_site,2,1,i),        &
                             dos(k_site,3,1,i),        &
                             dos(k_site,4,1,i),        &
                             dos(k_site,5,1,i) 
         end do
         read(1,*)
         do i=1,n_eps_max
            read(1,*) eps(i),x6,x7,x8,x9,x1,x2,x3,x4,x5
                            
                             dos(k_site,6,2,i)=-x6
                             dos(k_site,7,2,i)=-x7
                             dos(k_site,8,2,i)=-x8        
                             dos(k_site,9,2,i)=-x9    
                             dos(k_site,1,2,i)=-x1
                             dos(k_site,2,2,i)=-x2
                             dos(k_site,3,2,i)=-x3
                             dos(k_site,4,2,i)=-x4
                             dos(k_site,5,2,i)=-x5


         end do
      end do
      close(1)




      do k1=1,n_site
         do i1=1,n_orb
            do i2=1,2
               do i=1,n_eps_max
!                  dos(k1,i1,i2,i)=state_weight(k1,i1,i2)*dos(k1,i1,i2,i)
               end do
            end do
         end do
      end do



      Ax=0.0d0
      do k1=1,n_site
         do i=1,n_orb
            do j=1,2
            l1=(j-1)*n_orb+i
            n_shift(k1,l1)=0.0d0
            do i1=1, n_eps_max
               n_shift(k1,l1)= n_shift(k1,l1)                       &
                              +0.5d0*dos(k1,i,j,i1)*delta_eps
               end do
               n_shift(k1,l1)=state_weight(k1,i,j)*n_shift(k1,l1)
               Ax=Ax+n_shift(k1,l1)
            end do
         end do
      end do


      open(1,File='norm')
      do k_site = 1,57
         do i1=1,n_orb
             do i2=1,2
             Ax=0.0d0
                do i=1,n_eps_max
            Ax=Ax+dos(k_site,i1,i2,i)*delta_eps
                end do
            write(1,*) k_site,i1,i2, Ax   
            end do
         end do
      end do
      close(1)


      Ax=0.0d0
      do k_site = 1,n_site
         do i1=1,n_orb
             do i2=1,2
                do i=1,n_eps_max
            Ax=Ax+dos(k_site,i1,i2,i)*delta_eps
                end do
            end do
         end do
      end do
      write(*,*) 'number of states',Ax


      Ax=0.0d0
      do k_site = 1,n_site
         do i1=1,n_orb
             do i2=1,2
                do i=1,1454
            Ax=Ax+dos(k_site,i1,i2,i)*delta_eps
                end do
            end do
         end do
      end do
      write(*,*) 'number of electrons', Ax 


      Ax=0.0d0
      do k_site = n_site,n_site
         do i1=1,n_orb
             do i2=1,2
                do i=1,1454
            Ax=Ax+dos(k_site,i1,i2,i)*delta_eps
                end do
            end do
         end do
      end do
      write(*,*) 'number of electrons on Fe', Ax

      

      Ax=0.0d0
      do k_site = 1,n_site
         do i1=1,n_orb
            do i=1,1454
            Ax=Ax+dos(k_site,i1,1,i)*delta_eps    &
                 -dos(k_site,i1,2,i)*delta_eps
            end do
         end do
      end do
      write(*,*) 'total magentization', Ax


      Ax=0.0d0
      do k_site = n_site,n_site
         do i1=1,n_orb
            do i=1,1454
            Ax=Ax+dos(k_site,i1,1,i)*delta_eps    &
                 -dos(k_site,i1,2,i)*delta_eps
            end do
         end do
      end do
      write(*,*) 'Fe magentization', Ax
!CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC  
      k_site=57

      open(1,File='dos_s_up_Fe')
      open(2,File='dos_p8_up_Fe')
      open(3,File='dos_p9_up_Fe')
      open(4,File='dos_p7_up_Fe')
      open(5,File='dos_d1_up_Fe')
      open(6,File='dos_d2_up_Fe')
      open(7,File='dos_d5_up_Fe')
      open(8,File='dos_d3_up_Fe')
      open(9,File='dos_d4_up_Fe')
      do i=1,n_eps_max
      write(1,*) eps(i),  dos(k_site,6,1,i) 
      write(2,*) eps(i),  dos(k_site,8,1,i)
      write(3,*) eps(i),  dos(k_site,9,1,i)
      write(4,*) eps(i),  dos(k_site,7,1,i)
      write(5,*) eps(i),  dos(k_site,1,1,i)
      write(6,*) eps(i),  dos(k_site,2,1,i)
      write(7,*) eps(i),  dos(k_site,5,1,i)
      write(8,*) eps(i),  dos(k_site,3,1,i)
      write(9,*) eps(i),  dos(k_site,4,1,i)
      end do
      close(9)
      close(8)
      close(7)
      close(6)
      close(5)
      close(4)
      close(3)
      close(2)
      close(1)


      open(1,File='dos_s_down_Fe')
      open(2,File='dos_p8_down_Fe')
      open(3,File='dos_p9_down_Fe')
      open(4,File='dos_p7_down_Fe')
      open(5,File='dos_d1_down_Fe')
      open(6,File='dos_d2_down_Fe')
      open(7,File='dos_d5_down_Fe')
      open(8,File='dos_d3_down_Fe')
      open(9,File='dos_d4_down_Fe')
      do i=1,n_eps_max
      write(1,*) eps(i),  -dos(k_site,6,2,i)
      write(2,*) eps(i),  -dos(k_site,8,2,i)
      write(3,*) eps(i),  -dos(k_site,9,2,i)
      write(4,*) eps(i),  -dos(k_site,7,2,i)
      write(5,*) eps(i),  -dos(k_site,1,2,i)
      write(6,*) eps(i),  -dos(k_site,2,2,i)
      write(7,*) eps(i),  -dos(k_site,5,2,i)
      write(8,*) eps(i),  -dos(k_site,3,2,i)
      write(9,*) eps(i),  -dos(k_site,4,2,i)
      end do
      close(9)
      close(8)
      close(7)
      close(6)
      close(5)
      close(4)
      close(3)
      close(2)
      close(1)    
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      temp=0.1d0



         do k1=1,n_site
          do i=1,n_orb
             do i1=1,2
                l1=(i1-1)*n_orb+i
                do k=-n_w_max, n_w_max-1

                  Sigma_1(k1,l1,k)=-ii*0.1d0
                  Sigma_2(k1,l1,k)=-ii*0.1d0

                end do
             end do
          end do
          end do


       
       do j=1,n_site  
          do n1=1,n_orb
             do m1=1,2
                l1=(m1-1)*n_orb+n1
                do k=-3*n_w_max, 3*n_w_max
                   omega=pi*temp*(2*k+1) 
                   G_MF(j,l1,k)=-ii/omega
                end do
             end do
          end do
       end do
 
      mu_1= 0.0d0
!CCCCCCCCCCCC start iterations CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      
      do iiii=0,0
         U_exp=4.0d0+(3.9d0/8.0d0)*iiii
         J_exp=0.25d0*U_exp

      do i=1,5
         do i1=1,2
            l1=(i1-1)*n_orb+i
         do j=1,5
            do j1=1,2
               l2=(j1-1)*n_orb+j

               U(l1,l2)=0.0d0

               if(i.eq.j.and.i1.ne.j1) U(l1,l2)=U_exp
               if(i.ne.j.and.i1.ne.j1) U(l1,l2)=U_exp-J_exp
               if(i.ne.j.and.i1.eq.j1) U(l1,l2)=U_exp-2.0d0*J_exp

               end do
            end do
         end do
      end do


        iter=0
 1                   iter=iter+1
               
!CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
!CCCCCCCCCCCCCCCCCCCCC calculate mu CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
!CCCCCCCCCCCCCCCCC invert G^-1 CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
!           open(1,File='Gl')                 
           write(*,*) 'G begin' 
           do j=1,n_site      
              do i=1,n_orb
                 do k2=1,2
                    l1=(k2-1)*n_orb+i
                    do k=-n_w_max,n_w_max-1
                       omega=temp*pi*(2*k+1)
                       G_loc(j,l1,k)=0.0d0
                       do i1=1, n_eps_max,n_eps_step
        G_loc(j,l1,k)=G_loc(j,l1,k)+(dos(j,i,k2,i1)/(ii*omega-eps(i1)+mu_1       &
                      -Sigma_1(j,l1,k)))*delta_eps*n_eps_step  
                       end do 
                    end do
                 end do
              end do
           end do

           open(1,File='Gw_Fe')
           do j=n_site,n_site
              do i=1,5
                 do k2=1,2
                    l1=(k2-1)*n_orb+i
                    do k=-n_w_max,n_w_max-1
                       omega=temp*pi*(2*k+1)
              write(1,*)  omega, G_loc(j,l1,k)           
                    end do
                 end do
              end do
           end do
           close(1)
           write(*,*) 'G ok'
!           close(1)
!CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC

!CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
!CCCCCCCCCCCCCCCCCCCCC calculate G_MF CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
           open(1,File='G_MF')
           do j=1,n_site
              do i=1,n_orb
                 do k2=1,2
                    l1=(k2-1)*n_orb+i
                    do k=-n_w_max,n_w_max-1       
                       G_MF(j,l1,k)=G_loc(j,l1,k)/(1.0d0+G_loc(j,l1,k)*Sigma_1(j,l1,k))
!                      write(*,*) j,l1,k, G_MF(j,l1,k)
                    end do
                 end do
              end do
           end do
           close(1)

!CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      do k1=1,n_site
         do i=1,n_orb
            do j=1,2
            l1=(j-1)*n_orb+i
            density_0(k1,l1)=0.0
            density(k1,l1)=0.0
               do k=-n_w_max, n_w_max-1
               density_0(k1,l1)=density_0(k1,l1)+temp*real(G_MF(k1,l1,k))
               density(k1,l1)=density(k1,l1)+temp*real(G_loc(k1,l1,k))
               end do

            density_0(k1,l1)=n_shift(k1,l1)+density_0(k1,l1)
            density(k1,l1)=n_shift(k1,l1)+density(k1,l1)
            end do
         end do
      end do


      do k1=1,n_site
         do i=1,n_orb
            do j=1,2
            l1=(j-1)*n_orb+i
             density_0(k1,l1)=state_weight(k1,i,j)*density_0(k1,l1)
             density(k1,l1)=state_weight(k1,i,j)*density(k1,l1)
         end do
         end do
      end do

      Ax=0.0d0
      do k1=1,57
         do i=1,9
            do j=1,2
            l1=(j-1)*n_orb+i
            Ax=Ax+density(k1,l1)
            end do
         end do
      end do
      write(*,*) 'total number of electrons',Ax
   

      Ax=0.0d0
      do k1=1,57
         do i=1,9
            j=1
            l1=(j-1)*n_orb+i
            j=2
            l2=(j-1)*n_orb+i

            Ax=Ax+density(k1,l1)-density(k1,l2)
         end do
      end do
      write(*,*) 'total magnetization',Ax



      Ax=0.0d0
      do k1=1,57
         do i=1,9
            do j=1,2
            Ax=Ax+state_weight(k1,i,j)
            end do
         end do
      end do
      write(*,*) 'number of available states', Ax



      Ax=0.0d0
      do k1=57,57
         do i=1,9
            do j=1,2
            l1=(j-1)*n_orb+i
            Ax=Ax+density(k1,l1)
            end do
         end do
      end do
      write(*,*) 'Fe number of electrons',Ax


      Ax=0.0d0
      do k1=57,57
         do i=1,9
            j=1
            l1=(j-1)*n_orb+i
            j=2
            l2=(j-1)*n_orb+i

            Ax=Ax+density(k1,l1)-density(k1,l2)
         end do
      end do
      write(*,*) 'Fe magnetization',Ax
!CCCCCCCCCCCCCCCCCCCCCCCCC IMPURITY SOLVER CCCCCCCCCCCCCCCCCCCCCCCCC
!CCCCCCCCCCCCCCCCCCCCCCCCC calculate Sigma_0 CCCCCCCCCCCCCCCCCCCCCCC
!      open(1,File='aaa')
      do j=n_site,n_site
      do k=-n_w_max, n_w_max-1
         do n1=1,n_orb
            do m1=1,2
               l1=(m1-1)*n_orb+n1

               do n2=1,n_orb
                  do m2=1,2
                     l2=(m2-1)*n_orb+n2

               Sigma_0(j,l1,l2,k)=0.0d0
               do k1=-n_w_max, n_w_max-1
                  do k2=-n_w_max, n_w_max-1
               Sigma_0(j,l1,l2,k)=Sigma_0(j,l1,l2,k)-(temp**2.0d0)*(U(l1,l2)**2.0d0)               &
                                           *G_MF(j,l1,k1)*G_MF(j,l2,k2)*G_MF(j,l2,k1+k2-k)
 
                  end do
               end do

!                 write(*,*) l1,l2,k, 'Sigma_0=', Sigma_0(j,l1,l2,k)    
!                   write(1,*) l1,l2,k, 'Sigma_0=', Sigma_0(j,l1,l2,k)
                  end do
               end do

            end do            
         end do
      end do
      end do
!      close(1)
!CCCCCCCCCCCCCCCCCCCCCC CALCULATE DENSITY CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
!CCCCCCCCCCCCCCCCCCCCCC CALCULATE DOUBLE OCCUPANCY CCCCCCCCCCCCCCCCCCCCCCCCC
      do k1=n_site,n_site
       do i=1,5
         do i1=1,2
            l1=(i1-1)*n_orb+i
            do j=1,n_orb
               do j1=1,2
                  l2=(j1-1)*n_orb+j
                  D(k1,l1,l2)=0.0d0
                  do k=-n_w_max, n_w_max-1
      D(k1,l1,l2)=D(k1,l1,l2)+temp*real(Sigma_1(k1,l1,k)*G_loc(k1,l1,k))
                  end do
                  U_inv=0.0d0
                  if(U(l1,l2).gt.0.0d0) U_inv=1.0d0/U(l1,l2)
                  D(k1,l1,l2)=U_inv*D(k1,l1,l2)
!                 write(*,*)D(k1,l1,l2)
               end do
            end do
         end do
      end do
      end do
      
!CCCCCCCCCCCCCCCCCCCCCCC calculate A,B CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC

      do k1=n_site,n_site
      do i=1,5
         do i1=1,2
            l1=(i1-1)*n_orb+i
            do j=1,n_orb
               do j1=1,2
                  l2=(j1-1)*n_orb+j

                  A_Sigma(k1,l1,l2)=0.0d0
                  if(l1.ne.l2)                                                                    &
                  A_Sigma(k1,l1,l2)=(density(k1,l1)*(1.0d0-2.0*density(k1,l1))+D(k1,l1,l2))       &
                                  /(density_0(k1,l1)*(1.0d0-density_0(k1,l1)))
              
                  B_Sigma(k1,l1,l2)=0.0d0
                   if(U(l1,l2).gt.0.0001d0)                                                       &
                   B_Sigma(k1,l1,l2)=(1.0d0-2.0*density(k1,l1))                                   &
                                  /(2.0d0*U(l1,l2)*density_0(k1,l1)*(1.0d0-density_0(k1,l1)))
!                  write(*,*) k1,l1,l2,A_Sigma(k1,l1,l2),B_Sigma(k1,l1,l2)
           
                    A_Sigma(k1,l1,l2)=1.0d0 

                    B_Sigma(k1,l1,l2)=0.0d0


                  end do
               end do
            end do
        end do
        end do
!CCCCCCCCCCCCCCCCCCC CALCULATE Sigma_2 CCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
          do k1=n_site,n_site
          do i=1,5
             do i1=1,2
                l1=(i1-1)*n_orb+i
                   Sigma_MF(k1,l1)=0.0d0
                   do j=1,n_orb
                      do j1=1,2
                         l2=(j1-1)*n_orb+j
                 Sigma_MF(k1,l1)=Sigma_MF(k1,l1)+U(l1,l2)*density(k1,l2)
!                 write(*,*)Sigma_MF(k1,l1),U(l1,l2),density(k1,l2)
                      end do
                   end do
                  write(*,*) density(k1,l1)
             end do
          end do
          end do

          do k1=n_site,n_site
             do i=1,5
             do i1=1,2        
                l1=(i1-1)*n_orb+i 
                do k=-n_w_max, n_w_max-1

                   n_x=0.0
                   d_x=0.0d0

                   do j=1,n_orb
                      do j1=1,2
                         l2=(j1-1)*n_orb+j

                         n_x=n_x+A_Sigma(k1,l1,l2)*Sigma_0(k1,l1,l2,k)
                         d_x=d_x-B_Sigma(k1,l1,l2)*Sigma_0(k1,l1,l2,k)

                     end do
                  end do

                  d_x=d_x+1.0
 
                    Sigma_2(k1,l1,k)=(n_x/d_x)
                    Sigma_2(k1,l1,k)=Sigma_MF(k1,l1)+alpha_U*Sigma_2(k1,l1,k)
                   end do 
                end do
                write(*,*) 'Sigma_2',i
             end do
          end do

!CCCCCCCCCCCCCCCCCCCCCCCCC check the convergence CCCCCCCCCCCCCCCCCCCC

      sum=0.0d0

      do k1=n_site,n_site
!      do i=1,n_orb
        do i=1,5

         do j=1,2 
            l1=(j-1)*n_orb+i
            do k=-n_w_max,n_w_max-1
               sum=sum+dabs(dreal(Sigma_2(k1,l1,k)-Sigma_1(k1,l1,k)))                   &
                      +dabs(dimag(Sigma_2(k1,l1,k)-Sigma_1(k1,l1,k)))                               
            end do
         end do 
      end do
      end do 


      weight=0.32d0
      if(sum.lt.1500.0d0) weight=0.2d0


!     call f_mu(n_w_max,temp,n_site,n_orb,eps,delta_eps,n_eps_max,dos,        &
!                n_el,Sigma_2,mu_1,mu_2)

      mu_2=mu_1
      write(*,*) 'mu_2=',mu_2, 'U_exp',U_exp,'iter=',iter
     



      sum_mu=dabs(mu_2-mu_1)
       

      if(sum.gt.delta_Sigma.or.sum_mu.gt.delta_mu) then

      do k1=n_site,n_site
         do i=1,5
            do j=1,2
               do k=-n_w_max,n_w_max-1
                  l1=(j-1)*n_orb+i
                  Sigma_1(k1,l1,k)=(1.0d0-weight)*Sigma_1(k1,l1,k)+weight*Sigma_2(k1,l1,k)
               end do
            end do
         end do
      end do
      write(*,*) 'sum=',sum, 'sum_mu=',sum_mu, 'U_exp=',U_exp

!        mu_1=mu_2
 
         goto 1

      else
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
         write(*,*) 'convergence achieved'       


         open(1,File='Sigma_MF_U4_mu')

         do k1=n_site,n_site
!         do i=1,n_orb
          do i=1,5

            do j=1,2
               l1=(j-1)*n_orb+i
  
        write(1,*)  k1,i,j,real(Sigma_MF(k1,l1)),dimag(Sigma_MF(k1,l1))
             end do
          end do
          end do
          close(1)



        
         open(1,File='Sigma_U4_mu')
       
         do k1=n_site,n_site
!         do i=1,n_orb
           do i=1,5

            do j=1,2
               l1=(j-1)*n_orb+i  
               do k=-n_w_max,n_w_max-1
                  omega=temp*pi*(2*k+1)
      
                  write(1,*)  k1,i,j,omega,real(Sigma_2(k1,l1,k)-Sigma_MF(k1,l1)),         &
                  dimag(Sigma_2(k1,l1,k)-Sigma_MF(k1,l1))
                                   
                  end do
             
             end do 
          end do
          end do 
          close(1)



      end if 


      end do
      write(*,*) 'U finished', U_exp

      write(*,*) 'done'
 
      stop
      end











       subroutine f_mu(n_w_max,temp,n_site,n_orb,eps,delta_eps,n_eps_max,dos,         &           
                      n_el,Sigma_1,mu_init,mu)
       implicit real*8 (a-z)
       integer*8 ::n_w_max,n_site,n_orb,n_eps_max,i,j,i1,j1,n_kx_max,n_ky_max,n_kz_max 
       real*8, dimension (n_eps_max):: eps
       real*8, dimension (n_site,n_orb,2,n_eps_max) :: dos

       complex*16, dimension (n_site,n_orb*2,-n_w_max:n_w_max-1):: Sigma_1

       external newton

       muacc=0.00001d0 

 
       call newton(n_w_max,temp,n_site,n_orb,eps,delta_eps,n_eps_max,dos,               &
                   n_el,Sigma_1,mu_init,muacc,mu)

        return
        end





        subroutine newton(n_w_max,temp,n_site,n_orb,eps,delta_eps,n_eps_max,dos,        &
                          n_el,Sigma_1,mu_init,muacc,mu)
 
        implicit real*8 (a-z)
        integer*8 :: n_w_max,n_site,n_orb,i,j,n_eps_max

        real*8, dimension (n_eps_max):: eps
        real*8, dimension (n_site,n_orb,2,n_eps_max) :: dos

        complex*16, dimension (n_site,n_orb*2,-n_w_max:n_w_max-1):: Sigma_1

        external funcd
        x1=mu_init
        j=0


 1      j=j+1

        call funcd(x1,n_w_max,temp,n_site,n_orb,eps,delta_eps,n_eps_max,dos,           &
                   n_el,Sigma_1,f,df)

        dx=f/df
        x2=x1-dx

        if(abs(x1-x2).gt.muacc) then
       write(*,*) 'newton',j, 'mu=',x2, 'delta_mu',abs(x1-x2)

           x1=0.999*x1+0.001*x2
           goto 1
        else
           mu=x2
!        if(mu.le.0.0) mu=-mu
        end if


        return
        end





        subroutine funcd(x1,n_w_max,temp,n_site,n_orb,eps,delta_eps,n_eps_max,dos,     &
                        n_el,Sigma_1,f,df)

        implicit real*8 (a-z)

        integer*8 ::n_w_max,n_site,n_orb,i,j,k,l,i1,j1,k1,l1,k2,n_eps_max 

        real*8, dimension (n_eps_max):: eps
        real*8, dimension (n_site,n_orb,2,n_eps_max) :: dos

        complex*16, dimension (n_site,n_orb*2,-n_w_max:n_w_max-1):: Sigma_1

        complex*16 :: ii

        pi=4.0d0*atan(1.0d0)
        ii=dcmplx(0.0d0,1.0d0)

!CCCCCCCCCCCCCCCCC invert G_upmu^-1 and make summation CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      
        f=0.0
        df=0.0

          do k1=1,n_site
          do i=1,n_orb

             do k2=1,2
              l1=(k2-1)*n_orb+i
              do k=-n_w_max,n_w_max-1
                 omega=temp*pi*(2*k+1)
                 do i1=1, n_eps_max
 
      f=f+(dos(k1,i,k2,i1)/(ii*omega-eps(i1)+x1                          &
           -Sigma_1(k1,l1,k)))*0.015d0
      df=df-(dos(k1,i,k2,i1)/((ii*omega-eps(i1)+x1-                       &
             Sigma_1(k1,l1,k))**2.0d0))*0.015d0 


                end do
              end do
            end do
         end do
!       write(*,*) 'site',k1
         end do 

!!       f=temp*f*delta_eps+143.54d0-n_el
!!        df=temp*df*delta_eps
        f=temp*f+0.5d0*155.675866650015-n_el
        df=temp*df
       write(*,*)f,df

!       write(*,*) 'f',f,'df',df
        return
       end
