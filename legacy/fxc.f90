      program dmft
      implicit real*8 (a-z)
      integer*8 :: i,j,k,i1,j1,k1,i2,k2,j2,l,m,i4,i_U,iter,k3, i_orb,j_spin

      integer*8, parameter :: n_w_max=6000, n_eps_max=263,  n_orb=5, n_shift=0, &                                     
                             n_spin= 2

      real*8, parameter :: delta_eps=0.1d0, delta=0.1, a_MF=1.0, a_SR=1.0, a_SI=1.0d0 !a_SR, a_SI are zero for DFT+U. 


      complex*16 :: ii

      complex*16, dimension (n_orb,n_spin,-5*n_w_max:5*n_w_max):: Sigma, G_loc,G_loc_0
      complex*16, dimension (4,4,-2*n_w_max:2*n_w_max):: chi_0, chi, f_xc
      complex*16, dimension (-2*n_w_max:2*n_w_max):: chi_0_tot, chi_tot, f_xc_tot



      real*8, dimension (n_orb,n_spin):: norm_orb
 

      real*8, dimension (-5*n_w_max:5*n_w_max):: omega
!      real*8, dimension (n_orb*2) :: norm

        real*8 :: norm


      real*8, dimension (n_eps_max):: eps
      real*8, dimension (n_orb,n_spin,n_eps_max) :: dos

      complex*16, dimension (n_orb,n_spin):: Sigma_MF
  
         


      pi=4.0d0*atan(1.0d0)
      ii=dcmplx(0.0d0,1.0d0)


      delta_omega=0.01d0        


!ccccccccccccccccccc read free dos cccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccc define free spectrum cccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccc define free spectrum cccccccccccccccccccccccccccccccccccc
!ccccccccccccccccccc define free spectrum cccccccccccccccccccccccccccccccccccc

      open(1,File='Ni_dos_qs')
!      read(1,*)
      do i=1,n_eps_max
      read(1,*) eps(i),x,y, dos(1,1,i), dos(1,2,i),   &
                dos(2,1,i), dos(2,2,i),               &
                dos(3,1,i), dos(3,2,i),               &
                dos(4,1,i), dos(4,2,i),               &
                dos(5,1,i), dos(5,2,i)
      end do
      close(1)
!CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
!CCCCCCCCCCCCC read Sigma CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
         open(1,File='Sigma_MF_U2_nw_300')
         do i=1,n_orb
            do j=1,2
                  read(1,*)  k2,i2,j2
                  read(1,*)  x,y
                  Sigma_MF(i,j)=dcmplx(x,y)
                  write(*,*) k1,l1,Sigma_MF(i,j)     
             end do
          end do
          close(1)
      
      k1=1 

         open(1,file='Sigma_total.out')
         do i_orb=1,n_orb
            do j_spin=1,2
               do i=1,2*n_w_max
    
             read(1,*) omega(i-n_w_max-1), SR, SI
             SI = -abs(SI)
             Sigma(i_orb,j_spin,i-n_w_max-1)=                     &
                     dcmplx(a_SR*SR,a_SI*SI)!+a_MF*Sigma_MF(l1)
               enddo
            end do
         end do
      close(1)

      delta_omega=omega(2)-omega(1)
!CCCCCCCCCCCCCCCCCCCCC calculate G_loc CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
       do k=-5*n_w_max,5*n_w_max
          do i_orb=1,n_orb
             do j_spin=1,2
           omega(k)=delta_omega*k
           G_loc_0(i_orb,j_spin,k)=0.0d0
           G_loc(i_orb,j_spin,k)=0.0d0
           if(k.ne.0) G_loc(i_orb,j_spin,k)=1.0d0/omega(k)
           if(k.ne.0) G_loc_0(i_orb,j_spin,k)=1.0d0/omega(k)
             end do
          end do 
       end do  

       mu= 0.202d0!28.88d0-13.638-15.0433395279564 real part of sigma_MF
       mu0 =0.0d0!13.638d0
      

         do i_orb=1,n_orb
             do j_spin=1,2
                do k=-n_w_max,n_w_max-1

                    G_loc(i_orb,j_spin,k)=0.0d0
                    G_loc_0(i_orb,j_spin,k)=0.0d0

             do i1=1,n_eps_max

                 G_loc(i_orb,j_spin,k)=G_loc(i_orb,j_spin,k)                               &
                                      +(dos(i_orb,j_spin,i1)/(omega(k)+mu-eps(i1)     &
                                      -Sigma(i_orb,j_spin,k)+delta*ii))*(eps(2)-eps(1))



                  G_loc_0(i_orb,j_spin,k)=G_loc_0(i_orb,j_spin,k)             &
                                                +(dos(i_orb,j_spin,i1)/(omega(k)     &
                                                 +mu0-eps(i1)+delta*ii))*(eps(2)-eps(1))

                  If (i_orb .eq. 5 .and. j_spin .eq. 2) then
                  G_loc(i_orb,j_spin,k)=G_loc(3,2,k)
                end if

             end do
               
             end do
          end do
       end do 

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

       do i=1,4
          do j=1,4
             do k=-n_w_max,n_w_max-1
                chi(i,j,k)=0.0d0
                chi_0(i,j,k)=0.0d0
                f_xc(i,j,k)=0.0d0 
             end do       
          end do
       end do



       do k=-n_w_max,n_w_max-1
           chi(1,1,k)=0.0d0
           chi_0(1,1,k)=0.0d0
           chi(2,3,k)=0.0d0
           chi_0(2,3,k)=0.0d0
           chi(3,2,k)=0.0d0
           chi_0(3,2,k)=0.0d0
           chi(4,4,k)=0.0d0
           chi_0(4,4,k)=0.0d0


!           do k1=-n_w_max/50.0d0,n_w_max/50.0d0-1
            do k1= 0, n_w_max-1
               do i1=1,n_orb

            chi(1,1,k)=chi(1,1,k)+G_loc(i1,1,k+k1)*G_loc(i1,1,k1)
            chi_0(1,1,k)=chi_0(1,1,k)+G_loc_0(i1,1,k+k1)*G_loc_0(i1,1,k1)

            chi(2,3,k)=chi(2,3,k)+G_loc(i1,2,k+k1)*G_loc(i1,1,k1)
            chi_0(2,3,k)=chi_0(2,3,k)+G_loc_0(i1,2,k+k1)*G_loc_0(i1,1,k1)


            chi(3,2,k)=chi(3,2,k)+G_loc(i1,1,k+k1)*G_loc(i1,2,k1)
            chi_0(3,2,k)=chi_0(3,2,k)+G_loc_0(i1,1,k+k1)*G_loc_0(i1,2,k1)

            chi(4,4,k)=chi(4,4,k)+G_loc(i1,2,k+k1)*G_loc(i1,2,k1)
            chi_0(4,4,k)=chi_0(4,4,k)+G_loc_0(i1,2,k+k1)*G_loc_0(i1,2,k1)

              end do 
           end do

           chi(1,1,k)=chi(1,1,k)*delta_omega*(1.0d0/(2.0d0*pi))
           chi_0(1,1,k)=chi_0(1,1,k)*delta_omega*(1.0d0/(2.0d0*pi))
           f_xc(1,1,k)=(1.0d0/chi_0(1,1,k))-(1.0d0/chi(1,1,k))


           chi(2,3,k)=chi(2,3,k)*delta_omega*(1.0d0/(2.0d0*pi))
           chi_0(2,3,k)=chi_0(2,3,k)*delta_omega*(1.0d0/(2.0d0*pi))
           f_xc(3,2,k)=(1.0d0/chi_0(2,3,k))-(1.0d0/chi(2,3,k))


           chi(3,2,k)=chi(3,2,k)*delta_omega*(1.0d0/(2.0d0*pi))
           chi_0(3,2,k)=chi_0(3,2,k)*delta_omega*(1.0d0/(2.0d0*pi))
           f_xc(2,3,k)=(1.0d0/chi_0(3,2,k))-(1.0d0/chi(3,2,k))


           chi(4,4,k)=chi(4,4,k)*delta_omega*(1.0d0/(2.0d0*pi))
           chi_0(4,4,k)=chi_0(4,4,k)*delta_omega*(1.0d0/(2.0d0*pi))
           f_xc(4,4,k)=(1.0d0/chi_0(4,4,k))-(1.0d0/chi(4,4,k))

           chi_tot(k)=chi(1,1,k)+chi(4,4,k)
           chi_0_tot(k)=chi_0(1,1,k)+chi_0(4,4,k)
           f_xc_tot(k)=(1.0d0/chi_0_tot(k))-(1.0d0/chi_tot(k))

        end do







       open(1,File='fxc_11')
       open(2,File='fxc_23')
       open(3,File='fxc_32')
       open(4,File='fxc_44') 
       open(5,File='fxc_tot')

       do k=-n_w_max,n_w_max-1
        
           write(1,*) omega(k), dreal(f_xc(1,1,k)), dimag(f_xc(1,1,k))
           write(2,*) omega(k), dreal(f_xc(2,3,k)), dimag(f_xc(2,3,k))
           write(3,*) omega(k), dreal(f_xc(3,2,k)), dimag(f_xc(3,2,k))
           write(4,*) omega(k), dreal(f_xc(4,4,k)), dimag(f_xc(4,4,k)) 
           write(5,*) omega(k), dreal(f_xc_tot(k)), dimag(f_xc_tot(k))

        end do

        close(5)
        close(4)
        close(3)
        close(2)
        close(1)

         stop
         end
       
