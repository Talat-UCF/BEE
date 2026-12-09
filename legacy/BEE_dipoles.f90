      program dipoles

      implicit real*8 (a-z)

      integer*8 :: i, i1, i2, i3, i4, j, j1, j2, j_spin, k, k1, k2, k3, p, p1, p2, p3, l, i_b

      integer*8, parameter :: n_G_old=32135,n_G=278,                                                                       &
                              n_G_x_max=n_G**(1.0d0/3.0d0), n_G_y_max=n_G**(1.0d0/3.0d0),n_G_z_max=n_G**(1.0d0/3.0d0),   &
                              n_bands=100,n_k=39,n_spin=1, n_atoms=24,                                                     &
                              n_1_max=10,n_2_max=10,n_3_max=10

      complex*16 :: ii, Cx, norm, P_x, psi_x, dipole_0_x, dipole_0_y, dipole_0_z, dipole_0, Bx

      complex*16, dimension (n_k,n_spin,n_bands,n_G) :: C_G
      complex*16, dimension (n_k,n_spin,n_bands,-2*n_G_x_max:2*n_G_x_max,-2*n_G_y_max:2*n_G_y_max,-2*n_G_z_max:2*n_G_z_max) :: C_G_comp
        
      real*8, dimension (n_k,n_spin,n_bands) :: E

      real*8, dimension (n_k) :: k_x, k_y, k_z

      real*8, dimension (n_G_old) :: G_x, G_y, G_z   

      character*100 :: text1,text2,text3, text4,text5,text6,        &
                       t1,t2,t3,t4,t5,t6,t7,t8,t9,t10,t11,t12,      & 
                       t13,t14,t15,t16,k4,t17,t18,                  &
                       k_a

      pi=4.0d0*datan(1.0d0)
      ii=dcmplx(0.0d0,1.0d0)
      Hartree=27.211d0
      a_B=0.52917d0


      delta_G_x=0.590413954818604d0
      delta_G_y=0.590413954818604d0
      delta_G_z=0.590413954818604d0


      do i=1,n_k
         do j=1,n_bands
            do j_spin=1,n_spin
               do k1=-2*n_G_x_max,2*n_G_x_max
                  do k2=-2*n_G_y_max,2*n_G_z_max
                     do k3=-2*n_G_z_max,2*n_G_z_max
                        C_G_comp(i,j_spin,j,k1,k2,k3)=0.0d0  
                     end do
                  end do
                end do 
            end do
         end do
      end do


!     open QE wf file, read lattice paarmeters, c-coefficients, k-points and energies


      open(1,File='GaPS4.pwfn.data')

      do i=1,37+n_atoms
         read(1,*)
      end do

      read(1,*) a1x,a1y,a1z
      read(1,*) a2x,a2y,a2z
      read(1,*) a3x,a3y,a3z

       Volume= a1x*(a2y*a3z-a2z*a3y)                                &
              -a1y*(a2x*a3z-a2z*a3x)                                &
              +a1z*(a2x*a3y-a2y*a3x)

       Volume=dabs(Volume)

       write(*,*) Volume

       L1=dsqrt(a1x**2.0d0+a1y**2.0d0+a1z**2.0d0)
       L2=dsqrt(a2x**2.0d0+a2y**2.0d0+a2z**2.0d0)
       L3=dsqrt(a3x**2.0d0+a3y**2.0d0+a3z**2.0d0)

       Lx=a1x+a2x+a3x
       Ly=a1y+a2y+a3y
       Lz=a1z+a2z+a3z

      do i=1,6
         read(1,*)
      end do

      do i=1,n_G_old
         read(1,*) Gx,Gy,Gz
         G_x(i)=Gx
         G_y(i)=Gy
         G_z(i)=Gz
         write(*,*) i,Lx*Gx/pi,Ly*Gy/pi,Lz*Gz/pi
         write(*,*) i,Gx,Gy,Gz
      end do


      do i=1,5
         read(1,*)
      end do

      do i=1,n_k
         read(1,*) t13
         read(1,*) i1,i2,i3,kx,ky,kz
         k_x(i1)=kx
         k_y(i1)=ky
         k_z(i1)=kz
         do j=1,n_bands
            do j_spin=1,n_spin
            read(1,*) t13
!            write(*,*) t13
            read(1,*) i4, i_b, Ex
!            write(*,*) i4, i_b, Ex
            E(i1,i_b,i4)=Ex
            read(1,*) t17,t18
!            write(*,*) t17,t18          

            do k=1,n_G_old
               k1=G_x(k)/(delta_G_x-0.000001d0) 
               k2=G_y(k)/(delta_G_y-0.000001d0)
               k3=G_z(k)/(delta_G_z-0.000001d0)

               read(1,*) Cx
               if(k.le.n_G) C_G(i,j_spin,j,k)=Cx
               if(k.le.n_G) C_G_comp(i,j_spin,j,k1,k2,k3)=C_G(i,j_spin,j,k)
!              write(*,*) 'psi',i,j,k,Cx
            end do
            end do
         end do
         write(*,*) 'p',i
      end do
      close(1)

! write k-points

       open(1,File='kpoints.dat')
       do i=1,n_k
          write(1,*)k_x(i),k_y(i),k_z(i)
       end do
       close(1)

! write and check wave function normalization

      open(1,File='norm')
      do i=1,n_k
         do j=1,n_bands
            do j_spin=1,n_spin
            Ax=0.0
            do k=1,n_G
              Ax=Ax+dreal(C_G(i,j_spin,j,k))**2.0d0+dimag(C_G(i,j_spin,j,k))**2.0d0
            end do
            write(1,*) i,j_spin,k,Ax
            end do
         end do
      end do
      close(1) 

! write energies for conduction minus valence bands


! write all energies 

      open(1,File='energy_all')
      do i=1,n_k
         do j=1,n_bands
            do j_spin=1,n_spin
               write(1,*) 27.211d0*E(i,j_spin,j)
!              E(i,j_spin,j)=27.211d0*E(i,j_spin,j)
            end do
         end do
      end do
      close(1)

      open(1,File='test')
      do j=1,n_bands
         write(1,*) j,E(1,1,j),E(1,2,j) 
      end do
      close(1) 

! calculate and write the wave functions in real space psi(k,band,x,y,z

            open(1,File='./d.dat')

            open(11,File='./d_x_63_65.dat')
            open(12,File='./d_y_63_65.dat')
            open(13,File='./d_z_63_65.dat')


            open(21,File='./d_x_63_66.dat')
            open(22,File='./d_y_63_66.dat')
            open(23,File='./d_z_63_66.dat')


            open(31,File='./d_x_63_67.dat')
            open(32,File='./d_y_63_67.dat')
            open(33,File='./d_z_63_67.dat')


            open(41,File='./d_x_63_68.dat')
            open(42,File='./d_y_63_68.dat')
            open(43,File='./d_z_63_68.dat')


            open(51,File='./d_x_63_69.dat')
            open(52,File='./d_y_63_69.dat')
            open(53,File='./d_z_63_69.dat')





                   do i=1,n_k
                      do j_spin=1,n_spin  
                         do j1=1,n_bands
                            do j2=1,n_bands

                         dipole_0_x=0.0d0
                         dipole_0_y=0.0d0
                         dipole_0_z=0.0d0

                         do k1=1,n_G

                         dipole_0_x=dipole_0_x+dcmplx(dreal(C_G(i,j_spin,j1,k1)),-dimag(C_G(i,j_spin,j1,k1)))                   &
                                    *C_G(i,j_spin,j2,k1)*G_x(k1)
                         dipole_0_y=dipole_0_y+dcmplx(dreal(C_G(i,j_spin,j1,k1)),-dimag(C_G(i,j_spin,j1,k1)))                   &
                                    *C_G(i,j_spin,j2,k1)*G_y(k1)
                         dipole_0_z=dipole_0_z+dcmplx(dreal(C_G(i,j_spin,j1,k1)),-dimag(C_G(i,j_spin,j1,k1)))                   &
                                    *C_G(i,j_spin,j2,k1)*G_z(k1)

                         end do
                         
                         Ax=0.0d0
                         if(j1.ne.j2) Ax=(1.0d0/((E(i1,j_spin,j2)-E(i1,j_spin,j1))**2.0d0))

                         dipole_0_x=dipole_0_x*Ax
                         dipole_0_y=dipole_0_y*Ax
                         dipole_0_z=dipole_0_z*Ax


                         write(1,*) dipole_0_x
                         write(1,*) dipole_0_y
                         write(1,*) dipole_0_z

                         if(j1.eq.61.and.j2.eq.65) write(11,*) i, dreal(dipole_0_x)**2.0d0+dimag(dipole_0_x)**2.0d0
                         if(j1.eq.61.and.j2.eq.65) write(12,*) i, dreal(dipole_0_y)**2.0d0+dimag(dipole_0_y)**2.0d0
                         if(j1.eq.61.and.j2.eq.65) write(13,*) i, dreal(dipole_0_z)**2.0d0+dimag(dipole_0_z)**2.0d0


                         if(j1.eq.61.and.j2.eq.66) write(21,*) i, dreal(dipole_0_x)**2.0d0+dimag(dipole_0_x)**2.0d0
                         if(j1.eq.61.and.j2.eq.66) write(22,*) i, dreal(dipole_0_y)**2.0d0+dimag(dipole_0_y)**2.0d0
                         if(j1.eq.61.and.j2.eq.66) write(23,*) i, dreal(dipole_0_z)**2.0d0+dimag(dipole_0_z)**2.0d0


                         if(j1.eq.61.and.j2.eq.67) write(31,*) i, dreal(dipole_0_x)**2.0d0+dimag(dipole_0_x)**2.0d0
                         if(j1.eq.61.and.j2.eq.67) write(32,*) i, dreal(dipole_0_y)**2.0d0+dimag(dipole_0_y)**2.0d0
                         if(j1.eq.61.and.j2.eq.67) write(33,*) i, dreal(dipole_0_z)**2.0d0+dimag(dipole_0_z)**2.0d0


                         if(j1.eq.61.and.j2.eq.68) write(41,*) i, dreal(dipole_0_x)**2.0d0+dimag(dipole_0_x)**2.0d0
                         if(j1.eq.61.and.j2.eq.68) write(42,*) i, dreal(dipole_0_y)**2.0d0+dimag(dipole_0_y)**2.0d0
                         if(j1.eq.61.and.j2.eq.68) write(43,*) i, dreal(dipole_0_z)**2.0d0+dimag(dipole_0_z)**2.0d0


                         if(j1.eq.61.and.j2.eq.69) write(51,*) i, dreal(dipole_0_x)**2.0d0+dimag(dipole_0_x)**2.0d0
                         if(j1.eq.61.and.j2.eq.69) write(52,*) i, dreal(dipole_0_y)**2.0d0+dimag(dipole_0_y)**2.0d0
                         if(j1.eq.61.and.j2.eq.69) write(53,*) i, dreal(dipole_0_z)**2.0d0+dimag(dipole_0_z)**2.0d0


                       end do
                    end do
                 end do
                 write(*,*) 'd',i
              end do 


          close(53)
          close(52)
          close(51)


          close(43)
          close(42)
          close(41)

          close(33)
          close(32)
          close(31)

          close(23)
          close(22)
          close(21)


          close(13)
          close(12)
          close(11)   
          close(1)
          stop

            open(1,File='./D_G.dat')
                   do i=1,n_k
                      do j_spin=1,n_spin
                         do j1=1,n_bands
                            do j2=1,n_bands

                               do k=1,n_G
                                  k1=G_x(k)/(delta_G_x-0.000001d0)
                                  k2=G_y(k)/(delta_G_y-0.000001d0)
                                  k3=G_z(k)/(delta_G_z-0.000001d0)
                   
                            dipole_0=0.0d0

                            do p=1,n_G
                               p1=G_x(p)/(delta_G_x-0.000001d0)
                               p2=G_y(p)/(delta_G_y-0.000001d0)
                               p3=G_z(p)/(delta_G_z-0.000001d0)


                               Bx=0.0d0
                               if(abs(k1+p1).le.2*n_G_x_max.and.abs(k2+p2).le.2*n_G_y_max.and.abs(k3+p3).le.2*n_G_z_max) Bx=C_G_comp(i,j_spin,j2,k1+p1,k2+p2,k3+p3) 

                               dipole_0=dipole_0+dcmplx(dreal(C_G_comp(i,j_spin,j1,p1,p2,p3)),-dimag(C_G_comp(i,j_spin,j1,p1,p2,p3)))*Bx

                              end do

                         Ax=0.0d0
                         if(G_x(k)**2.0d0+G_y(k)**2.0d0+G_z(k)**2.0d0.gt.0.0000000001d0) Ax=1.0d0/dsqrt(G_x(k)**2.0d0+G_y(k)**2.0d0+G_z(k)**2.0d0)

                         dipole_0=dipole_0*Ax

                         write(1,*) dipole_0

                          end do
                       end do
                    end do
                 end do
                 write(*,*) 'D_G',i
              end do
          close(1)

       stop
       end
       
