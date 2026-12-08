      program wavefunction

      implicit real*8 (a-z)

      integer*8 :: i, i1, i2, i3, i4, j, j_spin, k, k1, k2, l, i_b

      integer*8, parameter :: n_G_old=9015,n_G=2000, n_bands=27,n_k=16,n_spin=1, n_atoms=3,  &
                              n_1_max=10,n_2_max=10,n_3_max=10

      complex*16 :: ii, Cx, norm, P_x, psi_x       

      complex*16, dimension (n_k,n_spin,n_bands,n_G) :: C_G
        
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

!     open QE wf file, read lattice paarmeters, c-coefficients, k-points and energies


      open(1,File='../1_relax_wf_pdos/MoS2.pwfn.data')

      do i=1,37+n_atoms
         read(1,*)
      end do

      read(1,*) a1x,a1y,a1z
      read(1,*) a2x,a2y,a2z
      read(1,*) a3x,a3y,a3z

       Volume= a1x*(a2y*a3z-a2z*a3y)                                &
              -a1y*(a2x*a3z-a2z*a3x)                                &
              +a1z*(a2x*a3y-a2y*a3x)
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
         write(*,*) 'a1*G',i,a1x*Gx/(2.0d0*pi),a1y*Gy/(2.0d0*pi),a1z*Gz/(2.0d0*pi)
         write(*,*) 'a2*G',i,a2x*Gx/(2.0d0*pi),a2y*Gy/(2.0d0*pi),a2z*Gz/(2.0d0*pi)
         write(*,*) 'a3*G',i,a3x*Gx/(2.0d0*pi),a3y*Gy/(2.0d0*pi),a3z*Gz/(2.0d0*pi)
      end do
      stop

      do i=1,5
         read(1,*)
      end do

      do i=1,n_k
         do j_spin=1,n_spin
         read(1,*) t13
         read(1,*) i1,i2,i3,kx,ky,kz
         k_x(i1)=kx
         k_y(i1)=ky
         k_z(i1)=kz
         do j=1,n_bands
            read(1,*) t13
!            write(*,*) t13
            read(1,*) i4, i_b, Ex
!            write(*,*) i4, i_b, Ex
            E(i1,i_b,i4)=Ex
            read(1,*) t17,t18
!            write(*,*) t17,t18          

            do k=1,n_G_old
               read(1,*) Cx
               if(k.le.n_G) C_G(i,j_spin,j,k)=Cx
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

        open(2,File='psi.dat')
        do i=1,n_k
           do j=1,n_bands
              do j_spin=1,n_spin

              do i1=1,n_1_max
                 v1=(1.0d0/n_1_max)*i1
                 do i2=1,n_2_max
                    v2=(1.0d0/n_2_max)*i2
                    do i3=1,n_3_max
                       v3=(1.0d0/n_3_max)*i3
              
                       rx=v1*a1x+v2*a2x+v3*a3x
                       ry=v1*a1y+v2*a2y+v3*a3y
                       rz=v1*a1z+v2*a2z+v3*a3z         

                       psi_x=0.0d0
                       do k1=1,n_G
              psi_x=psi_x                                                        &
                    +cdexp(-ii*(G_x(k1)*rx+G_y(k1)*ry+G_z(k1)*rz))*C_G(i,j_spin,j,k1)
                       end do
                       psi_x=psi_x/sqrt(Volume)
                     write(2,*) psi_x
!                    write(*,*) i,j,i1,i2,i3,psi_x
                    end do
                 end do
             end do
             end do
          end do
          write(*,*) 'pr',i
       end do
      close(2)

       stop
       end
       
