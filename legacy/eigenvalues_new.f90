      program bindingenergies
      implicit real*8 (a-z)

      integer*8 :: n_x_max, n_k
      real*8 :: delta_k, A_local, Eb, x
      integer*8, parameter :: n_k_max=217, N_m=n_k_max, k_gap=217, n_spin=2, n_bands=271,   &
                              n_v=226, n_c=226, n_spin_v=1, n_spin_c=2

      character*1 ::  JOBZ, UPLO, N, V, U, L
      integer :: INFO
      integer, parameter :: LDA=N_m,LWORK=2*N_m-1      
      real*8, dimension (3*N_m-2) :: RWORK
      real*8, dimension (N_m) :: W
      complex*16, dimension ( LDA, N_m) :: A
      complex*16, dimension (LWORK) :: WORK

!                    llapack subrotine description
!*  JOBZ    (input) CHARACTER*1
!*          = 'N':  Compute eigenvalues only;
!*          = 'V':  Compute eigenvalues and eigenvectors.
!*
!*  UPLO    (input) CHARACTER*1
!*          = 'U':  Upper triangle of A is stored;
!*          = 'L':  Lower triangle of A is stored.
!* 
!*  N       (input) INTEGER
!*          The order of the matrix A.  N >= 0.
!*
!*  A       (input/output) COMPLEX*16 array, dimension (LDA, N)
!*          On entry, the Hermitian matrix A.  If UPLO = 'U', the
!*          leading N-by-N upper triangular part of A contains the
!*          upper triangular part of the matrix A.  If UPLO = 'L',
!*          the leading N-by-N lower triangular part of A contains
!*          the lower triangular part of the matrix A.
!*          On exit, if JOBZ = 'V', then if INFO = 0, A contains the
!*          orthonormal eigenvectors of the matrix A.
!*          If JOBZ = 'N', then on exit the lower triangle (if UPLO='L')
!*          or the upper triangle (if UPLO='U') of A, including the
!*          diagonal, is destroyed.
!*
!*  LDA     (input) INTEGER
!*          The leading dimension of the array A.  LDA >= max(1,N).
!*
!*  W       (output) DOUBLE PRECISION array, dimension (N)
!*          If INFO = 0, the eigenvalues in ascending order.
!*
!*  WORK    (workspace/output) COMPLEX*16 array, dimension (MAX(1,LWORK))
!*          On exit, if INFO = 0, WORK(1) returns the optimal LWORK.
!*
!*  LWORK   (input) INTEGER
!*          The length of the array WORK.  LWORK >= max(1,2*N-1).
!*          For optimal efficiency, LWORK >= (NB+1)*N,
!*          where NB is the blocksize for ZHETRD returned by ILAENV.
!*
!*          If LWORK = -1, then a workspace query is assumed; the routine
!*          only calculates the optimal size of the WORK array, returns
!*          this value as the first entry of the WORK array, and no error
!*          message related to LWORK is issued by XERBLA.
!*
!*  RWORK   (workspace) DOUBLE PRECISION array, dimension (max(1, 3*N-2))
!*
!*  INFO    (output) INTEGER
!*          = 0:  successful exit
!*          < 0:  if INFO = -i, the i-th argument had an illegal value
!*          > 0:  if INFO = i, the algorithm failed to converge; i
!*                off-diagonal elements of an intermediate tridiagonal
!*                form did not converge to zero.
!*
      integer*8 :: I, J, l1, m1, i1, j1, k1, n_i1x, n_j1x, n_k1x,                    &
                i2, j2, k2, q1, q2, q3, n_i2x, n_j2x, n_k2x  
      real*8, dimension (n_k_max,n_spin,n_bands) :: E
      real*8, dimension (n_k_max) :: wxt, weight, E_c

      real*8, dimension (n_k_max,n_k_max) :: w_kq
 
      real*8, dimension (N_m) :: dipole

      complex*16 :: ii, F_kq_x

      complex*16, dimension (N_m,N_m) :: F_kq

      external ZHEEV

      JOBZ='V'
      UPLO='U'


	ii=dcmplx(0.0d0,1.0d0)
	pi=4.0d0*datan(1.0d0)
        Ry=13.605698d0
        Hartree=2.0d0*Ry
        epsilon=sqrt((2.0d0*2.8*2.8+4.2*4.2)/3.0)
        epsilon=1.0d0

!       x=0 - no correlation part
!       x=1 - correlation part
        x=0.0d0


!                     define Ek


      open(1,File='energy')
      do i=1,n_k_max
         read(1,*) E_c(i)   
         E_c(i)=Hartree*E_c(i) 
      end do
      close(1)



!                    define weight

       open(1,File='weight.dat')
       do l1=1,n_k_max
          read(1,*) kx,ky,kz,weightx
          weight(l1)=weightx
       end do
       close(1)



!                define matrix F_kq
!     only one file is used
!     open(31,File="F_kq_localx.dat")
!     open(31,File="F_kq_LDAx.dat")
!     open(31,File="F_kq_GEAx.dat")
!     open(31,File="F_kq_PW91x.dat")
!     open(31,File="F_kq_PBEx.dat")
!     open(31,File="F_kq_LR.dat")
      open(31,File="F_kq_Slater.dat")      
      do l1=1,n_k_max
         do m1=1,n_k_max
            read(31,*) i,j,F_kq_x
            F_kq(l1,m1)=Hartree*(1.0d0/epsilon)*F_kq_x*weight(m1)
         end do
      end do
      close(31)

!      correlation part is added

!       open(31,File="../F/F_kq_corr.dat")
!       do l1=1,n_k_max
!          do m1=1,n_k_max
!           read(31,*) i,j,F_kq_x
!           F_kq(l1,m1)=F_kq(l1,m1)+x*F_kq_x*weight(m1)
!          end do
!       end do
!       close(31)


!      define eigenmatrix

        do I=1,N_m
           do J=1,N_m
              A(I,J)=dcmplx(0.0d0,0.0d0)
           end do
           A(I,I)=E_c(I) 
       end do

       do I=1,N_m
          do J=1,N_m
             A(I,J)=A(I,J)+0.0d0*F_kq(I,J)
          end do
       end do

!     diagonalization of the matrix


      call ZHEEV( JOBZ, UPLO, N_m, A, LDA, W, WORK, LWORK, RWORK, INFO )


!     write eigenvalues, the lowest negative value - exciton energy

        open(1,File='Eq0')         
        do I=1,N_m
           write(1,*) I,W(I)-E_c(k_gap)
           write(*,*) I,W(I)-E_c(k_gap)
        end do
        close(1)


        open(1,File='vectors')
        do I=1,N_m
              dipole(I)=0.0d0
           do J=1,N_m
             dipole(I)=dipole(I)+(dreal(A(I,J))**2.0d0+dimag(A(I,J))**2.0d0)*weight(J)
              write(1,*) I,J,A(I,J)
           end do
        end do
        close(1)






!        check if the matrix is singular (INFO=0 is fine)


         write(*,*) INFO
   
   
         open(1,File='absorption_0')
         open(2,File='emission_0')
         do i1=0,1000 
            omega=0.02d0*i1

            Ax=0.0d0
         do I=1,N_m

            Ax=Ax+(dipole(I)/((omega-W(I))**2.0d0+0.01d0))

            end do
            write(1,*) omega, Ax
 
           gap=W(1)
           temp=0.01d0

             Bx=0.0d0
             
             if(omega.gt.gap) Bx=4.0d0*pi*dabs((omega**4.0d0)*Ax/(dexp((omega-gap)/temp)-1.0d0))
             write(2,*) omega, 0.8d0*Bx/1600.0d0


      end do
      close(2)
      close(1)

         stop
         end 



