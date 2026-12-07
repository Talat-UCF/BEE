      PROGRAM EIGENVALUES

      integer n_k_max, N_m, n_x_max, n_k, k3
      real*8 delta_k, A_local, Eb
      parameter(n_k_max=217, N_m=n_k_max)

      CHARACTER*1        JOBZ, UPLO, N, V, U, L
      INTEGER            INFO, LDA, LWORK
      parameter(LDA=N_m,LWORK=2*N_m-1)      
      DOUBLE PRECISION   RWORK(3*N_m-2), W(N_m)
      COMPLEX*16         A( LDA, N_m), WORK(LWORK)


*  JOBZ    (input) CHARACTER*1
*          = 'N':  Compute eigenvalues only;
*          = 'V':  Compute eigenvalues and eigenvectors.
*
*  UPLO    (input) CHARACTER*1
*          = 'U':  Upper triangle of A is stored;
*          = 'L':  Lower triangle of A is stored.
* 
*  N       (input) INTEGER
*          The order of the matrix A.  N >= 0.
*
*  A       (input/output) COMPLEX*16 array, dimension (LDA, N)
*          On entry, the Hermitian matrix A.  If UPLO = 'U', the
*          leading N-by-N upper triangular part of A contains the
*          upper triangular part of the matrix A.  If UPLO = 'L',
*          the leading N-by-N lower triangular part of A contains
*          the lower triangular part of the matrix A.
*          On exit, if JOBZ = 'V', then if INFO = 0, A contains the
*          orthonormal eigenvectors of the matrix A.
*          If JOBZ = 'N', then on exit the lower triangle (if UPLO='L')
*          or the upper triangle (if UPLO='U') of A, including the
*          diagonal, is destroyed.
*
*  LDA     (input) INTEGER
*          The leading dimension of the array A.  LDA >= max(1,N).
*
*  W       (output) DOUBLE PRECISION array, dimension (N)
*          If INFO = 0, the eigenvalues in ascending order.
*
*  WORK    (workspace/output) COMPLEX*16 array, dimension (MAX(1,LWORK))
*          On exit, if INFO = 0, WORK(1) returns the optimal LWORK.
*
*  LWORK   (input) INTEGER
*          The length of the array WORK.  LWORK >= max(1,2*N-1).
*          For optimal efficiency, LWORK >= (NB+1)*N,
*          where NB is the blocksize for ZHETRD returned by ILAENV.
*
*          If LWORK = -1, then a workspace query is assumed; the routine
*          only calculates the optimal size of the WORK array, returns
*          this value as the first entry of the WORK array, and no error
*          message related to LWORK is issued by XERBLA.
*
*  RWORK   (workspace) DOUBLE PRECISION array, dimension (max(1, 3*N-2))
*
*  INFO    (output) INTEGER
*          = 0:  successful exit
*          < 0:  if INFO = -i, the i-th argument had an illegal value
*          > 0:  if INFO = i, the algorithm failed to converge; i
*                off-diagonal elements of an intermediate tridiagonal
*                form did not converge to zero.
*
      integer I, J, l1, m1, i1, j1, k1, n_i1x, n_j1x, n_k1x,
     1          i2, j2, k2, q1, q2, q3, n_i2x, n_j2x, n_k2x  
      real*8 Evx,Ecx,wx, pi,
     1       weight(n_k_max),weightx,kx,ky,kz,kx2,ky2,kz2,Ry, Hartree,
     1       E_c(n_k_max), E_exc,E_el,epsilon, epsilon_ee, x
      complex*16 F_kq_x,F_kq(N_m,N_m),w_kq_x,w_kq(N_m,N_m),ii

      external ZHEEV

c          JOBZ='N'
c          UPLO='U'
           JOBZ='V'
           UPLO='U'


	ii=dcmplx(0.0d0,1.0d0)
	pi=4.0d0*datan(1.0d0)
        Ry=13.605698d0
        Hartree=2.0d0*Ry
        E_exc=0.140
        epsilon=1.0d0
        epsilon=0.449
c       epsilon=3.3
c       epsilon=2.8d0
c       epsilon=4.2d0
c       epsilon=dsqrt((2.0d0*2.8*2.8+4.2*4.2)/3.0d0)
        epsilon_ee=dsqrt((2.0d0*2.8*2.8+4.2*4.2)/3.0d0)
        epsilon_ee=0.2d0
        k3=217

        x=0.0d0
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c Weight
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c       open(1,File='wk.dat')
c       do l1=1,n_k_max
c       read(1,*) i, wx
c       wxt(l1)=wx
c       end do
c       close(1)
c       do l1=1,n_k_max       
c        do m1=1,n_k_max
c        w_kq(l1,m1)=wxt(m1)
c        write(*,*)w_kq(l1,m1)
c        end do
c        end do
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C                     define Ek
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC

       open(1,File='energy')
       do l1=1,n_k_max
       read(1,*) Ekcx
       E_c(l1)=Ekcx
       end do
       close(1)
       E_el=E_c(k3)

       open(1,File='weight.dat')
       do l1=1,n_k_max
       read(1,*) kx,ky,kz,weightx
       weight(l1)=weightx 
       end do
       close(1)

CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C                define matrix F
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
c     open(31,File="F_tr_kq_localx.dat")
c     open(31,File="F_tr_kq_LDAx.dat")
c     open(31,File="F_tr_kq_GEAx.dat")
c     open(31,File="F_tr_kq_PW91x.dat")
c     open(31,File="F_tr_kq_PBEx.dat")
      open(31,File="F_tr_kq_LR.dat")
c     open(31,File="F_tr_kq_Slater.dat")

      do l1=1,n_k_max
         do m1=1,n_k_max
          read(31,*) i,j,F_kq_x
         F_kq(l1,m1)=
     1                (1/epsilon)*
     1                F_kq_x*weight(m1)
         end do
      end do
      close(31)



       open(31,File="F_tr_kq_corr.dat")
       do l1=1,n_k_max
          do m1=1,n_k_max
           read(31,*) i,j,F_kq_x
          F_kq(l1,m1)=F_kq(l1,m1)+
     1               x*F_kq_x*weight(m1)
          end do
       end do
       close(31)
         


CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C                define matrix w
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      open(31,File="W_kq.dat")
      do l1=1,n_k_max
         do m1=1,n_k_max
          read(31,*) i,j,w_kq_x
          w_kq(l1,m1)=0.5*(1.0d0/epsilon_ee)*w_kq_x*weight(m1)
         end do
      end do
      close(31)
c     0.5 comes from the fact that electron of one, opposite, spin is included only

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
cccccccccccccccccccccccccc calculate A_local cccccccccccccccccccccccccccccccccccccccccccccc
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C                define free matrix
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC

        do I=1,N_m
           do J=1,N_m
              A(I,J)=dcmplx(0.0d0,0.0d0)
           end do
           A(I,I)=E_c(I)
       end do

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc




      do I=1,N_m
           do J=1,N_m
              A(I,J)=A(I,J)+F_kq(I,J)+w_kq(I,J) 
           end do
      end do

      call ZHEEV( JOBZ, UPLO, N_m, A, LDA, W, WORK, LWORK, RWORK, INFO )

        open(1,File='Eq0')         
        do I=1,N_m
        write(1,*) I,Hartree*(W(I)-E_c(k3))
        write(*,*) I,Hartree*(W(I)-E_c(k3))
        end do
        close(1)

         write(*,*) INFO
cccccccccccccccccccccc remove this stop when A_local has been found ccccccc
         stop
      END

