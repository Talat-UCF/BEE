!> Parallel solvers of the Hermitian two-particle problem of the exciton and
!> trion steps (see bee_casida):
!>
!>   H = diag(e) + S K S + sum_f (y_f S)^H M_f (y_f S)      S = diag(sqrt(w))
!>       [ + one row per pole n of f_xc:  H(p,n) = S g(p,n), H(n,n) = wbar_n ]
!>
!> squared = .true. (full Casida equation, see bee_casida): the eigenvalues
!> of H are omega^2; energies are then converted here.
!>
!> K is a matrix distributed by columns, y_f^H M_f y_f are the factored
!> plane-wave kernels (bee_matrix). These act on a vector in 2 ng np
!> operations and are never expanded into a matrix by the iterative solver.
!>
!>  lowest_states   block Davidson: the lowest eigenstates
!>  lanczos_epsilon <phi|(z - H)^-1|phi> as a continued fraction (Lanczos,
!>                  Haydock): epsilon(omega) of all states without computing them
!>  diag_scalapack  all eigenstates with ScaLAPACK (make SCALAPACK=yes)
module bee_solver
   use bee_kinds
   use bee_parallel
   use bee_matrix, only: kernel_factors
   implicit none
   private
   public :: two_particle_h, h_setup, h_apply, energy, lowest_states, lanczos_epsilon, &
             diag_scalapack, have_scalapack

#ifdef BEE_SCALAPACK
   logical, parameter :: have_scalapack = .true.
#else
   logical, parameter :: have_scalapack = .false.
#endif

   !> H; the vectors are distributed by rows, c0..c1 of nt = np + npole.
   type :: two_particle_h
      integer :: np = 0, npole = 0, nt = 0
      integer :: c0 = 1, c1 = 0, nloc = 0   !< rows of this rank
      integer :: nl = 0                     !< of them, pairs (the others: poles)
      logical :: squared = .false.          !< eigenvalues are omega^2
      real(dp) :: unit = 1.0_dp             !< d(eigenvalue)/d(omega) at the lowest pair
      real(dp),    allocatable :: d(:)      !< diagonal e (and wbar) of this rank
      complex(dp), allocatable :: k(:,:)    !< S K S, columns of this rank
      type(kernel_factors), allocatable :: fs(:)   !< y S and M
      complex(dp), allocatable :: g(:,:)    !< S g of the pairs of this rank
      !> other interactions (trions, see bee_trion): hx <- hx + V x
      procedure(add_to_hx), pointer, nopass :: add => null()
   end type two_particle_h

   abstract interface
      subroutine add_to_hx(m, x, hx)
         import :: dp
         integer,     intent(in)    :: m
         complex(dp), intent(in)    :: x(:,:)
         complex(dp), intent(inout) :: hx(:,:)
      end subroutine add_to_hx
   end interface

   interface
      subroutine zgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
         import :: dp
         character, intent(in) :: ta, tb
         integer, intent(in) :: m, n, k, lda, ldb, ldc
         complex(dp), intent(in) :: alpha, beta, a(lda,*), b(ldb,*)
         complex(dp), intent(inout) :: c(ldc,*)
      end subroutine zgemm
      subroutine zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
         import :: dp
         character, intent(in) :: jobz, uplo
         integer, intent(in) :: n, lda, lwork
         complex(dp), intent(inout) :: a(lda,*)
         real(dp), intent(out) :: w(*), rwork(*)
         complex(dp), intent(inout) :: work(*)
         integer, intent(out) :: info
      end subroutine zheev
   end interface
   complex(dp), parameter :: one = (1.0_dp, 0.0_dp)

contains

   !> Put the square roots of the weights into the kernels and the diagonal
   !> together. On entry k and fs hold the bare kernels (columns of this
   !> rank), gp(p,n) the couplings of all pairs.
   subroutine h_setup(h, e, wp, wbar, gp)
      type(two_particle_h),  intent(inout) :: h
      real(dp),              intent(in)    :: e(:), wp(:)
      real(dp),    optional, intent(in)    :: wbar(:)
      complex(dp), optional, intent(in)    :: gp(:,:)
      integer :: i, j, p
      if (present(wbar)) h%npole = size(wbar)
      h%np = size(e)
      h%nt = h%np + h%npole
      call block_range(h%nt, rank, h%c0, h%c1)
      h%nloc = h%c1 - h%c0 + 1
      h%nl = max(0, min(h%c1, h%np) - h%c0 + 1)
      allocate(h%d(h%nloc))
      do i = 1, h%nloc
         p = h%c0 + i - 1
         if (p <= h%np) then
            h%d(i) = e(p)
         else
            h%d(i) = wbar(p - h%np)
         end if
      end do
      do i = 1, h%nl
         p = h%c0 + i - 1
         if (allocated(h%k)) h%k(:,i) = sqrt(wp(p))*sqrt(wp)*h%k(:,i)
         if (allocated(h%fs)) then
            do j = 1, size(h%fs)
               h%fs(j)%y(:,i) = sqrt(wp(p))*h%fs(j)%y(:,i)
            end do
         end if
      end do
      if (h%npole > 0) then
         allocate(h%g(max(1, h%nl), h%npole))
         do i = 1, h%nl
            p = h%c0 + i - 1
            h%g(i,:) = sqrt(wp(p))*gp(p,:)
         end do
      end if
   end subroutine h_setup

   !> hx = H x for m vectors.
   subroutine h_apply(h, m, x, hx)
      type(two_particle_h), intent(in)  :: h
      integer,              intent(in)  :: m
      complex(dp),          intent(in)  :: x(:,:)
      complex(dp),          intent(out) :: hx(:,:)
      complex(dp), allocatable :: t(:,:), mt(:,:), full(:,:)
      integer :: i, j, ng, ld
      ld = size(x, 1)
      do j = 1, m
         do i = 1, h%nloc
            hx(i,j) = h%d(i)*x(i,j)
         end do
      end do
      if (associated(h%add)) call h%add(m, x, hx)
      if (allocated(h%fs)) then
         do j = 1, size(h%fs)
            ng = h%fs(j)%ng
            allocate(t(ng, m), mt(ng, m))
            t = zero
            if (h%nl > 0) call zgemm('N', 'N', ng, m, h%nl, one, h%fs(j)%y, ng, x, ld, &
                                     zero, t, ng)
            call para_sum(t)
            if (h%nl > 0) then
               call zgemm('N', 'N', ng, m, ng, one, h%fs(j)%m, ng, t, ng, zero, mt, ng)
               call zgemm('C', 'N', h%nl, m, ng, one, h%fs(j)%y, ng, mt, ng, one, hx, &
                          size(hx, 1))
            end if
            deallocate(t, mt)
         end do
      end if
      if (allocated(h%k) .or. h%npole > 0) then
         allocate(full(h%nt, m))
         full = zero
         full(h%c0:h%c1, :) = x(1:h%nloc, 1:m)
         call para_sum(full)
         ! K is Hermitian: rows of this rank = its columns, conjugated
         if (allocated(h%k) .and. h%nl > 0) call zgemm('C', 'N', h%nl, m, h%np, one, &
            h%k, h%np, full, h%nt, one, hx, size(hx, 1))
         if (h%npole > 0) then
            allocate(t(h%npole, m))
            t = zero
            if (h%nl > 0) then
               call zgemm('N', 'N', h%nl, m, h%npole, one, h%g, size(h%g, 1), &
                          full(h%np+1, 1), h%nt, one, hx, size(hx, 1))
               call zgemm('C', 'N', h%npole, m, h%nl, one, h%g, size(h%g, 1), x, ld, &
                          zero, t, h%npole)
            end if
            call para_sum(t)
            do i = h%nl + 1, h%nloc
               hx(i, 1:m) = hx(i, 1:m) + t(h%c0 + i - 1 - h%np, :)
            end do
         end if
      end if
   end subroutine h_apply

   ! ----------------------------------------------------- block Davidson
   !> The ns lowest eigenstates: ev(ns) (Hartree) and x(nloc, ns). Converged
   !> when |H x - E x| < tol for all of them (then the error of E is below
   !> tol, and usually far below). For h%squared, ev = omega = sqrt(eigenvalue)
   !> and tol refers to omega.
   subroutine lowest_states(h, ns, tol, maxit, ev, x, verbose)
      type(two_particle_h),     intent(in)  :: h
      integer,                  intent(in)  :: ns, maxit
      real(dp),                 intent(in)  :: tol
      real(dp),    allocatable, intent(out) :: ev(:)
      complex(dp), allocatable, intent(out) :: x(:,:)
      logical,                  intent(in)  :: verbose
      complex(dp), allocatable :: v(:,:), hv(:,:), hs(:,:), s(:,:), r(:,:), hx(:,:), new(:,:)
      real(dp),    allocatable :: th(:), rn(:), dall(:,:), c(:)
      integer,     allocatable :: low(:)
      real(dp) :: den, dmin
      integer  :: nb, mmax, m, ld, it, i, j, na, nk, p
      logical  :: done

      nb   = min(h%nt, ns + max(4, ns/4))
      mmax = 8*nb
      if (h%nt <= mmax) mmax = h%nt + nb          ! never full: no restart
      ld   = max(1, h%nloc)
      dmin = 1.0e-3_dp*h%unit
      allocate(v(ld, mmax), hv(ld, mmax), hs(mmax, mmax), th(mmax), rn(nb), &
               x(ld, nb), hx(ld, nb), r(ld, nb), new(ld, nb))
      ! start: the pairs of lowest energy, with small components on all others
      ! (so that no symmetry is missing)
      allocate(dall(nb*nproc, 2), low(nb), c(h%nloc))
      dall = 0.0_dp                       ! energies and places of nb per rank
      dall(nb*rank+1:nb*(rank+1), 1) = huge(1.0_dp)
      c = h%d
      do i = 1, min(nb, h%nloc)
         p = minloc(c, dim=1)
         dall(nb*rank+i, :) = [c(p), real(h%c0 + p - 1, dp)]
         c(p) = huge(1.0_dp)
      end do
      call para_sum(dall)
      do i = 1, nb
         p = minloc(dall(:,1), dim=1)
         low(i) = nint(dall(p,2))
         dall(p,1) = huge(1.0_dp)
      end do
      deallocate(c)
      do j = 1, nb
         do i = 1, h%nloc
            p = h%c0 + i - 1
            new(i,j) = 0.1_dp*cmplx(hash(p, 2*j), hash(p, 2*j+1), dp)/sqrt(real(h%nt, dp))
            if (p == low(j)) new(i,j) = new(i,j) + 1.0_dp
         end do
      end do
      hs = zero
      m = 0; na = nb; done = .false.
      do it = 1, maxit
         call orthogonalise(h%nloc, ld, v, m, new, na)
         if (na > 0) then
            v(:, m+1:m+na) = new(:, 1:na)
            call h_apply(h, na, v(:, m+1:m+na), hv(:, m+1:m+na))
            allocate(s(m+na, na))
            call overlap(h%nloc, ld, m+na, v, na, hv(:, m+1:m+na), s)
            hs(1:m+na, m+1:m+na) = s
            hs(m+1:m+na, 1:m+na) = conjg(transpose(s))
            deallocate(s)
            m = m + na
         end if
         s = hs(1:m, 1:m)
         call small_eigen(m, s, th)
         nk = min(nb, m)
         call zgemm('N', 'N', h%nloc, nk, m, one, v, ld, s, m, zero, x, ld)
         call zgemm('N', 'N', h%nloc, nk, m, one, hv, ld, s, m, zero, hx, ld)
         do j = 1, nk
            r(:,j) = hx(:,j) - th(j)*x(:,j)
            rn(j) = sum(abs(r(1:h%nloc,j))**2)
         end do
         call para_sum(rn(1:nk))
         rn(1:nk) = sqrt(rn(1:nk))/h%unit
         if (verbose .and. ionode) write(stdout,'(a,i4,a,i5,a,f14.6,a,es9.2,a)') &
            '   iteration', it, ', basis', m, ': E_1 =', hartree_ev*energy(h, th(1)), &
            ' eV, largest residual', hartree_ev*maxval(rn(1:min(ns, nk))), ' eV'
         done = (nk >= ns .and. all(rn(1:min(ns, nk)) < tol)) .or. m == h%nt .or. na == 0
         if (done) exit
         ! restart with the lowest Ritz vectors when the basis is full
         if (m + nb > mmax) then
            nk = min(3*nb, m)
            v(:, 1:nk)  = matmul(v(:, 1:m),  s(:, 1:nk))
            hv(:, 1:nk) = matmul(hv(:, 1:m), s(:, 1:nk))
            hs = zero
            do i = 1, nk
               hs(i,i) = th(i)
            end do
            m = nk
         end if
         na = 0
         do j = 1, nb
            if (rn(j) < 0.1_dp*tol) cycle
            na = na + 1
            do i = 1, h%nloc
               den = th(j) - h%d(i)
               if (abs(den) < dmin) den = sign(dmin, den)
               new(i,na) = r(i,j)/den
            end do
         end do
         deallocate(s)
      end do
      if (ionode) then
         if (done) then
            write(stdout,'(a,i0,a,i0,a)') ' lowest ', ns, ' states converged in ', it, &
                                          ' iterations'
         else
            write(stdout,'(a,i0,a,es9.2,a)') ' WARNING: lowest states not converged in ', &
               maxit, ' iterations; largest residual', hartree_ev*maxval(rn(1:ns)), &
               ' eV (increase max_iter_eig)'
         end if
      end if
      ev = energy(h, th(1:min(ns, m)))
      x = x(:, 1:min(ns, m))
   end subroutine lowest_states

   !> omega of an eigenvalue (negative omega^2, an instability, gives -|omega|).
   elemental real(dp) function energy(h, x)
      type(two_particle_h), intent(in) :: h
      real(dp),             intent(in) :: x
      energy = x
      if (h%squared) energy = sign(sqrt(abs(x)), x)
   end function energy

   !> Reproducible number in (-1/2, 1/2) for the element (i,j), the same for
   !> any number of ranks.
   pure real(dp) function hash(i, j)
      integer, intent(in) :: i, j
      real(dp) :: a
      a = sin(12.9898_dp*i + 78.233_dp*j)*43758.5453_dp
      hash = a - floor(a) - 0.5_dp
   end function hash

   !> s = a^H b, summed over ranks.
   subroutine overlap(n, ld, ma, a, mb, b, s)
      integer,     intent(in)  :: n, ld, ma, mb
      complex(dp), intent(in)  :: a(ld,*), b(ld,*)
      complex(dp), intent(out) :: s(ma, mb)
      s = zero
      if (n > 0) call zgemm('C', 'N', ma, mb, n, one, a, ld, b, ld, zero, s, ma)
      call para_sum(s)
   end subroutine overlap

   !> Orthonormalise the na columns of w against v(:,1:m) and each other;
   !> linearly dependent ones are dropped (na smaller on return).
   subroutine orthogonalise(n, ld, v, m, w, na)
      integer,     intent(in)    :: n, ld, m
      complex(dp), intent(in)    :: v(ld,*)
      complex(dp), contiguous, intent(inout) :: w(:,:)
      integer,     intent(inout) :: na
      complex(dp), allocatable :: s(:,:), t(:,:)
      real(dp),    allocatable :: ev(:)
      integer :: pass, i, k
      do pass = 1, 3
         if (na == 0) return
         if (m > 0) then
            allocate(s(m, na))
            call overlap(n, ld, m, v, na, w, s)
            if (n > 0) call zgemm('N', 'N', n, na, m, -one, v, ld, s, m, one, w, ld)
            deallocate(s)
         end if
         ! unit columns, then w <- w U ev^(-1/2) with the overlap matrix
         allocate(s(na, na), ev(na))
         call overlap(n, ld, na, w, na, w, s)
         do i = 1, na
            w(:,i) = w(:,i)/sqrt(max(real(s(i,i)), tiny(1.0_dp)))
         end do
         call overlap(n, ld, na, w, na, w, s)
         call small_eigen(na, s, ev)
         k = 0
         do i = 1, na
            if (ev(i) < 1.0e-10_dp) cycle
            k = k + 1
            s(:,k) = s(:,i)/sqrt(ev(i))
         end do
         allocate(t(ld, max(1, k)))
         t = zero
         if (n > 0 .and. k > 0) call zgemm('N', 'N', n, k, na, one, w, ld, s, na, zero, t, ld)
         w(:, 1:k) = t(:, 1:k)
         na = k
         deallocate(s, ev, t)
      end do
   end subroutine orthogonalise

   !> Eigenvalues and vectors of a small matrix: solved on rank 0 and sent
   !> to the others, so that all ranks go on with identical numbers.
   subroutine small_eigen(n, a, ev)
      integer,     intent(in)    :: n
      complex(dp), intent(inout) :: a(n,n)
      real(dp),    intent(inout) :: ev(:)
      complex(dp), allocatable :: work(:)
      real(dp),    allocatable :: rwork(:)
      integer :: info
      if (ionode) then
         allocate(work(max(1, 66*n)), rwork(max(1, 3*n)))
         call zheev('V', 'U', n, a, n, ev, work, size(work), rwork, info)
         if (info /= 0) call bee_error('small_eigen', 'ZHEEV failed')
      end if
      call para_bcast(ev(1:n))
      call para_bcast(a)
   end subroutine small_eigen

   ! ------------------------------------------------- continued fraction
   !> eps_j(w) of the three directions j from the start vectors phi(nloc,3):
   !>   sum_S f_S [1/(E_S - w - i dl) + 1/(E_S + w + i dl)],  f_S = |<S|phi_j>|^2
   !> f_S and E_S are never computed: the Lanczos coefficients a, b of phi_j
   !> give <phi|(z - H)^-1|phi> = |phi|^2/(z - a_1 - b_1^2/(z - a_2 - ...)).
   !> For h%squared (E_S^2 eigenvalues) the bracket is 2 E_S/(E_S^2 - z^2) and
   !> phi holds the factor sqrt(E): the result is -2 <phi|(z^2 - H)^-1|phi>.
   !> Stops when the largest change of Im over 'every' steps is below tol
   !> (relative to the maximum), twice in a row.
   subroutine lanczos_epsilon(h, phi, omega, dl, tol, maxit, im, re, verbose)
      type(two_particle_h), intent(in)    :: h
      complex(dp),          intent(inout) :: phi(:,:)
      real(dp),             intent(in)    :: omega(:), dl, tol
      integer,              intent(in)    :: maxit
      real(dp),             intent(out)   :: im(:,:), re(:,:)    !< (3, n_omega)
      logical,              intent(in)    :: verbose
      complex(dp), allocatable :: q0(:,:), q1(:,:), hq(:,:)
      real(dp),    allocatable :: a(:,:), b(:,:), old(:,:)
      real(dp) :: norm2(3), x(3), change
      integer  :: it, j, n, ld, nm(3), good
      integer, parameter :: every = 50
      n = h%nloc; ld = max(1, n)
      allocate(q0(ld,3), q1(ld,3), hq(ld,3), a(3,maxit), b(3,maxit), old(3,size(omega)))
      do j = 1, 3
         norm2(j) = sum(abs(phi(1:n,j))**2)
      end do
      call para_sum(norm2)
      nm = 0; good = 0; change = 1.0_dp
      q0 = zero; q1 = zero; old = 0.0_dp; a = 0.0_dp; b = 0.0_dp
      where (norm2 <= 1.0e-14_dp*maxval(norm2)) norm2 = 0.0_dp
      do j = 1, 3
         if (norm2(j) > 0.0_dp) q1(1:n,j) = phi(1:n,j)/sqrt(norm2(j))
      end do
      do it = 1, min(maxit, 100*h%nt)
         call h_apply(h, 3, q1, hq)
         do j = 1, 3
            x(j) = real(sum(conjg(q1(1:n,j))*hq(1:n,j)))
         end do
         call para_sum(x)
         a(:,it) = x
         do j = 1, 3
            hq(1:n,j) = hq(1:n,j) - x(j)*q1(1:n,j)
            if (it > 1) hq(1:n,j) = hq(1:n,j) - b(j,it-1)*q0(1:n,j)
         end do
         do j = 1, 3
            x(j) = sum(abs(hq(1:n,j))**2)
         end do
         call para_sum(x)
         b(:,it) = sqrt(x)
         do j = 1, 3
            if (norm2(j) <= 0.0_dp .or. nm(j) > 0) cycle
            if (b(j,it) < 1.0e-12_dp) then          ! invariant space: exact
               nm(j) = it
               q0(:,j) = zero; q1(:,j) = zero
               cycle
            end if
            q0(:,j) = q1(:,j)
            q1(1:n,j) = hq(1:n,j)/b(j,it)
         end do
         if (mod(it, every) == 0 .or. it == maxit .or. all(nm > 0 .or. norm2 <= 0.0_dp)) then
            call evaluate(it)
            change = maxval(abs(im - old))/max(maxval(abs(im)), tiny(1.0_dp))
            old = im
            if (verbose .and. ionode) write(stdout,'(a,i6,a,es9.2)') &
               '   Lanczos step', it, ': largest change of Im eps', change
            good = good + 1
            if (change > tol) good = 0
            if (good >= 2 .or. all(nm > 0 .or. norm2 <= 0.0_dp)) exit
         end if
      end do
      if (ionode) then
         if (good < 2 .and. .not. all(nm > 0 .or. norm2 <= 0.0_dp)) then
            write(stdout,'(a,i0,a,es9.2,a)') ' WARNING: epsilon not converged in ', maxit, &
               ' Lanczos steps (last change', change, '): increase max_lanczos'
         else
            write(stdout,'(a,i0,a)') ' epsilon converged in ', min(it, maxit), ' Lanczos steps'
         end if
      end if
   contains
      subroutine evaluate(m)
         integer, intent(in) :: m
         complex(dp) :: gr, ga, zr, za
         integer :: i, l, jj, ml
         do i = 1, size(omega)
            do jj = 1, 3
               ml = m
               if (nm(jj) > 0) ml = nm(jj)
               gr = zero; ga = zero
               zr = cmplx( omega(i), dl, dp); za = cmplx(-omega(i), dl, dp)
               if (h%squared) zr = zr**2
               do l = ml, 1, -1
                  if (l < ml) then
                     gr = b(jj,l)**2*gr; ga = b(jj,l)**2*ga
                  end if
                  gr = 1.0_dp/(zr - a(jj,l) - gr)
                  ga = 1.0_dp/(za - a(jj,l) - ga)
               end do
               ! sum f/(w - E + i dl) = gr, sum f/(-w - E + i dl) = ga
               re(jj,i) = -norm2(jj)*(real(gr) + real(ga))
               im(jj,i) = -norm2(jj)*(aimag(gr) - aimag(ga))
               if (h%squared) then
                  re(jj,i) = -2.0_dp*norm2(jj)*real(gr)
                  im(jj,i) = -2.0_dp*norm2(jj)*aimag(gr)
               end if
            end do
         end do
      end subroutine evaluate
   end subroutine lanczos_epsilon

   ! ------------------------------------------------------------ ScaLAPACK
   !> All eigenvalues ev(nt) and eigenvectors: x(nt, columns of this rank),
   !> state i on rank block_owner(nt, i). f is destroyed: the full kernel
   !> S K S of h with the factored kernels already added.
   subroutine diag_scalapack(h, ev, x)
      type(two_particle_h),     intent(inout) :: h
      real(dp),                 intent(out)   :: ev(:)
      complex(dp), allocatable, intent(out)   :: x(:,:)
#ifdef BEE_SCALAPACK
      complex(dp), allocatable :: a(:,:), z(:,:), work(:), col(:,:)
      real(dp),    allocatable :: rwork(:)
      integer,     allocatable :: iwork(:)
      complex(dp) :: wq(1)
      real(dp)    :: rq(1)
      integer     :: iq(1)
      integer :: ctx1, ctx2, nprow, npcol, myrow, mycol, my1r, my1c, nb1, ma, na, info
      integer :: d1(9), d2(9), i, p, n, lw, lrw, liw, c0, c1, q0, q1, m
      integer, parameter :: panel = 1024
      integer :: nb
      integer, external :: numroc
      external :: blacs_get, blacs_gridinit, blacs_gridinfo, blacs_gridexit, descinit, &
                  pzgemr2d, pzheevd

      n = h%nt
      nprow = int(sqrt(real(nproc, dp)) + 1.0e-6_dp)
      do while (mod(nproc, nprow) /= 0)
         nprow = nprow - 1
      end do
      npcol = nproc/nprow
      if (npcol > n) call bee_error('diag_scalapack', 'more MPI processes than states')
      nb = min(64, n/npcol)            ! PZHEEVD needs a block on every process
      nb1 = max(1, (n + nproc - 1)/nproc)
      call blacs_get(-1, 0, ctx1)
      call blacs_gridinit(ctx1, 'R', 1, nproc)
      call blacs_gridinfo(ctx1, i, p, my1r, my1c)
      call blacs_get(-1, 0, ctx2)
      call blacs_gridinit(ctx2, 'R', nprow, npcol)
      call blacs_gridinfo(ctx2, i, p, myrow, mycol)
      ma = numroc(n, nb, myrow, 0, nprow)
      na = numroc(n, nb, mycol, 0, npcol)
      call descinit(d1, n, n, n, nb1, 0, 0, ctx1, n, info)
      call descinit(d2, n, n, nb, nb, 0, 0, ctx2, max(1, ma), info)

      ! the columns of H of this rank
      allocate(col(n, max(1, h%nloc)))
      col = zero
      do i = 1, h%nloc
         p = h%c0 + i - 1
         if (p <= h%np) then
            if (allocated(h%k)) col(1:h%np, i) = h%k(:, i)
            if (h%npole > 0) col(h%np+1:, i) = conjg(h%g(i,:))
         end if
         col(p, i) = col(p, i) + h%d(i)
      end do
      if (allocated(h%k)) deallocate(h%k)
      if (h%npole > 0) then                    ! columns of the poles
         allocate(z(n, h%npole))
         z = zero
         z(h%c0:h%c0+h%nl-1, :) = h%g(1:h%nl, :)
         call para_sum(z)
         do i = h%nl + 1, h%nloc
            p = h%c0 + i - 1
            col(1:h%np, i) = z(1:h%np, p - h%np)
         end do
         deallocate(z)
      end if

      allocate(a(max(1, ma), max(1, na)))
      do i = 1, n, panel                       ! in panels: short MPI messages
         m = min(panel, n - i + 1)
         call pzgemr2d(n, m, col, 1, i, d1, a, 1, i, d2, ctx1)
      end do
      deallocate(col)
      allocate(z(max(1, ma), max(1, na)))
      call pzheevd('V', 'L', n, a, 1, 1, d2, ev, z, 1, 1, d2, wq, -1, rq, -1, iq, -1, info)
      lw  = int(real(wq(1))) + 1
      lrw = max(int(rq(1)), 1 + 9*n + 3*max(1, ma)*max(1, na)) + 1
      liw = max(iq(1), 7*n + 8*npcol + 2)
      allocate(work(lw), rwork(lrw), iwork(liw))
      call pzheevd('V', 'L', n, a, 1, 1, d2, ev, z, 1, 1, d2, work, lw, rwork, lrw, &
                   iwork, liw, info)
      if (info /= 0) call bee_error('diag_scalapack', 'PZHEEVD failed')
      deallocate(a, work, rwork, iwork)
      call block_range(n, rank, c0, c1)
      allocate(x(n, max(1, c1-c0+1)))
      do q0 = 1, n, panel
         q1 = min(q0 + panel - 1, n)
         call pzgemr2d(n, q1-q0+1, z, 1, q0, d2, x, 1, q0, d1, ctx1)
      end do
      call blacs_gridexit(ctx1)
      call blacs_gridexit(ctx2)
#else
      ev = 0.0_dp
      allocate(x(1, 1))
      call bee_error('diag_scalapack', 'BEE was compiled without ScaLAPACK for '// &
                     'this matrix; use make SCALAPACK=yes or solver = ''iterative''')
      if (h%nt < 0) x = zero
#endif
   end subroutine diag_scalapack

end module bee_solver
