!> Non-local part of norm-conserving pseudopotentials (UPF files of the save
!> directory): matrix elements of i[V_nl, r] = d V_nl(k)/dk, the term that the
!> momentum operator misses in the velocity v = p + i[V_nl, r].
!>
!>   V_nl(K,K') = sum_{a,ij,m} conj(b_i(K)) D_ij b_j(K'),    K = k + G
!>   b_i(K)     = 4 pi/sqrt(V) exp(iK.t_a) T_i(|K|) R_lm(K)
!>   T_i(q)     = int r beta_i(r) r^(l+1) g_l(qr) dr,   g_l(x) = j_l(x)/x^l
!> R_lm(K) = |K|^l Y_lm are real solid harmonics (l <= 3). The gradient is
!>   grad(T R) = T grad R - K R U,  U(q) = int r beta(r) r^(l+3) g_(l+1)(qr) dr,
!> which has no singularity at K = 0; the phases exp(iK.t_a) drop out of dV/dk.
!> T and U are tabulated (step dq) and interpolated (4 points).
!> Fully relativistic files are averaged over j = l +- 1/2 (see average_j).
module bee_pseudo
   use bee_kinds
   use bee_parallel,  only: bee_error
   use bee_io,        only: to_lower
   use bee_qe_save,   only: qe_save, read_whole_file, find_tag, get_tag, attr_text
   implicit none
   private
   public :: pseudo_set, pseudo_setup, pseudo_velocity

   real(dp), parameter :: dq = 0.01_dp

   type :: species
      integer :: nbeta = 0
      integer,  allocatable :: l(:)
      real(dp), allocatable :: r(:), rw(:)       !< mesh, integration weights
      real(dp), allocatable :: rbeta(:,:)        !< r beta_i(r)
      real(dp), allocatable :: d(:,:)            !< D_ij (Hartree)
      real(dp), allocatable :: t(:,:), u(:,:)    !< tables T_i, U_i
   end type species

   type :: pseudo_set
      logical :: active = .false.
      real(dp) :: volume = 0.0_dp, qmax = 0.0_dp
      type(species), allocatable :: sp(:)
      integer,       allocatable :: ityp(:)      !< species of each atom
      real(dp),      allocatable :: tau(:,:)
   end type pseudo_set

contains

   !> Read the UPF files of the save directory. ps%active = .false. (with a
   !> message) if a file is missing or is not norm-conserving.
   subroutine pseudo_setup(s, ps)
      type(qe_save),    intent(in)  :: s
      type(pseudo_set), intent(out) :: ps
      character(len=:), allocatable :: why, f
      integer :: i, j
      logical :: ex
      allocate(ps%sp(s%ntyp), ps%ityp(s%nat))
      ps%tau = s%tau
      ps%volume = abs(dot_product(s%avec(:,1), cross(s%avec(:,2), s%avec(:,3))))
      why = ''
      if (s%ntyp == 0) why = 'no pseudopotential names in data-file-schema.xml'
      do i = 1, s%ntyp
         f = trim(s%dir)//'/'//trim(s%spfile(i))
         inquire(file=f, exist=ex)
         if (.not. ex) then
            why = f//' not found'
         else
            call read_upf(f, ps%sp(i), why)
         end if
         if (len(why) > 0) exit
      end do
      ps%ityp = 0
      do i = 1, s%nat
         do j = 1, s%ntyp
            if (s%atm(i) == s%spname(j)) ps%ityp(i) = j
         end do
      end do
      if (len(why) == 0 .and. any(ps%ityp == 0)) why = 'atom without species'
      ps%active = len(why) == 0
      if (ps%active) then
         write(stdout,'(a)') ' velocity: p + i[V_nl, r], non-local pseudopotential from'
         do i = 1, s%ntyp
            write(stdout,'(3a,i0,a)') '   ', trim(s%dir)//'/', trim(s%spfile(i))//' (', &
               ps%sp(i)%nbeta, ' projectors)'
         end do
      else
         write(stdout,'(a)') ' WARNING: dipoles and velocities without the non-local'// &
            ' pseudopotential term: '//why
      end if
   end subroutine pseudo_setup

   !> One UPF file, version 1 or 2.
   subroutine read_upf(fname, sp, why)
      character(len=*),              intent(in)    :: fname
      type(species),                 intent(out)   :: sp
      character(len=:), allocatable, intent(inout) :: why
      character(len=:), allocatable :: x, h, c, o
      character(len=16)  :: w(2), num
      character(len=32)  :: kind
      real(dp), allocatable :: rab(:), v(:)
      integer :: p, q, n, i, j, k, nd, kk, ios, np
      logical :: v2, so
      real(dp), allocatable :: jj(:)

      so = .false.
      call read_whole_file(fname, x)
      p = 1
      if (.not. find_tag(x, 'PP_HEADER', p)) then
         why = trim(fname)//' is not a UPF file'
         return
      end if
      v2 = index(x, '<UPF version') > 0
      call get_tag(x, 'PP_HEADER', p, h, o)
      if (v2) then
         kind = attr_text(o, 'pseudo_type')
         if (adjustl(kind) /= 'NC' .and. adjustl(kind) /= 'SL') then
            why = trim(fname)//' is not norm-conserving'
         end if
         so = yes(attr_text(o, 'has_so'))
         if (len(why) > 0) return
         read(o(index(o, 'mesh_size=')+11:), *) num
         read(num(:scan(num, '"')-1), *) n
         read(o(index(o, 'number_of_proj=')+16:), *) num
         read(num(:scan(num, '"')-1), *) sp%nbeta
      else
         if (index(h, ' NC ') == 0) then
            why = trim(fname)//' is not norm-conserving'
            return
         else if (find_tag(x, 'PP_ADDINFO', 1)) then
            why = trim(fname)//' has spin-orbit projectors in UPF version 1'
            return
         end if
         ! 'n   Number of points in mesh', 'nwfc nbeta   Number of Wavefunctions'
         q = index(h, 'Number of points')
         if (q == 0) q = index(h, 'Number of Points')
         call last_ints(h(:q-1), 1, n)
         q = index(h, 'Number of Wavef')
         call last_ints(h(:q-1), 1, sp%nbeta)
      end if
      p = 1
      allocate(sp%r(n), rab(n), sp%rw(n), sp%rbeta(n, sp%nbeta), sp%l(sp%nbeta), &
               sp%d(sp%nbeta, sp%nbeta))
      call get_tag(x, 'PP_R', p, c)
      read(c, *) sp%r
      p = 1
      call get_tag(x, 'PP_RAB', p, c)
      read(c, *) rab
      sp%rbeta = 0.0_dp; sp%d = 0.0_dp
      p = 1
      np = 0
      do i = 1, sp%nbeta
         if (v2) then
            write(num, '(i0)') i
            p = 1
            call get_tag(x, 'PP_BETA.'//trim(num), p, c, o)
            read(c, *) sp%rbeta(:,i)
            c = attr_text(o, 'angular_momentum')
            read(c, *) sp%l(i)
            c = attr_text(o, 'cutoff_radius_index')
            read(c, *) kk
            if (kk <= 0) kk = n
         else
            call get_tag(x, 'PP_BETA', p, c)
            read(c, *) j, sp%l(i), w, kk
            read(c, *) j, sp%l(i), w, kk, sp%rbeta(1:kk,i)
         end if
         np = max(np, min(kk, n))
         if (sp%l(i) > 3) why = trim(fname)//' has projectors with l > 3'
      end do
      if (sp%nbeta > 0) then
         p = 1
         call get_tag(x, 'PP_DIJ', p, c)
         if (v2) then
            allocate(v(sp%nbeta**2))
            read(c, *) v
            sp%d = reshape(v, [sp%nbeta, sp%nbeta])
         else
            read(c, *) nd
            c = c(index(c, 'Dij')+3:)
            allocate(v(3*nd))
            read(c, *, iostat=ios) v
            if (ios /= 0) call bee_error('read_upf', 'cannot read PP_DIJ of '//trim(fname))
            do k = 1, nd
               i = nint(v(3*k-2)); j = nint(v(3*k-1))
               sp%d(i,j) = v(3*k); sp%d(j,i) = v(3*k)
            end do
         end if
         sp%d = 0.5_dp*sp%d                            ! Ry -> Hartree
      end if
      if (so .and. len(why) == 0) then
         allocate(jj(sp%nbeta))
         do i = 1, sp%nbeta
            write(num, '(i0)') i
            p = 1
            call get_tag(x, 'PP_RELBETA.'//trim(num), p, c, o)
            c = attr_text(o, 'jjj')
            read(c, *) jj(i)
         end do
         call average_j(sp, jj, why)
         if (len(why) > 0) then
            why = trim(fname)//why
            return
         end if
      end if
      ! Simpson weights up to the largest cut-off radius (odd number of points)
      sp%rw = 0.0_dp
      if (mod(np, 2) == 0) np = merge(np + 1, np - 1, np < n)
      do i = 2, np - 1, 2
         sp%rw(i-1:i+1) = sp%rw(i-1:i+1) + rab(i-1:i+1)*[1.0_dp, 4.0_dp, 1.0_dp]/3.0_dp
      end do
   end subroutine read_upf

   !> Projectors of a fully relativistic file for a run without spin-orbit:
   !> each pair j = l +- 1/2 becomes one projector, as in pw.x (average_pp):
   !>   D = [(l+1) D+ + l D-]/(2l+1),
   !>   b = [(l+1) sqrt(|D+/D|) b+ + l sqrt(|D-/D|) b-]/(2l+1).
   subroutine average_j(sp, jj, why)
      type(species),                 intent(inout) :: sp
      real(dp),                      intent(in)    :: jj(:)
      character(len=:), allocatable, intent(inout) :: why
      real(dp), allocatable :: b(:,:), d(:,:)
      integer,  allocatable :: lb(:)
      real(dp) :: v
      integer  :: i, n, l, up, dn
      allocate(b, mold=sp%rbeta)
      allocate(d, mold=sp%d)
      allocate(lb(sp%nbeta))
      d = 0.0_dp
      n = 0
      i = 1
      do while (i <= sp%nbeta)
         l = sp%l(i)
         n = n + 1
         lb(n) = l
         if (l == 0) then
            b(:,n) = sp%rbeta(:,i)
            d(n,n) = sp%d(i,i)
            i = i + 1
            cycle
         end if
         up = 0; dn = 0
         if (i < sp%nbeta) then
            if (sp%l(i+1) == l .and. abs(jj(i) + jj(i+1) - 2*l) < 1.0e-6_dp) then
               up = merge(i, i+1, jj(i) > jj(i+1))
               dn = 2*i + 1 - up
            end if
         end if
         if (up == 0) then
            why = ' has unpaired spin-orbit projectors'
            return
         end if
         v = ((l+1)*sp%d(up,up) + l*sp%d(dn,dn))/(2*l+1)
         if (v == 0.0_dp) then
            b(:,n) = 0.0_dp
         else
            b(:,n) = ((l+1)*sqrt(abs(sp%d(up,up)/v))*sp%rbeta(:,up) &
                      + l*sqrt(abs(sp%d(dn,dn)/v))*sp%rbeta(:,dn))/(2*l+1)
         end if
         d(n,n) = v
         i = i + 2
      end do
      sp%nbeta = n
      sp%l     = lb(1:n)
      sp%rbeta = b(:,1:n)
      sp%d     = d(1:n,1:n)
   end subroutine average_j

   logical function yes(a)
      character(len=*), intent(in) :: a
      yes = index('t1.', to_lower(a(1:1))) > 0
      if (a(1:1) == '.') yes = to_lower(a(2:2)) == 't'
   end function yes

   !> The integer number `last` from the end of string a.
   subroutine last_ints(a, last, n)
      character(len=*), intent(in)  :: a
      integer,          intent(in)  :: last
      integer,          intent(out) :: n
      integer :: q, e, i
      e = len_trim(a)
      do i = 1, last
         q = index(a(:e), ' ', back=.true.)
         if (i == last) read(a(q+1:e), *) n
         e = len_trim(a(:q))
      end do
   end subroutine last_ints

   !> Tables T_i and U_i up to |K| = qmax.
   subroutine tabulate(ps, qmax)
      type(pseudo_set), intent(inout) :: ps
      real(dp),         intent(in)    :: qmax
      integer  :: is, i, iq, nq, n
      real(dp) :: q
      ps%qmax = qmax
      nq = int(qmax/dq) + 4
      do is = 1, size(ps%sp)
         associate (sp => ps%sp(is))
            if (allocated(sp%t)) deallocate(sp%t, sp%u)
            allocate(sp%t(0:nq, sp%nbeta), sp%u(0:nq, sp%nbeta))
            n = count(sp%rw > 0.0_dp)
            !$omp parallel do private(iq, q) collapse(2)
            do i = 1, sp%nbeta
               do iq = 0, nq
                  q = iq*dq
                  sp%t(iq,i) = sum(sp%rw(1:n)*sp%rbeta(1:n,i)*sp%r(1:n)**(sp%l(i)+1) &
                                   *bessel_ratio(sp%l(i), q*sp%r(1:n)))
                  sp%u(iq,i) = sum(sp%rw(1:n)*sp%rbeta(1:n,i)*sp%r(1:n)**(sp%l(i)+3) &
                                   *bessel_ratio(sp%l(i)+1, q*sp%r(1:n)))
               end do
            end do
         end associate
      end do
   end subroutine tabulate

   !> j_l(x)/x^l.
   elemental real(dp) function bessel_ratio(l, x) result(g)
      integer,  intent(in) :: l
      real(dp), intent(in) :: x
      real(dp) :: a, b, c, t, y
      integer  :: i
      if (x < 1.0_dp + l) then                 ! power series
         t = 1.0_dp
         do i = 1, l
            t = t/(2*i + 1)
         end do
         g = t
         y = -0.5_dp*x*x
         do i = 1, 40
            t = t*y/(i*(2.0_dp*(l + i) + 1.0_dp))
            g = g + t
            if (abs(t) < 1.0e-17_dp*abs(g)) exit
         end do
      else                                     ! upward recurrence
         a = sin(x)/x
         if (l == 0) then
            g = a
            return
         end if
         b = (a - cos(x))/x
         do i = 1, l - 1
            c = (2*i + 1)*b/x - a
            a = b
            b = c
         end do
         g = b/x**l
      end if
   end function bessel_ratio

   !> Real solid harmonics r^l Y_lm of a vector and their gradients.
   pure subroutine solid_harmonics(l, k, y, g)
      integer,  intent(in)  :: l
      real(dp), intent(in)  :: k(3)
      real(dp), intent(out) :: y(7), g(3,7)
      real(dp) :: x, yy, z, r2, c
      x = k(1); yy = k(2); z = k(3); r2 = x*x + yy*yy + z*z
      y = 0.0_dp; g = 0.0_dp
      select case (l)
      case (0)
         y(1) = sqrt(1.0_dp/(4.0_dp*pi))
      case (1)
         c = sqrt(3.0_dp/(4.0_dp*pi))
         y(1:3) = c*k
         g(1,1) = c; g(2,2) = c; g(3,3) = c
      case (2)
         c = sqrt(15.0_dp/(4.0_dp*pi))
         y(1) = c*x*yy;  g(:,1) = c*[yy, x, 0.0_dp]
         y(2) = c*yy*z;  g(:,2) = c*[0.0_dp, z, yy]
         y(3) = c*x*z;   g(:,3) = c*[z, 0.0_dp, x]
         y(4) = 0.5_dp*c*(x*x - yy*yy); g(:,4) = c*[x, -yy, 0.0_dp]
         c = sqrt(5.0_dp/(16.0_dp*pi))
         y(5) = c*(3.0_dp*z*z - r2)
         g(:,5) = c*[-2.0_dp*x, -2.0_dp*yy, 4.0_dp*z]
      case (3)
         c = sqrt(7.0_dp/(16.0_dp*pi))
         y(1) = c*z*(5.0_dp*z*z - 3.0_dp*r2)
         g(:,1) = c*[-6.0_dp*x*z, -6.0_dp*yy*z, 9.0_dp*z*z - 3.0_dp*r2]
         c = sqrt(21.0_dp/(32.0_dp*pi))
         y(2) = c*x*(5.0_dp*z*z - r2)
         g(:,2) = c*[5.0_dp*z*z - r2 - 2.0_dp*x*x, -2.0_dp*x*yy, 8.0_dp*x*z]
         y(3) = c*yy*(5.0_dp*z*z - r2)
         g(:,3) = c*[-2.0_dp*x*yy, 5.0_dp*z*z - r2 - 2.0_dp*yy*yy, 8.0_dp*yy*z]
         c = sqrt(105.0_dp/(16.0_dp*pi))
         y(4) = c*z*(x*x - yy*yy)
         g(:,4) = c*[2.0_dp*x*z, -2.0_dp*yy*z, x*x - yy*yy]
         y(5) = 2.0_dp*c*x*yy*z
         g(:,5) = 2.0_dp*c*[yy*z, x*z, x*yy]
         c = sqrt(35.0_dp/(32.0_dp*pi))
         y(6) = c*x*(x*x - 3.0_dp*yy*yy)
         g(:,6) = c*[3.0_dp*(x*x - yy*yy), -6.0_dp*x*yy, 0.0_dp]
         y(7) = c*yy*(3.0_dp*x*x - yy*yy)
         g(:,7) = c*[6.0_dp*x*yy, 3.0_dp*(x*x - yy*yy), 0.0_dp]
      end select
   end subroutine solid_harmonics

   !> vnl(n,m,:) = <n| dV_nl/dk |m> (atomic units) for the states cb(G,n) with
   !> plane waves K = kg(:,G) (1/bohr).
   subroutine pseudo_velocity(ps, kg, cb, vnl)
      type(pseudo_set),         intent(inout) :: ps
      real(dp),                 intent(in)    :: kg(:,:)
      complex(dp),              intent(in)    :: cb(:,:)
      complex(dp), allocatable, intent(out)   :: vnl(:,:,:)
      real(dp),    allocatable :: q(:), y(:,:,:), gy(:,:,:,:), t(:,:), u(:,:)
      complex(dp), allocatable :: ph(:), b(:,:,:), pr(:,:,:), z(:,:)
      real(dp) :: x, w(4)
      integer  :: ng, nb, ia, is, i, j, l, m, ig, iq, a, nproj
      integer, allocatable :: first(:)
      ng = size(kg, 2); nb = size(cb, 2)
      q = sqrt(sum(kg**2, 1))
      if (maxval(q) > ps%qmax) call tabulate(ps, 1.1_dp*maxval(q) + 0.5_dp)
      allocate(vnl(nb, nb, 3), y(7, ng, 0:3), gy(3, 7, ng, 0:3), ph(ng), z(nb, nb))
      vnl = zero
      do l = 0, 3
         do ig = 1, ng
            call solid_harmonics(l, kg(:,ig), y(:,ig,l), gy(:,:,ig,l))
         end do
      end do
      do is = 1, size(ps%sp)
         associate (sp => ps%sp(is))
            if (sp%nbeta == 0) cycle
            ! radial functions at |K|
            if (allocated(t)) deallocate(t, u)
            allocate(t(ng, sp%nbeta), u(ng, sp%nbeta))
            do ig = 1, ng
               iq = max(1, int(q(ig)/dq))
               x  = q(ig)/dq - iq                       ! points iq-1 .. iq+2
               w  = [-x*(x-1)*(x-2)/6, (x+1)*(x-1)*(x-2)/2, -(x+1)*x*(x-2)/2, &
                     (x+1)*x*(x-1)/6]
               do i = 1, sp%nbeta
                  t(ig,i) = sum(w*sp%t(iq-1:iq+2,i))
                  u(ig,i) = sum(w*sp%u(iq-1:iq+2,i))
               end do
            end do
            if (allocated(first)) deallocate(first)
            allocate(first(sp%nbeta))
            nproj = 0
            do i = 1, sp%nbeta
               first(i) = nproj
               nproj = nproj + 2*sp%l(i) + 1
            end do
            if (allocated(b)) deallocate(b, pr)
            allocate(b(ng, nproj, 0:3), pr(nproj, nb, 0:3))
            do ia = 1, size(ps%ityp)
               if (ps%ityp(ia) /= is) cycle
               do ig = 1, ng
                  x = dot_product(kg(:,ig), ps%tau(:,ia))
                  ph(ig) = cmplx(cos(x), sin(x), dp)*4.0_dp*pi/sqrt(ps%volume)
               end do
               do i = 1, sp%nbeta
                  l = sp%l(i)
                  do m = 1, 2*l + 1
                     do ig = 1, ng
                        b(ig, first(i)+m, 0) = ph(ig)*t(ig,i)*y(m,ig,l)
                        do a = 1, 3
                           b(ig, first(i)+m, a) = ph(ig)*(t(ig,i)*gy(a,m,ig,l) &
                                                  - kg(a,ig)*y(m,ig,l)*u(ig,i))
                        end do
                     end do
                  end do
               end do
               do a = 0, 3
                  call zgemm('T', 'N', nproj, nb, ng, (1.0_dp,0.0_dp), b(:,:,a), ng, &
                             cb, ng, zero, pr(:,:,a), nproj)
               end do
               do i = 1, sp%nbeta
                  do j = 1, sp%nbeta
                     l = sp%l(i)
                     if (sp%l(j) /= l .or. sp%d(i,j) == 0.0_dp) cycle
                     do a = 1, 3
                        z = sp%d(i,j)*matmul(conjg(transpose(pr(first(i)+1:first(i)+2*l+1,:,a))), &
                                             pr(first(j)+1:first(j)+2*l+1,:,0))
                        vnl(:,:,a) = vnl(:,:,a) + z + conjg(transpose(z))
                     end do
                  end do
               end do
            end do
         end associate
      end do
   end subroutine pseudo_velocity

   pure function cross(a, b) result(c)
      real(dp), intent(in) :: a(3), b(3)
      real(dp) :: c(3)
      c = [a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), a(1)*b(2)-a(2)*b(1)]
   end function cross

end module bee_pseudo
