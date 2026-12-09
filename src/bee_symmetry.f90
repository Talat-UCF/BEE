!> Symmetry unfolding: from the k-points of a QE save directory (the
!> irreducible wedge of a run with symmetry, or the full mesh of a run
!> with nosym/noinv) to every point of the full uniform k-point mesh.
!>
!> A crystal symmetry {R|t} maps r -> R r + t. If psi_nk is an eigenstate
!> at k, then psi(R^-1 (r - t)) is an eigenstate at R k with the same
!> energy; in plane waves
!>     C_{Rk}(R G) = C_k(G) exp(-i R(k+G).t).
!> Time reversal (collinear spin) gives C_{-k}(-G) = conjg(C_k(G)).
!> R acts on the Miller indices of G as an integer matrix, so a state is
!> unfolded by relabelling its own Miller indices and multiplying by a
!> phase: no search in a G-vector table, no FFT, and no condition on the
!> fractional translations (they need not fit the FFT grid).
!>
!> Checks done before anything is written:
!>  - every operation maps the crystal onto itself (atoms of the XML file);
!>    this also fixes the convention of the matrices in the file, so the
!>    reader does not depend on the QE version;
!>  - every mesh point is reached, and the number of mesh points reached
!>    from each saved k-point matches its weight in QE (the star sizes).
!> A saved k-point with operation 1 (identity) and no time reversal is
!> used as it is, so a full-mesh save directory is imported unchanged.
!> The rotated states differ from those of a nosym run only by a phase
!> per state (or a unitary mixing inside a degenerate group), which
!> leaves energies, densities, kernels and exciton energies unchanged.
module bee_symmetry
   use bee_kinds
   use bee_parallel, only: bee_error
   use bee_qe_save
   implicit none
   private
   public :: sym_setup, kmesh_map, unfold_wfc

   !> One crystal symmetry {R|t}: r -> R r + t.
   type, public :: sym_op
      real(dp) :: r(3,3) = 0.0_dp   !< rotation, Cartesian
      real(dp) :: rtt(3) = 0.0_dp   !< R^T t (bohr), for the phase
      integer  :: mk(3,3) = 0       !< R on crystal coordinates of k and G
   end type sym_op

   !> Where the state at one full-mesh point comes from.
   type, public :: kmap
      integer  :: ik = 0            !< k-point of the save directory
      integer  :: isym = 0          !< symmetry operation (1 = identity)
      logical  :: tr = .false.      !< time reversal after the rotation
      integer  :: g0(3) = 0         !< Miller shift back onto the mesh point
      real(dp) :: xk(3) = 0.0_dp    !< k of the mesh point (1/bohr), Cartesian
   end type kmap

contains

   !> Symmetry operations of the save directory, in Cartesian form, after
   !> checking that they map the atoms onto themselves. info describes
   !> the outcome for the output file.
   subroutine sym_setup(s, ops, info)
      type(qe_save),             intent(in)  :: s
      type(sym_op), allocatable, intent(out) :: ops(:)
      character(len=*),          intent(out) :: info
      real(dp) :: ainv(3,3), binv(3,3), m(3,3), r(3,3), t(3), x(3,3)
      integer  :: nsym, conv, isym
      logical  :: ok
      ! conventions tried for the matrix and translation in the XML file;
      ! the first is that of QE 6.4 to 7.4
      logical, parameter :: transp(4) = [.true., .true., .false., .false.]
      real(dp), parameter :: tsign(4) = [-1.0_dp, 1.0_dp, -1.0_dp, 1.0_dp]

      nsym = max(s%nsym, 1)
      allocate(ops(nsym))
      ainv = inv3(s%avec)
      binv = inv3(s%bvec)
      if (s%nsym == 0) then               ! no symmetry section: identity
         ops(1)%r = ident()
         ops(1)%mk = nint(ident())
         info = 'no symmetry operations in the file (identity only)'
         return
      end if
      do conv = 1, 4
         ok = .true.
         do isym = 1, nsym
            m = s%srot(:,:,isym)
            if (transp(conv)) m = transpose(m)
            r = matmul(s%avec, matmul(m, ainv))
            t = tsign(conv)*matmul(s%avec, s%sft(:,isym))
            if (maxval(abs(matmul(r, transpose(r)) - ident())) > 1.0e-6_dp) then
               ok = .false.; exit
            end if
            if (.not. maps_atoms(s, r, t, ainv)) then
               ok = .false.; exit
            end if
            x = matmul(binv, matmul(r, s%bvec))
            if (maxval(abs(x - nint(x))) > 1.0e-6_dp) then
               ok = .false.; exit
            end if
            ops(isym)%r = r
            ops(isym)%rtt = matmul(transpose(r), t)
            ops(isym)%mk = nint(x)
         end do
         if (ok) exit
      end do
      if (.not. ok) call bee_error('sym_setup', 'the symmetry operations in'// &
         ' the save directory do not map the atoms onto themselves in any'// &
         ' known convention. Please report this; meanwhile run the nscf with'// &
         ' nosym = .true. and noinv = .true.')
      if (maxval(abs(ops(1)%r - ident())) > 1.0e-8_dp .or. &
          maxval(abs(ops(1)%rtt)) > 1.0e-8_dp) &
         call bee_error('sym_setup', 'the first symmetry operation is not'// &
         ' the identity')
      write(info,'(i0,a)') nsym, ' symmetry operations, all checked on the atoms'
   end subroutine sym_setup

   !> .true. if r -> R r + t maps every atom onto an atom of the same
   !> species (modulo lattice vectors).
   logical function maps_atoms(s, r, t, ainv)
      type(qe_save), intent(in) :: s
      real(dp),      intent(in) :: r(3,3), t(3), ainv(3,3)
      real(dp) :: y(3), d(3)
      integer  :: a, b
      logical  :: found
      maps_atoms = .false.
      do a = 1, s%nat
         y = matmul(r, s%tau(:,a)) + t
         found = .false.
         do b = 1, s%nat
            if (s%atm(b) /= s%atm(a)) cycle
            d = matmul(ainv, y - s%tau(:,b))
            if (maxval(abs(d - nint(d))) < 1.0e-5_dp) then
               found = .true.; exit
            end if
         end do
         if (.not. found) return
      end do
      maps_atoms = .true.
   end function maps_atoms

   !> Source of every point of the full mesh (kmesh_crystal order). The
   !> identity is tried first, then the other operations, then the same
   !> with time reversal; the first match is kept. Stops if a mesh point
   !> is not reached or a star size disagrees with the QE weights.
   subroutine kmesh_map(s, ops, mesh, shift, map, nunf)
      type(qe_save),           intent(in)  :: s
      type(sym_op),            intent(in)  :: ops(:)
      integer,                 intent(in)  :: mesh(3), shift(3)
      type(kmap), allocatable, intent(out) :: map(:)
      integer,                 intent(out) :: nunf   !< points not identity
      real(dp), parameter :: tol = 1.0e-5_dp
      real(dp), allocatable :: kc(:,:), kr(:,:)
      integer,  allocatable :: star(:)
      real(dp) :: x(3), y(3), wsum
      integer  :: nfull, ik, isym, itr, n(3), im
      character(len=96) :: c1, c2

      nfull = product(mesh)
      write(c1,'(i0," x ",i0," x ",i0)') mesh
      allocate(map(nfull), kc(3,s%nks), kr(3,nfull), star(s%nks))
      do ik = 1, s%nks
         kc(:,ik) = k_cart_to_crystal(s, s%xk(:,ik))
         x = kc(:,ik)*mesh - 0.5_dp*shift
         if (maxval(abs(x - nint(x))) > tol) then
            write(c2,'(i0)') ik
            call bee_error('kmesh_map', 'k-point '//trim(c2)//' of the save'// &
               ' directory is not on the '//trim(c1)//' mesh (check k_mesh and'// &
               ' k_shift)')
         end if
      end do

      do itr = 0, 1
         do isym = 1, size(ops)
            do ik = 1, s%nks
               x = matmul(real(ops(isym)%mk, dp), kc(:,ik))
               if (itr == 1) x = -x
               y = x*mesh - 0.5_dp*shift
               n = nint(y)
               if (maxval(abs(y - n)) > tol) cycle    ! off a shifted mesh
               n = modulo(n, mesh)
               im = (n(1)*mesh(2) + n(2))*mesh(3) + n(3) + 1
               if (map(im)%ik /= 0) cycle
               map(im)%ik = ik
               map(im)%isym = isym
               map(im)%tr = itr == 1
               kr(:,im) = x
            end do
         end do
      end do
      if (any(map%ik == 0)) call bee_error('kmesh_map', 'some points of the '// &
         trim(c1)//' mesh are not reached from the k-points of the save'// &
         ' directory by its symmetry operations (was the QE run done on this'// &
         ' mesh? check k_mesh and k_shift)')

      ! star sizes against the QE weights
      star = 0
      do im = 1, nfull
         star(map(im)%ik) = star(map(im)%ik) + 1
      end do
      wsum = sum(s%wk)
      do ik = 1, s%nks
         if (abs(real(star(ik), dp)/nfull - s%wk(ik)/wsum) > 1.0e-6_dp) then
            write(c2,'(i0,a,i0,a,f10.6)') ik, ' reaches ', star(ik), &
               ' mesh points, its QE weight gives ', s%wk(ik)/wsum*nfull
            call bee_error('kmesh_map', 'k-point '//trim(c2)//'; the save'// &
               ' directory does not belong to the '//trim(c1)//' mesh with'// &
               ' these symmetries')
         end if
      end do

      ! k of each mesh point and the Miller shift g0 = k_mesh - R k
      nunf = 0
      do im = 1, nfull
         ik = map(im)%ik
         if (map(im)%isym == 1 .and. .not. map(im)%tr) then
            map(im)%xk = s%xk(:,ik)           ! saved point: kept as it is
            map(im)%g0 = 0
         else
            nunf = nunf + 1
            n = [(im-1)/(mesh(2)*mesh(3)), mod((im-1)/mesh(3), mesh(2)), &
                 mod(im-1, mesh(3))]
            x = (real(n, dp) + 0.5_dp*shift)/mesh
            x = x - nint(x)                   ! as QE folds its automatic grid
            map(im)%g0 = nint(x - kr(:,im))
            map(im)%xk = matmul(s%bvec, x)
         end if
      end do
   end subroutine kmesh_map

   !> Turn the state of saved k-point xk (Miller indices mill, coefficients
   !> c of all bands) into the state at the mesh point of map entry m.
   subroutine unfold_wfc(s, op, m, xk, mill, c)
      type(qe_save), intent(in)    :: s
      type(sym_op),  intent(in)    :: op
      type(kmap),    intent(in)    :: m
      real(dp),      intent(in)    :: xk(3)
      integer,       intent(inout) :: mill(:,:)
      complex(dp),   intent(inout) :: c(:,:)
      real(dp) :: kg(3)
      complex(dp) :: ph
      integer :: ig
      if (m%isym == 1 .and. .not. m%tr) return
      do ig = 1, size(mill, 2)
         kg = xk + matmul(s%bvec, real(mill(:,ig), dp))
         ph = exp(cmplx(0.0_dp, -dot_product(kg, op%rtt), dp))
         mill(:,ig) = matmul(op%mk, mill(:,ig))
         if (m%tr) then
            mill(:,ig) = -mill(:,ig)
            c(ig,:) = conjg(c(ig,:)*ph)
         else
            c(ig,:) = c(ig,:)*ph
         end if
         mill(:,ig) = mill(:,ig) - m%g0
      end do
   end subroutine unfold_wfc

   pure function ident() result(e)
      real(dp) :: e(3,3)
      e = 0.0_dp
      e(1,1) = 1.0_dp; e(2,2) = 1.0_dp; e(3,3) = 1.0_dp
   end function ident

   pure function inv3(a) result(b)
      real(dp), intent(in) :: a(3,3)
      real(dp) :: b(3,3), det
      b(1,1) = a(2,2)*a(3,3) - a(2,3)*a(3,2)
      b(1,2) = a(1,3)*a(3,2) - a(1,2)*a(3,3)
      b(1,3) = a(1,2)*a(2,3) - a(1,3)*a(2,2)
      b(2,1) = a(2,3)*a(3,1) - a(2,1)*a(3,3)
      b(2,2) = a(1,1)*a(3,3) - a(1,3)*a(3,1)
      b(2,3) = a(1,3)*a(2,1) - a(1,1)*a(2,3)
      b(3,1) = a(2,1)*a(3,2) - a(2,2)*a(3,1)
      b(3,2) = a(1,2)*a(3,1) - a(1,1)*a(3,2)
      b(3,3) = a(1,1)*a(2,2) - a(1,2)*a(2,1)
      det = a(1,1)*b(1,1) + a(1,2)*b(2,1) + a(1,3)*b(3,1)
      b = b/det
   end function inv3

end module bee_symmetry
