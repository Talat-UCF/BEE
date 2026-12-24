!> calculation = 'density'  (and density_source = 'psi' in 'kernel')
!>
!> Ground-state density and its derivatives on the real-space grid from
!> the occupied QE wavefunctions (replaces the separate density.f90):
!>   n(r)       = sum_k w(k) sum_{v<=n_occ} |psi_vk(r)|^2
!>   gamma(r,r')= sum_k w(k) sum_{v<=n_occ} psi_vk(r) psi*_vk(r')
!>   n_nl(r,r') = |gamma(r,r')|^2            (Slater/PGG kernel)
!> QE weights sum to 2 for a spin-unpolarised run, so n and gamma include
!> both spins. Derivatives use periodic central differences along the
!> grid directions and the exact metric of the (possibly non-orthogonal)
!> cell, with b_i the reciprocal vectors (a_i . b_j = delta_ij):
!>   grad n = sum_i b_i dn/du_i,  lap n = sum_ij (b_i . b_j) d2n/du_i du_j
module bee_density
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io, only: open_new
   use bee_qe
   use bee_pairs, only: psi_grid, read_psi_grid
   implicit none
   private
   public :: run_density, density_derivatives, &
             density_nonlocal

contains

   subroutine run_density()
      type(qe_grid)  :: g
      type(psi_grid) :: w
      real(dp),    allocatable :: wk(:), rho(:), grad(:), lap(:), rho_nl(:,:)
      complex(dp), allocatable :: psi(:,:,:)
      integer :: u, ir, jr, i, r0, r1, ik, iv, is

      call grid_setup(n1, n2, n3, a1, a2, a3, g)
      allocate(wk(nk), rho(g%nr), grad(g%nr), lap(g%nr))
      call read_weights(weight_file, nk, wk)
      ! each rank keeps the occupied bands on its own grid points only
      call read_psi_grid(psi_file, g, nk, nbnd_file, [(i, i = 1, n_occ)], w)
      if (ionode) write(stdout,'(a,f9.3,a)') ' density: wavefunctions, memory per MPI rank ', &
         16.0e-9_dp*size(w%psi, kind=i8), ' GB'
      rho = 0.0_dp
      do ik = 1, nk
         do iv = 1, n_occ
            do is = 1, w%npol
               rho(w%r0:w%r1) = rho(w%r0:w%r1) + wk(ik)*(real(w%psi(:,is,iv,ik))**2 &
                                                       + aimag(w%psi(:,is,iv,ik))**2)
            end do
         end do
      end do
      call para_sum(rho)
      deallocate(w%psi)
      call density_derivatives(g, rho, grad, lap)

      if (ionode) then
         write(stdout,'(a,f14.6)') ' sum of k-point weights   =', sum(wk)
         write(stdout,'(a,f14.6)') ' electrons in the cell    =', g%dv*sum(rho)
         u = open_new(density_file)
         do ir = 1, g%nr
            write(u,'(3es24.15e3)') rho(ir), grad(ir), lap(ir)
         end do
         close(u)
         write(stdout,'(a)') ' written '//trim(density_file)// &
                             '  (columns: n, |grad n|, lap n)'
      end if

      if (write_nonloc) then
         allocate(psi(g%nr, n_occ, nk), rho_nl(g%nr, g%nr))
         call read_psi_bands(psi_file, g, nk, nbnd_file, [(i, i = 1, n_occ)], psi)
         rho_nl = 0.0_dp
         call para_range(1, g%nr, r0, r1)
         call density_nonlocal(g, n_occ, nk, psi, wk, r0, r1, rho_nl(:, r0:r1))
         call para_sum(rho_nl)
         if (ionode) then
            u = open_new(density_nonloc_file)
            do ir = 1, g%nr
               do jr = 1, g%nr
                  write(u,'(es24.15e3)') rho_nl(jr, ir)
               end do
            end do
            close(u)
            write(stdout,'(a)') ' written '//trim(density_nonloc_file)
         end if
      end if
   end subroutine run_density

   !> |grad n| and lap n by periodic central differences.
   subroutine density_derivatives(g, rho, grad, lap)
      type(qe_grid), intent(in)  :: g
      real(dp),      intent(in)  :: rho(g%nr)
      real(dp),      intent(out) :: grad(g%nr), lap(g%nr)
      real(dp) :: b(3,3), m(3,3), d1(3), d2(3,3), h(3), gv(3)
      integer  :: i1, i2, i3, i, j, ir, nn(3), c(3)
      b  = reciprocal_vectors(g)
      m  = matmul(transpose(b), b)                ! m(i,j) = b_i . b_j
      nn = [g%n1, g%n2, g%n3]
      h  = 1.0_dp/real(nn, dp)                    ! fractional step
      do i1 = 1, g%n1
         do i2 = 1, g%n2
            do i3 = 1, g%n3
               c  = [i1, i2, i3]
               ir = grid_index(g, i1, i2, i3)
               do i = 1, 3
                  d1(i) = (at(1, i, 0, i) - at(-1, i, 0, i))/(2.0_dp*h(i))
                  d2(i,i) = (at(1, i, 0, i) - 2.0_dp*rho(ir) + at(-1, i, 0, i))/h(i)**2
                  do j = i + 1, 3
                     d2(i,j) = (at(1, i, 1, j) - at(1, i, -1, j) &
                              - at(-1, i, 1, j) + at(-1, i, -1, j)) &
                              /(4.0_dp*h(i)*h(j))
                     d2(j,i) = d2(i,j)
                  end do
               end do
               gv = matmul(b, d1)
               grad(ir) = sqrt(gv(1)**2 + gv(2)**2 + gv(3)**2)
               lap(ir)  = sum(m*d2)
            end do
         end do
      end do
   contains
      !> density at grid point c + si e_i + sj e_j (unit steps along the
      !> grid directions i and j, periodic wrap-around). Scalar arguments,
      !> so no array temporary is made for each call.
      real(dp) function at(si, i, sj, j)
         integer, intent(in) :: si, i, sj, j
         integer :: w(3)
         w = c
         w(i) = w(i) + si
         w(j) = w(j) + sj
         w = modulo(w - 1, nn) + 1
         at = rho(grid_index(g, w(1), w(2), w(3)))
      end function at
   end subroutine density_derivatives

   !> Columns c0..c1 of n_nl(r',r) = |gamma(r,r')|^2 (r = c0..c1, all r'),
   !> gamma(r',r) = sum_k w(k) sum_v psi(r',v,k) psi*(r,v,k), one ZGEMM per
   !> k-point. Each rank asks for its own columns (para_range), so the full
   !> nr x nr matrix is never stored and no copy of psi is made.
   subroutine density_nonlocal(g, nb, nkp, psi, wk, c0, c1, rho_nl)
      type(qe_grid), intent(in)  :: g
      integer,       intent(in)  :: nb, nkp, c0, c1
      complex(dp),   intent(in)  :: psi(g%nr, nb, nkp)
      real(dp),      intent(in)  :: wk(nkp)
      real(dp),      intent(out) :: rho_nl(g%nr, c0:c1)
      complex(dp), allocatable :: gam(:,:)
      integer :: ik
      interface
         subroutine zgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: ta, tb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            complex(dp), intent(in) :: alpha, beta, a(lda,*), b(ldb,*)
            complex(dp), intent(inout) :: c(ldc,*)
         end subroutine zgemm
      end interface
      if (c1 < c0) return
      allocate(gam(g%nr, c0:c1))
      gam = (0.0_dp, 0.0_dp)
      do ik = 1, nkp
         call zgemm('N', 'C', g%nr, c1-c0+1, nb, cmplx(wk(ik), 0.0_dp, dp), &
                    psi(1,1,ik), g%nr, psi(c0,1,ik), g%nr, &
                    (1.0_dp, 0.0_dp), gam, g%nr)
      end do
      rho_nl = real(gam)**2 + aimag(gam)**2
   end subroutine density_nonlocal

end module bee_density
