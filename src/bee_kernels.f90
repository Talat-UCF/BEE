!> calculation = 'kernel'
!> Builds the k-space kernel matrices used by the Casida solver (and the
!> interaction tensor G used by TDDFT) from the QE wavefunctions on a
!> real-space grid:
!>
!>  local kernels (f(r) delta(r-r')):  local, LDA, GEA, PW91, PBE, corr
!>     F(k,q) = dV sum_r B*(r,k) f(r) B(r,q)
!>  non-local kernels g(r,r')/|r-r'|:  LR, Slater
!>     F(k,q) = dV^2 sum_{r/=r'} B*(r,k) g(r,r')/|r-r'| B(r',q)
!>              + c_self g(r,r) sum_r B*(r,k) B(r,q)
!>       LR    : g = -alpha_lr/(4 pi)            (f(q) = -alpha_lr/q^2)
!>       Slater: g = -n_nl(r,r')/(2 n(r) n(r'))  (PGG, xc_form='standard')
!>               g = -2 n_nl(r,r')/(n(r) n(r'))  (xc_form = 'legacy')
!>  electron-electron (trion) term:    W
!>     W(k,q) = dV sum_r psi_c*(r,k) V_ref(r) psi_c(r,q)
!>  TDDFT interaction tensor:          G
!>     G(l,m,a,b,k,p) = dV sum_r psi*_lk(r) psi_mk(r) psi_ap(r) psi*_bp(r)
!>  plane-wave kernels (exciton pairs, q -> 0; fxcg_file):  fxcG, vbar
!>     F(p,q) = (1/V) sum_GG' rho_p(G) f*(G,G') rho*_q(G')  (the kernel in
!>     BEE's pair basis conj(psi_v) psi_c, whose densities are rho*_p)
!>     rho_p(G) = <c k|exp(iG.r)|v k>  (G = 0: i q0 . <c k|r|v k>, dipole_file)
!>       fxcG: f = f_xc(G,G') of a Yambo run (e.g. the static kernel whose
!>             Casida matrix is the W part of the BSE)
!>       vbar: f = 4 pi/|q+G|^2 delta_GG', G /= 0 (exchange; |q+G| from
!>             the same file, so a Coulomb cutoff of that run is kept)
!>  pole couplings of a frequency-dependent f_xc (fxcg_file written by
!>  tools/poles_to_bee.py: f = f_bg + sum_n w_n w_n^H/(omega - wbar_n)):  poles
!>     g(p,n) = V^(-1/2) sum_G rho_p(G) conj(w_n(G)), so that the kernel is
!>     F_fxcG + sum_n g_n g_n^H/(omega - wbar_n)  (file <prefix>poles.dat,
!>     read by the exciton run through pole_file)
!>
!> Pair amplitude B(r,p) = psi_{c,k}(r) psi*_{v,k_ref}(r) for
!> pair_type = 'trion' (hole fixed at k_ref) and psi_{c,k} psi*_{v,k}
!> for pair_type = 'exciton' (vertical pairs). The pairs p = (k, v, c)
!> run over the valence bands v = iv-n_val+1..iv and the conduction bands
!> c = ic..ic+n_cond-1 (n_val = n_cond = 1: one pair per k-point, p = k), in the
!> order of pair_index; they are listed in pair_file. c_self =
!> 2 pi (3/4pi)^(2/3) dV^(5/3) is the integral of 1/r over a sphere of
!> volume dV. The products over the grid use BLAS (ZGEMM, DGEMM).
module bee_kernels
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io, only: to_lower, open_new, open_old
   use bee_qe
   use bee_xc, only: xc_kernel
   use bee_density, only: density_derivatives, density_nonlocal
   use bee_pairs
   use bee_matrix,  only: write_matrix, write_factors, factors_to_matrix
   implicit none
   private
   public :: run_kernels

   integer, parameter :: nknown = 13
   character(len=*), parameter :: known(nknown) = [character(len=8) :: &
        'local', 'lda', 'gea', 'pw91', 'pbe', 'corr', 'lr', 'slater', 'w', 'g', &
        'fxcg', 'vbar', 'poles']
   character(len=*), parameter :: suffix(8) = [character(len=8) :: &
        'localx', 'LDAx', 'GEAx', 'PW91x', 'PBEx', 'corr', 'LR', 'Slater']
   integer, parameter :: nblk = 256  !< pairs handled at a time (bee_pairs)

   interface
      subroutine zgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
         import :: dp
         character, intent(in) :: ta, tb
         integer, intent(in) :: m, n, k, lda, ldb, ldc
         complex(dp), intent(in) :: alpha, beta, a(lda,*), b(ldb,*)
         complex(dp), intent(inout) :: c(ldc,*)
      end subroutine zgemm
   end interface

contains

   subroutine run_kernels()
      type(qe_grid)     :: g
      type(psi_grid)    :: w, wocc
      type(coulomb_fft) :: coul
      logical :: want(nknown)
      complex(dp), allocatable :: psi_occ(:,:,:), f(:,:)
      real(dp),    allocatable :: rho(:), grad(:), lap(:), rho_nl(:,:), wk(:)
      real(dp),    allocatable :: nl_all(:,:), v(:), fr(:)
      integer,     allocatable :: shifts(:,:), home(:,:)
      real(dp) :: c_self, g_onsite, csl, x
      integer  :: k, i, r0, r1, np, c0, c1, is, ir, jr
      logical  :: need_pairs

      call parse_kernel_list(kernels, want)
      need_pairs = any(want(1:9)) .or. any(want(11:13))
      if (need_pairs) call require_bands(want(9))
      if (any(want(11:13)) .and. pair_type /= 'exciton') call bee_error( &
         'run_kernels', 'kernels fxcG, vbar and poles need pair_type = ''exciton''')

      call grid_setup(n1, n2, n3, a1, a2, a3, g)
      if (ionode) then
         write(stdout,'(a,f14.6,a,i10,a,es12.4)') &
            ' cell volume (bohr^3) =', g%volume, '   grid points =', g%nr, &
            '   dV =', g%dv
         write(stdout,'(a)') ' pair type: '//trim(pair_type)// &
            '   xc_form: '//trim(xc_form)
      end if
      c_self = 2.0_dp*pi*(3.0_dp/(4.0_dp*pi))**(2.0_dp/3.0_dp) &
               * g%dv**(5.0_dp/3.0_dp)

      np = nk*n_val*n_cond
      call block_range(np, rank, c0, c1)
      if (need_pairs) then
         ! bands of the pair basis: iv-n_val+1..iv, then ic..ic+n_cond-1; each
         ! rank keeps its own grid points only
         w%nv = n_val; w%nc = n_cond
         if (pair_type == 'trion') w%k_hole = ik_ref
         call read_psi_grid(psi_file, g, nk, nbnd_file, &
                            [(iv-n_val+i, i = 1, n_val), (ic+i-1, i = 1, n_cond)], w)
         call write_pairs(g)
         if (ionode) write(stdout,'(a,i0,a,i0,a,i0,a,i0,a)') ' pairs: ', np, &
            ' (', nk, ' k-points x ', n_val, ' valence x ', n_cond, &
            ' conduction bands), listed in '//trim(pair_file)
         if (ionode .and. w%npol == 2) write(stdout,'(a)') ' spinor wavefunctions:'// &
            ' pair densities summed over spin'
         if (ionode) write(stdout,'(a,f9.3,a,f9.3,a)') ' memory per MPI rank: ', &
            16.0e-9_dp*size(w%psi, kind=i8), ' GB wavefunctions, ', &
            16.0e-9_dp*np*(c1 - c0 + 1), ' GB per full kernel matrix'
         call lap_time('wavefunctions read')
      end if

      ! ------------------------------------------------ density (if needed)
      if (any(want(2:6)) .or. want(8)) then
         allocate(rho(g%nr), grad(g%nr), lap(g%nr))
         if (density_source == 'psi') then
            allocate(wk(nk))
            call read_weights(weight_file, nk, wk)
            call read_psi_grid(psi_file, g, nk, nbnd_file, [(i, i = 1, n_occ)], wocc)
            rho = 0.0_dp
            do k = 1, nk
               do i = 1, n_occ
                  do is = 1, wocc%npol
                     rho(wocc%r0:wocc%r1) = rho(wocc%r0:wocc%r1) &
                        + wk(k)*(real(wocc%psi(:,is,i,k))**2 + aimag(wocc%psi(:,is,i,k))**2)
                  end do
               end do
            end do
            call para_sum(rho)
            deallocate(wocc%psi)
            call density_derivatives(g, rho, grad, lap)
            if (ionode) write(stdout,'(a,f12.6)') &
               ' density from psi_file, electrons in cell =', g%dv*sum(rho)
         else
            call read_density(density_file, g, rho, grad, lap)
         end if
      end if
      ! Slater: each rank keeps only the columns r of n_nl(r',r) of its own
      ! grid points, and turns them into the kernel K(r',r)
      if (want(8)) then
         call para_range(1, g%nr, r0, r1)
         allocate(rho_nl(g%nr, r0:r1))
         if (density_source == 'psi') then
            allocate(psi_occ(g%nr, n_occ, nk))
            call read_psi_bands(psi_file, g, nk, nbnd_file, [(i, i = 1, n_occ)], psi_occ)
            call density_nonlocal(g, n_occ, nk, psi_occ, wk, r0, r1, rho_nl)
            deallocate(psi_occ)
         else
            allocate(nl_all(g%nr, g%nr))
            call read_density_nonloc(density_nonloc_file, g, nl_all)
            rho_nl = nl_all(:, r0:r1)
            deallocate(nl_all)
         end if
      end if

      allocate(fr(g%nr), f(np, merge(c1 - c0 + 1, 0, need_pairs)))
      ! ---------------------------------------------------- local kernels
      do k = 1, 6
         if (.not. want(k)) cycle
         if (k == 1) then
            fr = xc_kernel('local', xc_form, 1.0_dp, 0.0_dp, 0.0_dp, n_min)
         else
            fr = xc_kernel(trim(known(k)), xc_form, rho, grad, lap, n_min)
         end if
         fr = g%dv*fr
         call assemble_kernel(g, w, .false., np, k_local, fr, 0.0_dp, nblk, f)
         call write_kernel(suffix(k), np, f)
      end do

      ! ------------------------------------------------ non-local kernels
      !   K(r,r') = sum_R g(r,r')/|r - r' - R|  (R = 0 excluded at r = r')
      !   + c_self g(r,r) delta(r,r')
      call image_list(shifts)
      if (want(7)) then
         call coulomb_setup(g, shifts, minimum_image, coul)
         fr = -(alpha_lr/(4.0_dp*pi))*c_self
         call assemble_kernel(g, w, .false., np, k_coulomb, fr, &
                              -(alpha_lr/(4.0_dp*pi))*g%dv**2, nblk, f, coul=coul)
         call write_kernel(suffix(7), np, f)
      end if
      if (want(8)) then
         if (ionode .and. size(shifts,2) > 1) write(stdout,'(a)') &
            ' note: the Slater kernel uses the home cell only (n(r,r'') is'// &
            ' known there)'
         csl = -0.5_dp
         if (xc_form == 'legacy') csl = -2.0_dp
         do ir = r0, r1
            do jr = 1, g%nr
               x = 0.0_dp
               if (jr /= ir .and. rho(ir) > n_min .and. rho(jr) > n_min) &
                  x = csl*rho_nl(jr,ir)/(rho(ir)*rho(jr)) &
                      /grid_distance(g, ir, jr, minimum_image)
               rho_nl(jr,ir) = x
            end do
         end do
         g_onsite = csl
         fr = g_onsite*c_self
         call assemble_kernel(g, w, .false., np, k_matrix, fr, g%dv**2, nblk, f, kmat=rho_nl)
         deallocate(rho_nl)
         call write_kernel(suffix(8), np, f)
      end if

      ! --------------------------------------------- electron-electron W
      !   V(r) = dV sum_{r'/=r} n_ref(r')/|r-r'| + (c_self/dV) n_ref(r), n_ref the
      !   density of the second electron (ic, k_ref); W(p,q) = dV sum_r psi_p* V psi_q
      !   for the electron states psi_p = (c, k). Home cell only (the potential of a
      !   periodic extra charge is not defined).
      if (want(9)) then
         allocate(home(3,1), v(g%nr))
         home = 0
         call coulomb_setup(g, home, .false., coul)
         fr = 0.0_dp
         do is = 1, w%npol
            fr(w%r0:w%r1) = fr(w%r0:w%r1) + real(w%psi(:,is,n_val+1,ik_ref))**2 &
                                          + aimag(w%psi(:,is,n_val+1,ik_ref))**2
         end do
         call para_sum(fr)
         call coulomb_potential(g, coul, fr, v)
         fr = g%dv*(g%dv*v + (c_self/g%dv)*fr)
         call assemble_kernel(g, w, .true., np, k_local, fr, 0.0_dp, nblk, f)
         call write_matrix(w_output_file, np, f, text_format(np))
         call lap_time('written '//trim(w_output_file))
      end if

      ! ------------------------------------- plane-wave kernels (q -> 0)
      if (any(want(11:13))) call gspace_kernels(g, w, np, want(11), want(12), want(13), f)

      ! ------------------------------------------ TDDFT interaction G
      if (want(10)) call g_tensor(g)
   end subroutine run_kernels

   !> Kernel matrices as text files ('auto': up to 3000 pairs) or binary.
   logical function text_format(np)
      integer, intent(in) :: np
      text_format = kernel_format == 'text' .or. (kernel_format /= 'binary' .and. np <= 3000)
   end function text_format

   !> Print a message with the wall time since the previous call.
   subroutine lap_time(msg)
      character(len=*), intent(in) :: msg
      integer(i8), save :: last = -1
      integer(i8) :: now, rate
      call system_clock(now, rate)
      if (last < 0) last = now
      if (ionode) then
         write(stdout,'(a,f10.1,a)') ' '//msg//'  (', real(now - last, dp)/real(rate, dp), ' s)'
         flush(stdout)
      end if
      last = now
   end subroutine lap_time

   subroutine require_bands(with_w)
      logical, intent(in) :: with_w
      if (iv <= 0 .or. ic <= 0) call bee_error('run_kernels', &
         '&kernel iv and ic must be > 0 for the pair kernels and W')
      if (n_val < 1 .or. n_cond < 1) call bee_error('run_kernels', &
         '&kernel n_val and n_cond must be >= 1')
      if (iv - n_val + 1 < 1) call bee_error('run_kernels', 'iv - n_val + 1 < 1')
      if (nbnd_file < max(iv, ic + n_cond - 1)) call bee_error('run_kernels', &
         'nbnd_file < max(iv, ic + n_cond - 1)')
      if (pair_type == 'trion' .and. n_val /= 1) call bee_error('run_kernels', &
         'trion pairs have one hole state (iv, k_ref): use n_val = 1')
      if (with_w .and. n_val /= 1) call bee_error('run_kernels', &
         'kernel W needs n_val = 1')
   end subroutine require_bands

   !> Pair p = (k, jv, jc): valence band iv-n_val+jv, conduction band ic+jc-1
   !> at k-point k (trions: hole (iv, k_ref)). n_val = n_cond = 1 gives p = k.
   pure integer function pair_index(k, jv, jc)
      integer, intent(in) :: k, jv, jc
      pair_index = ((k - 1)*n_val + jv - 1)*n_cond + jc
   end function pair_index

   !> pair_file: a comment, the line "np nk n_val n_cond iv ic nbnd_file volume
   !> pair_type" (volume in bohr^3), then one line "p k v c" per pair
   !> (band numbers as in psi_file). Read by the exciton/trion step.
   subroutine write_pairs(g)
      type(qe_grid), intent(in) :: g
      integer :: u, k, jv, jc
      if (.not. ionode) return
      u = open_new(pair_file)
      write(u,'(a)') '# BEE pairs: np nk n_val n_cond iv ic nbnd_file volume(bohr^3)'// &
                     ' pair_type, then lines "p k v c"'
      write(u,'(7i8,es24.15e3,1x,a)') nk*n_val*n_cond, nk, n_val, n_cond, iv, ic, nbnd_file, &
                                      g%volume, trim(pair_type)
      do k = 1, nk
         do jv = 1, n_val
            do jc = 1, n_cond
               write(u,'(4i8)') pair_index(k, jv, jc), k, iv - n_val + jv, ic + jc - 1
            end do
         end do
      end do
      close(u)
   end subroutine write_pairs

   subroutine write_kernel(suf, np, f)
      character(len=*), intent(in) :: suf
      integer,          intent(in) :: np
      complex(dp),      intent(in) :: f(:,:)      !< columns of this rank
      call write_matrix(trim(kernel_prefix)//trim(suf)//'.dat', np, f, text_format(np))
      call lap_time('written '//trim(kernel_prefix)//trim(suf)//'.dat')
   end subroutine write_kernel

   !> Lattice shifts R (units of a1, a2, a3) summed in the non-local
   !> kernels: only R = 0 unless image_shells is set.
   subroutine image_list(shifts)
      integer, allocatable, intent(out) :: shifts(:,:)
      integer :: i, j, k, n
      n = product(2*image_shells + 1)
      allocate(shifts(3, n))
      n = 0
      do i = -image_shells(1), image_shells(1)
         do j = -image_shells(2), image_shells(2)
            do k = -image_shells(3), image_shells(3)
               n = n + 1
               shifts(:,n) = [i, j, k]
            end do
         end do
      end do
   end subroutine image_list

   !> Turn the user list (e.g. 'LR Slater W') into flags.
   subroutine parse_kernel_list(list, want)
      character(len=*), intent(in)  :: list
      logical,          intent(out) :: want(nknown)
      character(len=len(list)) :: s
      integer :: i0, i1, k
      logical :: found
      want = .false.
      s = to_lower(list)
      do k = 1, len(s)
         if (s(k:k) == ',') s(k:k) = ' '
      end do
      i0 = 1
      do
         do while (i0 <= len(s))
            if (s(i0:i0) /= ' ') exit
            i0 = i0 + 1
         end do
         if (i0 > len(s)) exit
         i1 = index(s(i0:), ' ') + i0 - 2
         if (i1 < i0) i1 = len(s)
         found = .false.
         do k = 1, nknown
            if (s(i0:i1) == trim(known(k))) then
               want(k) = .true.; found = .true.
            end if
         end do
         if (.not. found) call bee_error('parse_kernel_list', &
            'unknown kernel "'//s(i0:i1)//'"; use local LDA GEA PW91 PBE '// &
            'corr LR Slater W G fxcG vbar poles')
         i0 = i1 + 1
      end do
      if (.not. any(want)) call bee_error('parse_kernel_list', &
                                          '&kernel kernels is empty')
      if (want(10) .and. (g_bands(1) < 1 .or. g_bands(2) < g_bands(1))) &
         call bee_error('parse_kernel_list', 'kernel G needs g_bands = lo, hi')
   end subroutine parse_kernel_list

   !> G(l,m,a,b,k,p) = dV sum_r psi*_lk psi_mk psi_ap psi*_bp, bands of
   !> g_bands, written as lines "k p l m a b (re,im)" (band numbers as in
   !> psi_file). Used by calculation = 'tddft' (g_file).
   subroutine g_tensor(g)
      type(qe_grid), intent(in) :: g
      complex(dp), allocatable :: psi(:,:,:), x(:,:), y(:,:), gm(:,:)
      integer :: nb, l, m, k, p, a, bb, i, j, r0, r1, u
      nb = g_bands(2) - g_bands(1) + 1
      if (nbnd_file < g_bands(2)) call bee_error('g_tensor', 'nbnd_file < g_bands(2)')
      allocate(psi(g%nr, nb, nk))
      call read_psi_bands(psi_file, g, nk, nbnd_file, &
                          [(i, i = g_bands(1), g_bands(2))], psi)
      call para_range(1, g%nr, r0, r1)
      allocate(x(r0:r1, nb*nb*nk), y(r0:r1, nb*nb*nk))
      do k = 1, nk
         do m = 1, nb
            do l = 1, nb
               i = l + nb*(m - 1) + nb*nb*(k - 1)
               x(:,i) = conjg(psi(r0:r1,l,k))*psi(r0:r1,m,k)
               y(:,i) = psi(r0:r1,l,k)*conjg(psi(r0:r1,m,k))
            end do
         end do
      end do
      gm = g%dv*matmul(transpose(x), y)
      call para_sum(gm)
      if (.not. ionode) return
      u = open_new(g_output_file)
      do k = 1, nk
         do p = 1, nk
            do m = 1, nb
               do l = 1, nb
                  do bb = 1, nb
                     do a = 1, nb
                        i = l + nb*(m - 1) + nb*nb*(k - 1)
                        j = a + nb*(bb - 1) + nb*nb*(p - 1)
                        write(u,'(6i6,1x,"(",es24.15e3,",",es24.15e3,")")') &
                           k, p, l + g_bands(1) - 1, m + g_bands(1) - 1, &
                           a + g_bands(1) - 1, bb + g_bands(1) - 1, &
                           real(gm(i,j)), aimag(gm(i,j))
                     end do
                  end do
               end do
            end do
         end do
      end do
      close(u)
      write(stdout,'(a)') ' written '//trim(g_output_file)
   end subroutine g_tensor

   !> Plane-wave kernels at q -> 0 for exciton pairs (top of the module):
   !> fxcG and vbar from fxcg_file (tools/fxc_to_bee.py). rho_p(G) =
   !> dV sum_r conj(B(r,p)) exp(iG.r) on the grid (r split over ranks), and
   !> rho_p(0) = i q0 . <c|r|v> from dipole_file (<v|r|c>, bohr, as written by
   !> 'import'), q0 the optical q of the Yambo run. The columns of F are split
   !> over ranks. Printed: sum_GG' |rho_p(G)| |f(G,G')| |rho_p(G')| over
   !> |F(p,p)|, i.e. how much the terms of F(p,p) cancel (1 = not at all);
   !> a large value makes F sensitive to small differences between these pair
   !> densities and those of the run that produced f.
   !> poles: the section 'POLES001' after the (single, q -> 0) f block of
   !> fxcg_file: npole, wbar(npole) (Hartree), w(ng,npole).
   subroutine gspace_kernels(g, w, n, do_fxc, do_vbar, do_poles, f)
      use iso_fortran_env, only: int32
      type(qe_grid),  intent(in)  :: g
      type(psi_grid), intent(in)  :: w
      integer,        intent(in)  :: n
      logical,        intent(in)  :: do_fxc, do_vbar, do_poles
      complex(dp),    intent(out) :: f(:,:)    !< work: columns of the kernel matrix
      character(len=8) :: tag
      character(len=16) :: cm
      integer(int32) :: ng4, nq4, npole4
      integer(int32), allocatable :: iq4(:), mill(:,:)
      real(dp),    allocatable :: qcrys(:,:), qpg(:,:), wbar(:)
      complex(dp), allocatable :: fm(:,:), y(:,:), d(:,:), wv(:,:)
      real(dp) :: q0(3)
      integer  :: u, ios, ng, ig, c0, c1, p, mmax(3)

      open(newunit=u, file=fxcg_file, access='stream', form='unformatted', &
           status='old', action='read', iostat=ios)
      if (ios /= 0) call bee_error('gspace_kernels', 'cannot open fxcg_file '// &
                                   trim(fxcg_file))
      read(u, iostat=ios) tag
      if (ios /= 0 .or. tag /= 'BEEFXC01') call bee_error('gspace_kernels', &
         trim(fxcg_file)//' was not written by tools/fxc_to_bee.py')
      read(u) ng4, nq4
      ng = ng4
      allocate(iq4(nq4), mill(3, ng), qcrys(3, nq4), qpg(ng, nq4))
      read(u) iq4
      read(u) mill
      read(u) q0
      read(u) qcrys
      read(u) qpg
      if (iq4(1) /= 1) call bee_error('gspace_kernels', 'the first q of '// &
         trim(fxcg_file)//' must be iq = 1 (q -> 0): convert with --iq 1')
      allocate(fm(ng, ng))
      if (do_fxc .or. do_poles) then
         read(u, iostat=ios) fm
         if (ios /= 0) call bee_error('gspace_kernels', trim(fxcg_file)// &
                                      ' is shorter than its header says')
      end if
      if (do_poles) then
         if (nq4 /= 1) call bee_error('gspace_kernels', 'kernel poles: '// &
            trim(fxcg_file)//' must hold one q (q -> 0)')
         read(u, iostat=ios) tag
         if (ios /= 0 .or. tag /= 'POLES001') call bee_error('gspace_kernels', &
            'kernel poles: '//trim(fxcg_file)//' has no pole section'// &
            ' (write it with tools/poles_to_bee.py)')
         read(u) npole4
         if (npole4 < 1) call bee_error('gspace_kernels', 'kernel poles: no poles in '// &
                                        trim(fxcg_file))
         allocate(wbar(npole4), wv(ng, npole4))
         read(u, iostat=ios) wbar
         read(u, iostat=ios) wv
         if (ios /= 0) call bee_error('gspace_kernels', trim(fxcg_file)// &
                                      ': the pole section is incomplete')
      end if
      close(u)
      if (any(mill(:,1) /= 0)) call bee_error('gspace_kernels', &
         'the first G of '//trim(fxcg_file)//' is not G = 0')
      if (sum(q0**2) <= 0.0_dp) call bee_error('gspace_kernels', &
         trim(fxcg_file)//' holds no optical q0')
      mmax = maxval(abs(mill), dim=2)
      if (any(2*mmax >= [g%n1, g%n2, g%n3])) then
         write(cm,'(3i5)') 2*mmax + 1
         call bee_error('gspace_kernels', 'the grid n1 n2 n3 is too coarse for'// &
            ' the G vectors of '//trim(fxcg_file)//': use n_i >='//trim(cm))
      end if
      if (ionode) write(stdout,'(a,i0,a,3i4,a,3es12.4,a)') ' plane-wave kernels: ', &
         ng, ' G vectors (max |m| =', mmax, '), q0 =', q0, ' bohr^-1'

      ! ---- y(G,p) = conj(rho_p(G)), the density of B = conj(psi_v) psi_c, for the
      ! pairs of this rank
      call block_range(n, rank, c0, c1)
      allocate(y(ng, c0:max(c0, c1)))
      call pair_densities(g, w, n, int(mill), nblk, y)
      ! ---- G = 0: conj(i q0 . <c|r|v>)
      allocate(d(3, n))
      if (ionode) call pair_dipoles(d)
      call para_bcast(d)
      do p = c0, c1
         y(1, p) = -zi*sum(q0*d(:,p))
      end do
      call lap_time('pair densities on the G vectors')

      if (do_fxc) call contract('fxcG')
      if (do_poles) call pole_couplings()
      if (do_vbar) then
         fm = zero
         do ig = 2, ng
            fm(ig, ig) = 4.0_dp*pi/qpg(ig, 1)**2
         end do
         call contract('vbar')
      end if

   contains

      !> F = (1/V) y^H conj(fm) y  (= conj(rho^H fm rho)/V), written as a
      !> matrix or, with kernel_format = 'factored', as the two factors
      !> conj(fm)/V and y
      subroutine contract(name)
         character(len=*), intent(in) :: name
         complex(dp), allocatable :: t(:,:), m(:,:)
         real(dp),    allocatable :: at(:,:)
         integer  :: nc, q, a
         real(dp) :: s(4), fd, fa
         real(dp), allocatable :: rat(:)
         character(len=len_path) :: fname
         nc = c1 - c0 + 1
         m = conjg(fm)/g%volume
         allocate(rat(n))
         rat = 0.0_dp; s = 0.0_dp
         if (nc > 0) then
            allocate(t(ng, nc), at(ng, nc))
            call zgemm('N', 'N', ng, nc, ng, (1.0_dp, 0.0_dp), m, ng, y, ng, zero, t, ng)
            at = matmul(abs(m), abs(y(:, c0:c1)))
            do q = c0, c1
               a  = q - c0 + 1
               fd = abs(sum(conjg(y(:,q))*t(:,a)))
               fa = sum(abs(y(:,q))*at(:,a))
               s(1) = s(1) + fa; s(2) = s(2) + fd
               if (fd > 0.0_dp) rat(q) = fa/fd
            end do
            deallocate(t, at)
         end if
         call para_sum(s); call para_sum(rat)
         if (ionode) write(stdout,'(a,es10.3,a,es10.3,a,es10.3)') ' '//name// &
            ': mean |F(p,p)| =', s(2)/n, ' Ha, cancellation sum|terms|/|F(p,p)|:'// &
            ' all pairs', s(1)/max(s(2), tiny(1.0_dp)), ', largest', maxval(rat)
         if (kernel_format == 'factored') then
            fname = trim(kernel_prefix)//name//'.dat'
            call write_factors(fname, n, m, y)
            call lap_time('written '//trim(fname)//' (factored)')
         else
            f = zero
            call factors_to_matrix(n, n, m, y, f)
            call write_kernel(name, n, f)
         end if
      end subroutine contract

      !> g(p,n) = V^(-1/2) sum_G rho_p(G) conj(w_n(G)), written as
      !> <prefix>poles.dat: a comment, "npole np", npole lines "n wbar_n"
      !> (Hartree), then np x npole lines "p n (re,im)" = g(p,n)
      subroutine pole_couplings()
         complex(dp), allocatable :: gc(:,:)
         integer :: uo, jn, q
         character(len=len_path) :: fname
         allocate(gc(n, size(wbar)))
         gc = zero
         do jn = 1, size(wbar)
            do q = c0, c1
               gc(q, jn) = sum(conjg(y(:,q))*conjg(wv(:,jn)))/sqrt(g%volume)
            end do
         end do
         call para_sum(gc)
         if (.not. ionode) return
         fname = trim(kernel_prefix)//'poles.dat'
         uo = open_new(fname)
         write(uo,'(a)') '# pole couplings g(p,n) of a frequency-dependent f_xc'// &
                         ' (tools/poles_to_bee.py): npole np, wbar_n (Ha), g(p,n)'
         write(uo,'(2i10)') size(wbar), n
         do jn = 1, size(wbar)
            write(uo,'(i8,es26.16e3)') jn, wbar(jn)
         end do
         do p = 1, n
            do jn = 1, size(wbar)
               write(uo,'(2i8,1x,"(",es24.15e3,",",es24.15e3,")")') p, jn, &
                    real(gc(p,jn)), aimag(gc(p,jn))
            end do
         end do
         close(uo)
         write(stdout,'(a,i0,a,f10.4,a,f10.4,a,es10.3,a)') ' poles: ', size(wbar), &
            ' poles from', hartree_ev*minval(wbar), ' to', hartree_ev*maxval(wbar), &
            ' eV, max |g| =', maxval(abs(gc)), ' Ha^(1/2)'
         write(stdout,'(a)') ' written '//trim(fname)
      end subroutine pole_couplings

      !> d(:,p) = <v k|r|c k> (bohr) of pair p from dipole_file: for each k,
      !> n, m (nbnd_file bands) three lines "(re,im)" = <n|r|m>_x,y,z
      subroutine pair_dipoles(d)
         complex(dp), intent(out) :: d(:,:)
         complex(dp), allocatable :: dk(:,:,:)
         complex(dp) :: z
         integer :: ud, k, nb, mb, j, jv, jc
         allocate(dk(3, nbnd_file, nbnd_file))
         ud = open_old(dipole_file)
         do k = 1, nk
            do nb = 1, nbnd_file
               do mb = 1, nbnd_file
                  do j = 1, 3
                     read(ud, *, iostat=ios) z
                     if (ios /= 0) call bee_error('gspace_kernels', trim(dipole_file)// &
                        ' is shorter than nk x nbnd_file^2 x 3 lines')
                     dk(j, mb, nb) = z
                  end do
               end do
            end do
            do jv = 1, n_val
               do jc = 1, n_cond
                  d(:, pair_index(k, jv, jc)) = dk(:, ic+jc-1, iv-n_val+jv)
               end do
            end do
         end do
         close(ud)
      end subroutine pair_dipoles
   end subroutine gspace_kernels

end module bee_kernels
