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
!>               with coulomb_sum = 'home'; for exciton and window pairs the
!>               default is the Coulomb sum of the crystal ('periodic')
!>                 F(p,q) = -(alpha_lr/4 pi) (1/V) sum_{G/=0} v(G) y_p*(G) y_q(G)
!>                          -(alpha_lr/V) (e.d_p)* (e.d_q),
!>               y_p(G) = int B(r,p) exp(-iG.r), d_p = <v|r|c>, v = 4 pi/G^2, e =
!>               lr_direction (the G = 0 term for q -> 0 along e), or of a layer
!>               ('slab': v cut off along a3, no G = 0 term)
!>       LRC   : only the G = 0 term, f = -alpha_lr/q^2 for G = G' = 0
!>       Slater: g = -n_nl(r,r')/(2 n(r) n(r'))  (PGG, xc_form='standard')
!>               g = -2 n_nl(r,r')/(n(r) n(r'))  (xc_form = 'legacy')
!>  electron-electron (trion) term:    W
!>     W(k,q) = dV sum_r psi_c*(r,k) V_ref(r) psi_c(r,q)
!>  TDDFT interaction tensor:          G
!>     G(l,m,a,b,k,p) = dV sum_r psi*_lk(r) psi_mk(r) psi_ap(r) psi*_bp(r)
!>  contact interaction (for f_xc(t) of tddft):  contact
!>     F(p,q) = int B*(r,p) B(r,q) = (1/V) sum_G y_p*(G) y_q(G), i.e. G for the
!>     pairs of the basis, factored (|G|^2 < g_cutoff)
!>  overlaps between neighbouring k-points:  overlap  (see write_overlaps)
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
!> for pair_type = 'exciton' (vertical pairs). pair_type = 'window' takes all
!> bands iv-n_val+1..ic+n_cond-1 for v and for c. The pairs p = (k, v, c)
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
   use bee_intraband, only: smallest_overlap
   use bee_matrix,  only: write_matrix, write_factors, factors_to_matrix
   implicit none
   private
   public :: run_kernels, read_kpoints, lap_time

   integer, parameter :: nknown = 16
   character(len=*), parameter :: known(nknown) = [character(len=8) :: &
        'local', 'lda', 'gea', 'pw91', 'pbe', 'corr', 'lr', 'slater', 'w', 'g', &
        'fxcg', 'vbar', 'poles', 'lrc', 'contact', 'overlap']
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
      integer  :: k, i, r0, r1, np, c0, c1, is, ir, jr, ivb
      logical  :: need_pairs, finite_q, with_lr

      call parse_kernel_list(kernels, want)
      ivb = iv                                  ! last valence band
      need_pairs = any(want(1:9)) .or. any(want(11:15))
      if (need_pairs .or. want(16)) call require_bands(want(9))
      if ((any(want(11:15)) .and. pair_type == 'trion') .or. (want(13) .and. &
          pair_type /= 'exciton')) call bee_error('run_kernels', &
         'kernels fxcG, vbar, LRC and contact need pair_type = ''exciton'''// &
         ' or ''window'', poles needs ''exciton''')
      if (pair_type == 'window') then
         if (want(9)) call bee_error('run_kernels', 'kernel W is for trion pairs')
         i = ic + n_cond - 1                    ! all bands for v and for c
         ic = min(ic, iv - n_val + 1)
         iv = max(iv, i)
         n_cond = iv - ic + 1; n_val = n_cond
      end if

      finite_q = any(q_pair /= 0.0_dp)
      if (finite_q .and. (any(want(8:11)) .or. want(13) .or. want(14) .or. want(16))) &
         call bee_error('run_kernels', 'q_pair /= 0: only the kernels local, LDA, GEA,'// &
         ' PW91, PBE, corr, LR, vbar and contact')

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
         if (finite_q) call pair_momentum(g, w)
         call write_pairs(g, w)
         if (ionode) write(stdout,'(a,i0,a,i0,a,i0,a,i0,a)') ' pairs: ', np, &
            ' (', nk, ' k-points x ', n_val, ' valence x ', n_cond, &
            ' conduction bands), listed in '//trim(pair_file)
         if (ionode .and. w%npol == 2) write(stdout,'(a)') ' spinor wavefunctions:'// &
            ' pair densities summed over spin'
         if (ionode) write(stdout,'(a,f9.3,a,f9.3,a)') ' memory per MPI rank: ', &
            16.0e-9_dp*size(w%psi, kind=i8), ' GB wavefunctions, ', &
            16.0e-9_dp*np*real(c1 - c0 + 1, dp), ' GB per full kernel matrix'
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

      ! the matrix is not needed if all kernels are written as factors
      allocate(fr(g%nr), f(np, merge(c1 - c0 + 1, 0, any(want(1:6)) .or. any(want(8:9)) &
                                     .or. (any(want(11:12)) .or. any(want(14:15)) .or. &
                                           want(7)) .and. .not. use_factors(want(7)))))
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
      if (want(7) .and. ionode) write(stdout,'(a)') ' LR: Coulomb sum '''// &
         trim(coulomb_sum)//''''
      if (want(7) .and. .not. use_factors(.true.) .and. .not. finite_q) then
         if (coulomb_sum == 'home') then
            call coulomb_setup(g, shifts, minimum_image, coul)
            fr = -(alpha_lr/(4.0_dp*pi))*c_self
         else
            call coulomb_periodic(g, coulomb_sum == 'slab', coul)
            fr = 0.0_dp
         end if
         call assemble_kernel(g, w, .false., np, k_coulomb, fr, &
                              -(alpha_lr/(4.0_dp*pi))*g%dv**2, nblk, f, coul=coul)
         if (coulomb_sum == 'periodic' .and. any(lr_direction /= 0.0_dp)) &
            call add_head(g, np, f)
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
      if (any(want(11:13)) .and. .not. finite_q) &
         call gspace_kernels(g, w, np, want(11), want(12), want(13), f)
      with_lr = want(7) .and. (use_factors(.true.) .or. finite_q)
      if (want(14) .or. want(15) .or. with_lr .or. (want(12) .and. finite_q)) call &
         planewave_kernels(g, w, np, with_lr, want(14), want(15), &
                           want(12) .and. finite_q, f)

      ! ------------------------------------------ TDDFT interaction G
      if (want(10)) call g_tensor(g)
      if (want(16)) call write_overlaps(g, ivb)
   end subroutine run_kernels

   !> Kernel matrices as text files ('auto': up to 3000 pairs) or binary.
   logical function text_format(np)
      integer, intent(in) :: np
      text_format = kernel_format == 'text' .or. (kernel_format /= 'binary' .and. np <= 3000)
   end function text_format

   !> Write the kernels that have factors as factors? (LR only with the
   !> Coulomb sum of the crystal or of a layer.)
   logical function use_factors(lr)
      logical, intent(in) :: lr
      use_factors = kernel_format == 'factored' .or. &
                    (kernel_format == 'auto' .and. pair_type == 'window')
      if (lr .and. coulomb_sum == 'home') use_factors = .false.
   end function use_factors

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
   !> For pairs of momentum q (q_pair) the second line ends with q and |q|
   !> (bohr^-1), and the pair lines are "p k v c k+q (re,im)": the last number is <v k|exp(-iq.r)|c k+q>.
   subroutine write_pairs(g, w)
      type(qe_grid),  intent(in) :: g
      type(psi_grid), intent(in) :: w
      complex(dp), allocatable :: y(:,:), rho(:)
      integer :: u, k, jv, jc, p, c0, c1
      if (allocated(w%kmap)) then
         p = nk*n_val*n_cond
         call block_range(p, rank, c0, c1)
         allocate(y(1, max(1, c1-c0+1)), rho(p))
         call pair_densities(g, w, p, reshape([0, 0, 0], [3, 1]), nblk, y)
         rho = zero
         rho(c0:c1) = y(1, 1:c1-c0+1)
         call para_sum(rho)
      end if
      if (.not. ionode) return
      u = open_new(pair_file)
      write(u,'(a)') '# BEE pairs: np nk n_val n_cond iv ic nbnd_file volume(bohr^3)'// &
                     ' pair_type, then lines "p k v c"'
      if (allocated(w%kmap)) then
         write(u,'(7i8,es24.15e3,1x,a,3f16.12,es24.15e3)') nk*n_val*n_cond, nk, n_val, n_cond, iv, ic, &
                                      nbnd_file, g%volume, trim(pair_type), q_pair, &
                                      sqrt(sum(matmul(2.0_dp*pi*reciprocal_vectors(g), q_pair)**2))
      else
         write(u,'(7i8,es24.15e3,1x,a)') nk*n_val*n_cond, nk, n_val, n_cond, iv, ic, &
                                      nbnd_file, g%volume, trim(pair_type)
      end if
      do k = 1, nk
         do jv = 1, n_val
            do jc = 1, n_cond
               p = pair_index(k, jv, jc)
               if (allocated(w%kmap)) then
                  write(u,'(5i8,1x,"(",es24.15e3,",",es24.15e3,")")') p, k, iv - n_val + jv, &
                     ic + jc - 1, w%kmap(k), real(rho(p)), aimag(rho(p))
               else
                  write(u,'(4i8)') p, k, iv - n_val + jv, ic + jc - 1
               end if
            end do
         end do
      end do
      close(u)
   end subroutine write_pairs

   !> k-points of kpoints_file (written by 'import'), crystal coordinates, on
   !> all ranks.
   subroutine read_kpoints(xk)
      real(dp), intent(out) :: xk(:,:)
      character(len=256) :: line
      real(dp) :: r(3)
      integer  :: u, k, i, ios
      xk = 0.0_dp
      if (ionode) then
         u = open_old(kpoints_file)
         k = 0
         do
            read(u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (len_trim(line) == 0 .or. index(line, '#') > 0) cycle
            k = k + 1
            if (k > size(xk, 2)) exit
            read(line, *, iostat=ios) i, r, xk(:,k)
            if (ios /= 0) call bee_error('read_kpoints', 'bad line in '//trim(kpoints_file))
         end do
         close(u)
         if (k /= size(xk, 2)) call bee_error('read_kpoints', trim(kpoints_file)// &
            ' does not hold nk k-points (it is written by calculation = ''import'')')
      end if
      call para_bcast(xk)
   end subroutine read_kpoints

   !> Pairs of momentum q_pair: w%kmap(k) = k-point k + q (up to a reciprocal
   !> lattice vector) and w%phase = exp(-iq.r).
   subroutine pair_momentum(g, w)
      type(qe_grid),  intent(in)    :: g
      type(psi_grid), intent(inout) :: w
      real(dp) :: xk(3, nk), x(3), ph
      integer  :: k, p, r
      call read_kpoints(xk)
      if (psi_phase /= 'bloch') call bee_error('pair_momentum', 'q_pair needs'// &
         ' psi_phase = ''bloch'' wavefunctions')
      allocate(w%kmap(nk), w%phase(w%r0:w%r1))
      do k = 1, nk
         x = xk(:,k) + q_pair
         w%kmap(k) = 0
         do p = 1, nk
            if (all(abs(xk(:,p) - x - anint(xk(:,p) - x)) < 1.0e-5_dp)) w%kmap(k) = p
         end do
         if (w%kmap(k) == 0) call bee_error('pair_momentum', 'k + q_pair is not on the'// &
            ' k mesh: q_pair must be the difference of two k-points')
      end do
      do r = w%r0, w%r1
         ph = 2.0_dp*pi*dot_product(q_pair, g%frac(:,r))
         w%phase(r) = cmplx(cos(ph), -sin(ph), dp)
      end do
      if (ionode) write(stdout,'(a,3f10.6,a)') ' pairs (v,k) -> (c,k+q), q =', q_pair, &
         ' (crystal coordinates)'
   end subroutine pair_momentum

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
            'corr LR Slater W G fxcG vbar poles LRC contact overlap')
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
         if (use_factors(.false.)) then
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
   end subroutine gspace_kernels

   !> d(:,p) = <v k|r|c k> (bohr) of pair p from dipole_file: for each k,
   !> n, m (nbnd_file bands) three lines "(re,im)" = <n|r|m>_x,y,z
   subroutine pair_dipoles(d)
      complex(dp), intent(out) :: d(:,:)
      complex(dp), allocatable :: dk(:,:,:)
      complex(dp) :: z
      integer :: ud, k, nb, mb, j, jv, jc, ios
      allocate(dk(3, nbnd_file, nbnd_file))
      ud = open_old(dipole_file)
      do k = 1, nk
         do nb = 1, nbnd_file
            do mb = 1, nbnd_file
               do j = 1, 3
                  read(ud, *, iostat=ios) z
                  if (ios /= 0) call bee_error('pair_dipoles', trim(dipole_file)// &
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

   !> F <- F - (alpha_lr/V) (e.d_p)* (e.d_q), e = lr_direction: the G = 0 term of
   !> the LR kernel for q -> 0 along e (columns of this rank).
   subroutine add_head(g, n, f)
      type(qe_grid), intent(in)    :: g
      integer,       intent(in)    :: n
      complex(dp),   intent(inout) :: f(:,:)
      complex(dp), allocatable :: d(:,:), h(:)
      real(dp) :: e(3)
      integer  :: c0, c1, q
      e = lr_direction/sqrt(sum(lr_direction**2))
      allocate(d(3, n), h(n))
      if (ionode) call pair_dipoles(d)
      call para_bcast(d)
      h = matmul(e, d)
      call block_range(n, rank, c0, c1)
      do q = c0, c1
         f(:, q-c0+1) = f(:, q-c0+1) - (alpha_lr/g%volume)*conjg(h)*h(q)
      end do
      if (ionode) write(stdout,'(a,3f8.4)') ' LR: q -> 0 term for light polarised along', e
   end subroutine add_head

   !> LR (periodic or slab), LRC and contact as factors y^H M y on the G vectors
   !> |G|^2 < g_cutoff (LRC: G = 0 only), or as matrices built from them.
   !> Pairs of momentum q: |q+G|^2 < g_cutoff, v(q+G) with G = 0, and vbar, the
   !> exchange +v(q+G).
   subroutine planewave_kernels(g, w, n, do_lr, do_lrc, do_contact, do_vbar, f)
      type(qe_grid),  intent(in)  :: g
      type(psi_grid), intent(in)  :: w
      integer,        intent(in)  :: n
      logical,        intent(in)  :: do_lr, do_lrc, do_contact, do_vbar
      complex(dp),    intent(out) :: f(:,:)
      integer,     allocatable :: mill(:,:)
      complex(dp), allocatable :: y(:,:), m(:,:), d(:,:), y0(:)
      real(dp) :: b(3,3), e(3), s(2)
      integer  :: ng, ig, c0, c1, p, i
      logical  :: head, slab
      slab = coulomb_sum == 'slab'
      if (slab .and. q_pair(3) /= 0.0_dp) call bee_error('planewave_kernels', &
         'coulomb_sum = ''slab'' needs q_pair in the plane of the layer')
      call g_list(g, merge(g_cutoff, 0.0_dp, do_lr .or. do_contact .or. do_vbar), mill, q_pair)
      ng = size(mill, 2)
      call block_range(n, rank, c0, c1)
      allocate(y(ng, c0:max(c0, c1)), m(ng, ng))
      call pair_densities(g, w, n, mill, nblk, y)
      if (ionode) write(stdout,'(a,i0,a)') ' plane waves in the factored kernels: ', ng, &
         ' (|q+G|^2 < g_cutoff)'
      call lap_time('pair densities on the G vectors')
      if (do_contact) then
         ! part of sum_p int |B_p|^2 kept by the G vectors
         s = 0.0_dp
         do i = c0, c1, nblk
            s(1) = s(1) + sum(abs(y(:, i:min(i+nblk-1, c1)))**2)/g%volume
         end do
         s(2) = pair_norms(g, w, n)
         call para_sum(s(1:1))
         if (ionode) write(stdout,'(a,f8.4)') ' contact: fraction of sum_p int |B_p|^2'// &
            ' inside g_cutoff =', s(1)/s(2)
         m = zero
         do ig = 1, ng
            m(ig, ig) = 1.0_dp/g%volume
         end do
         call put('contact', m, y)
      end if
      b = 2.0_dp*pi*reciprocal_vectors(g)
      if (any(q_pair /= 0.0_dp)) then
         m = zero
         do ig = 1, ng
            m(ig, ig) = coulomb_g(g, b, mill(:,ig), slab, q_pair)/g%volume
         end do
         if (do_vbar) call put('vbar', m, y)
         m = -(alpha_lr/(4.0_dp*pi))*m
         if (do_lr) call put('LR', m, y)
         return
      end if
      if (.not. (do_lr .or. do_lrc)) return
      ! G = 0: conj(i e . <c|r|v>) of the q -> 0 term
      head = do_lrc .or. (coulomb_sum == 'periodic' .and. any(lr_direction /= 0.0_dp))
      if (do_lrc .and. all(lr_direction == 0.0_dp)) call bee_error('planewave_kernels', &
         'kernel LRC needs lr_direction')
      y(1, :) = zero
      if (head) then
         e = lr_direction/sqrt(sum(lr_direction**2))
         allocate(d(3, n), y0(n))
         if (ionode) call pair_dipoles(d)
         call para_bcast(d)
         y0 = -zi*matmul(e, d)
         do p = c0, c1
            y(1, p) = y0(p)
         end do
         if (ionode) write(stdout,'(a,3f8.4)') ' q -> 0 term for light polarised along', e
      end if
      if (do_lrc) call put('LRC', reshape([cmplx(-alpha_lr/g%volume, 0.0_dp, dp)], &
                                          [1,1]), y(1:1,:))
      if (.not. do_lr) return
      m = zero
      if (head) m(1,1) = -alpha_lr/g%volume
      do ig = 2, ng
         m(ig, ig) = -(alpha_lr/(4.0_dp*pi))*coulomb_g(g, b, mill(:,ig), slab)/g%volume
      end do
      call put('LR', m, y)
   contains
      subroutine put(name, m, y)
         character(len=*), intent(in) :: name
         complex(dp), intent(in) :: m(:,:), y(:,:)
         complex(dp), allocatable :: mc(:,:), yc(:,:)
         character(len=len_path) :: fname
         if (use_factors(.false.)) then
            fname = trim(kernel_prefix)//name//'.dat'
            call write_factors(fname, n, m, y)
            call lap_time('written '//trim(fname)//' (factored)')
         else
            mc = m; yc = y
            f = zero
            call factors_to_matrix(n, n, mc, yc, f)
            call write_kernel(name, n, f)
         end if
      end subroutine put
   end subroutine planewave_kernels

   !> sum_p int |B(r,p)|^2 on the grid = sum_k int n_v(r,k) n_c(r,k).
   real(dp) function pair_norms(g, w, n) result(x)
      type(qe_grid),  intent(in) :: g
      type(psi_grid), intent(in) :: w
      integer,        intent(in) :: n
      complex(dp), allocatable :: b(:,:)
      integer :: p, p1
      allocate(b(max(1, w%r1-w%r0+1), nblk))
      x = 0.0_dp
      do p = 1, n, nblk
         p1 = min(p + nblk - 1, n)
         call pair_block(w, .false., p, p1, b)
         if (w%r1 >= w%r0) x = x + g%dv*sum(abs(b(:, 1:p1-p+1))**2)
      end do
      call para_sum(x)
   end function pair_norms

   !> Overlaps S_nm(k) = <u_nk|u_m,k+b> = dV sum_r psi*_nk(r) exp(-ib.r) psi_m,k+b(r)
   !> of the bands iv-n_val+1..ic+n_cond-1 between every k-point and its
   !> neighbour b = b_i/N_i of the k mesh (N_i > 1; crystal coordinates of
   !> kpoints_file), used by tddft for the motion of the electrons within the
   !> bands. psi_file must hold Bloch states (psi_phase = 'bloch').
   !> File: 'BEEOVL01', int32 nk, first band, nb, ndir, a1, a2, a3 (bohr),
   !> then per direction int32 i, N_i, k+b(nk) and complex128 S(nb,nb,nk).
   !> ivb = last valence band: the smallest singular values of S within the
   !> bands m..ivb and ivb+1..m show which windows can be used.
   subroutine write_overlaps(g, ivb)
      type(qe_grid), intent(in) :: g
      integer,       intent(in) :: ivb
      type(psi_grid) :: w
      real(dp),    allocatable :: xk(:,:)
      complex(dp), allocatable :: s(:,:,:), t(:,:)
      integer,     allocatable :: kpb(:)
      complex(dp) :: ph
      real(dp) :: x(3), sg, smin, wv(ivb), wc(ivb+1:max(iv, ic+n_cond))
      integer  :: mesh(3), lo, hi, nb, uo, k, p, i, r1, is, ib, m, ndir, ios
      lo = min(iv - n_val + 1, ic); hi = max(iv, ic + n_cond - 1)
      nb = hi - lo + 1
      allocate(xk(3, nk), kpb(nk), s(nb, nb, nk))
      call read_kpoints(xk)
      ! mesh: number of different coordinates along each direction
      do i = 1, 3
         mesh(i) = 0
         do k = 1, nk
            if (.not. any(abs(xk(i,1:k-1) - xk(i,k) - anint(xk(i,1:k-1) - xk(i,k))) &
                          < 1.0e-5_dp)) mesh(i) = mesh(i) + 1
         end do
      end do
      if (product(mesh) /= nk) call bee_error('write_overlaps', 'the k-points of '// &
         trim(kpoints_file)//' are not a full uniform mesh')
      ndir = count(mesh > 1)
      w%nv = 0; w%nc = nb
      call read_psi_grid(psi_file, g, nk, nbnd_file, [(lo + i - 1, i = 1, nb)], w)
      if (ionode) then
         open(newunit=uo, file=overlap_output_file, access='stream', form='unformatted', &
              status='replace', action='write', iostat=ios)
         if (ios /= 0) call bee_error('write_overlaps', 'cannot create '// &
                                      trim(overlap_output_file))
         write(uo) 'BEEOVL01', int([nk, lo, nb, ndir], i4), g%avec
      end if
      allocate(t(w%r0:max(w%r0,w%r1), nb))
      smin = 2.0_dp
      wv = 1.0_dp
      wc = 1.0_dp
      do i = 1, 3
         if (mesh(i) == 1) cycle
         do k = 1, nk
            x = xk(:,k)
            x(i) = x(i) + 1.0_dp/mesh(i)
            kpb(k) = 0
            do p = 1, nk
               if (all(abs(xk(:,p) - x - anint(xk(:,p) - x)) < 1.0e-5_dp)) kpb(k) = p
            end do
            if (kpb(k) == 0) call bee_error('write_overlaps', 'k-point mesh is not uniform')
            s(:,:,k) = zero
            do is = 1, w%npol
               do r1 = w%r0, w%r1
                  sg = 2.0_dp*pi*g%frac(i,r1)/mesh(i)
                  ph = g%dv*cmplx(cos(sg), -sin(sg), dp)
                  do ib = 1, nb
                     t(r1,ib) = ph*w%psi(r1,is,ib,kpb(k))
                  end do
               end do
               if (w%r1 >= w%r0) s(:,:,k) = s(:,:,k) &
                  + matmul(conjg(transpose(w%psi(:,is,:,k))), t)
            end do
         end do
         call para_sum(s)
         do k = 1, nk
            do m = 1, nb
               smin = min(smin, sum(abs(s(:,m,k))**2))
            end do
            do m = lo, ivb
               wv(m) = min(wv(m), smallest_overlap(s(m-lo+1:ivb-lo+1, m-lo+1:ivb-lo+1, k)))
            end do
            do m = ivb + 1, hi
               wc(m) = min(wc(m), smallest_overlap(s(ivb-lo+2:m-lo+1, ivb-lo+2:m-lo+1, k)))
            end do
         end do
         if (ionode) write(uo) int([i, mesh(i)], i4), int(kpb, i4), s
      end do
      if (ionode) then
         close(uo)
         write(stdout,'(a,3(i0,1x),a,i0,a,i0,a)') ' overlaps: k mesh ', mesh, ', bands ', &
            lo, '..', hi, ''
         write(stdout,'(a,f7.4,a)') ' smallest norm of a state in the bands of its'// &
            ' neighbour =', smin, ' (1 = window closed, dense mesh)'
         write(stdout,'(a)') ' windows for the motion within the bands: smallest singular'// &
            ' value of the overlaps (above 0.5: usable, near 0: the window cuts crossing bands)'
         do m = ivb, lo, -1
            write(stdout,'(a,i0,a,i0,a,f7.4)') '   valence bands ', m, '..', ivb, ': ', wv(m)
         end do
         do m = ivb + 1, hi
            write(stdout,'(a,i0,a,i0,a,f7.4)') '   conduction bands ', ivb + 1, '..', m, ': ', wc(m)
         end do
      end if
      call lap_time('written '//trim(overlap_output_file))
   end subroutine write_overlaps

end module bee_kernels
