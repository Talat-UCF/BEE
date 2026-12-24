!> The electron-hole interaction of the dynamics ('tddft', 'qed_tddft'):
!>
!>   B_k(l,m)(t) = sum_{p,a,b} F(klm, pab) w(p) u_p(a,b)(t)
!>
!> with the pair kernels F of calculation = 'kernel', distributed over the MPI
!> ranks as in the exciton run (text, binary or factored files, bee_matrix).
!>
!> A pair (k,v,c) of pair_file stands for psi_c psi*_v, i.e. for the element
!> (c,v) of B and of rho. Pairs of pair_type = 'exciton' hold only c in the
!> conduction and v in the valence bands: B(c,v) = sum F w rho(c,v) and
!> B(v,c) = B(c,v)*, the Tamm-Dancoff form of the exciton run (kernel_coupling
!> = 'tda'). Pairs of pair_type = 'window' hold all bands: excitations and
!> de-excitations are coupled ('full', the full Casida equation for a weak
!> field), and so are the changes of the occupations.
!>
!> pole_file (kernel K(w) = K + sum_n g_n g_n^H/(w - wbar_n), 'tda'): one
!> auxiliary amplitude per pole, i dy_n/dt = (wbar_n - i Gamma) y_n +
!> sum_p g*(p,n) w(p) rho(p), and B(p) = ... + sum_n g(p,n) y_n(t).
module bee_interaction
   use bee_kinds
   use bee_variables
   use bee_parallel
   use bee_io,     only: open_old, to_lower
   use bee_matrix, only: kernel_factors, read_kernel, hermitian_part
   use bee_casida, only: read_poles
   implicit none
   private
   public :: interaction_setup, interaction_apply, pair_volume, npole, pole_e

   integer :: np = 0, npole = 0
   logical :: tda = .false.
   logical, allocatable :: diagonal(:)              ! M of the factored kernels
   integer, allocatable :: pk(:), pl(:), pm(:)      ! u(pl,pm,pk) of pair p
   complex(dp), allocatable :: kmat(:,:)            ! columns of this rank
   type(kernel_factors), allocatable :: fs(:)
   real(dp),    allocatable :: pole_e(:)            ! wbar (eV)
   complex(dp), allocatable :: g(:,:)               ! g(p,n), (eV)^(1/2)

contains

   !> Read the kernels. from_g: the B term of fxc_mode = 'adiabatic' or
   !> 'memory' (g_file, in 1/bohr^3), else the kernels of &casida (in eV).
   subroutine interaction_setup(from_g, nv)
      logical, intent(in) :: from_g
      integer, intent(in) :: nv
      character(len=16) :: ptype
      real(dp) :: dev, vol, x
      integer  :: i, j, nb, nf
      logical  :: ex
      nb = band_max - band_min + 1
      np = 0; npole = 0
      if (from_g) then
         if (is_text_g(g_file)) then
            call read_text_g(nb)
            return
         end if
         ex = len_trim(pair_file) > 0
         if (.not. ex) pair_file = 'pairs_window.dat'
         call read_pair_list(ptype, vol)
         call read_kernel(g_file, np, np, 1.0_dp, kmat, fs)
      else
         if (len_trim(pair_file) == 0) call bee_error('interaction_setup', &
            'fxc_mode = ''kernel'' needs &casida pair_file (written by the kernel run)')
         call read_pair_list(ptype, vol)
         x = kernel_scale/epsilon*hartree_ev
         if (len_trim(kernel_file) > 0) call read_kernel(kernel_file, np, np, x, kmat, fs)
         if (len_trim(corr_file) > 0) &
            call read_kernel(corr_file, np, np, x_corr*hartree_ev, kmat, fs)
         if (len_trim(pole_file) > 0) then
            call read_poles(np, pole_e, g)
            npole = size(pole_e)
            pole_e = pole_e*hartree_ev
            g = g*sqrt(kernel_scale/epsilon)*hartree_ev
         end if
      end if
      if (allocated(kmat)) then
         call hermitian_part(np, np, kmat, dev, .true.)
         if (ionode .and. dev > herm_tol) write(stdout,'(a,es9.2,a)') &
            ' note: the kernel matrix is not Hermitian (', dev, '); (K + K^H)/2 is used'
      end if
      if (ptype == 'trion') call bee_error('interaction_setup', &
         'trion pairs have no meaning in the density matrix dynamics')
      select case (kernel_coupling)
      case ('auto')
         tda = ptype /= 'window'
      case ('tda')
         tda = .true.
      case ('full')
         tda = .false.
         if (ptype /= 'window') call bee_error('interaction_setup', 'kernel_coupling'// &
            ' = ''full'' needs a kernel with pair_type = ''window'': the pairs of'// &
            ' the exciton run hold no de-excitations')
      end select
      if (npole > 0 .and. .not. tda) call bee_error('interaction_setup', &
         'pole_file belongs to kernel_coupling = ''tda''')
      do i = 1, np
         if (min(pl(i), pm(i)) < band_min .or. max(pl(i), pm(i)) > band_max) &
            call bee_error('interaction_setup', 'the pairs of '//trim(pair_file)// &
               ' use bands outside band_min..band_max')
      end do
      pl = pl - band_min + 1
      pm = pm - band_min + 1
      if (tda) then                        ! only (c,v) elements take part
         do i = 1, np
            if (pl(i) <= nv .or. pm(i) > nv) pk(i) = 0
         end do
      end if
      if (ionode) then
         write(stdout,'(a,i0,a)') ' interaction: ', np, ' pairs ('//trim(ptype)// &
            ') from '//trim(pair_file)//', '//trim(merge('Tamm-Dancoff ', &
            'full coupling', tda))
         if (npole > 0) write(stdout,'(a,i0,a,f10.4,a,f10.4,a)') '   f_xc poles: ', npole, &
            ' (', minval(pole_e), ' to', maxval(pole_e), ' eV)'
      end if
      nf = 0
      if (allocated(fs)) nf = size(fs)
      allocate(diagonal(nf))
      do i = 1, nf                         ! LR, LRC, contact: M is diagonal
         diagonal(i) = .true.
         do j = 1, fs(i)%ng
            if (any(fs(i)%m(1:j-1,j) /= zero) .or. any(fs(i)%m(j+1:,j) /= zero)) &
               diagonal(i) = .false.
         end do
         if (ionode) write(stdout,'(a,i0,a)') '   factored kernel, ', fs(i)%ng, ' plane waves'
      end do
   end subroutine interaction_setup

   !> B = F w u for all k-points (u and b on all ranks); with poles, B also
   !> gets sum_n g_n y_n and src the driving term of dy/dt.
   subroutine interaction_apply(wk, u, b, y, src)
      real(dp),    intent(in)  :: wk(:)
      complex(dp), intent(in)  :: u(:,:,:)
      complex(dp), intent(out) :: b(:,:,:)
      complex(dp), intent(in),  optional :: y(:)
      complex(dp), intent(out), optional :: src(:)
      complex(dp), allocatable :: x(:), r(:), t(:)
      integer :: p, c0, c1, i, nb, nk1, k
      nb = size(u, 1); nk1 = size(u, 3)
      call block_range(np, rank, c0, c1)
      allocate(x(np), r(np))
      x = zero; r = zero
      do p = c0, c1
         if (pk(p) > 0) x(p) = wk(pk(p))*u(pl(p), pm(p), pk(p))
      end do
      if (c1 >= c0) then
         if (allocated(kmat)) call zgemv('N', np, c1-c0+1, (1.0_dp,0.0_dp), kmat, np, &
                                         x(c0:c1), 1, zero, r, 1)
         if (npole > 0) then
            r(c0:c1) = r(c0:c1) + matmul(g(c0:c1,:), y)
            src = matmul(x(c0:c1), conjg(g(c0:c1,:)))
         end if
      else if (npole > 0) then
         src = zero
      end if
      if (npole > 0) call para_sum_raw(src, npole)
      if (allocated(fs)) then
         do i = 1, size(fs)
            allocate(t(fs(i)%ng))
            t = zero
            if (c1 >= c0) call zgemv('N', fs(i)%ng, c1-c0+1, (1.0_dp,0.0_dp), fs(i)%y, &
                                     fs(i)%ng, x(c0:c1), 1, zero, t, 1)
            call para_sum_raw(t, size(t))
            if (diagonal(i)) then
               do k = 1, size(t)
                  t(k) = fs(i)%m(k,k)*t(k)
               end do
            else
               t = matmul(fs(i)%m, t)
            end if
            if (c1 >= c0) call zgemv('C', fs(i)%ng, c1-c0+1, (1.0_dp,0.0_dp), fs(i)%y, &
                                     fs(i)%ng, t, 1, (1.0_dp,0.0_dp), r(c0:c1), 1)
            deallocate(t)
         end do
      end if
      call para_sum_raw(r, np)
      b = zero
      do p = 1, np
         if (pk(p) == 0) cycle
         b(pl(p), pm(p), pk(p)) = b(pl(p), pm(p), pk(p)) + r(p)
         if (tda) b(pm(p), pl(p), pk(p)) = b(pm(p), pl(p), pk(p)) + conjg(r(p))
      end do
      if (.not. tda) then
         do k = 1, nk1
            b(:,:,k) = 0.5_dp*(b(:,:,k) + conjg(transpose(b(:,:,k))))
         end do
      end if
   end subroutine interaction_apply

   !> pair_file: header "# ...", "np nk nv nc iv ic nbnd V type", "p k v c".
   subroutine read_pair_list(ptype, vol)
      character(len=16), intent(out) :: ptype
      real(dp),          intent(out) :: vol
      integer  :: u, ios, nkh, h(5), i, j
      real(dp) :: x(3), q(3)
      character(len=512) :: line
      x = 0.0_dp; ptype = ' '
      if (ionode) then
         u = open_old(pair_file)
         read(u, '(a)') line
         read(u, '(a)') line
         read(line, *, iostat=ios) np, nkh, h, vol, ptype, q
         if (ios == 0 .and. any(q /= 0.0_dp)) call bee_error('read_pair_list', &
            trim(pair_file)//' holds pairs of momentum q (q_pair); light excites q = 0')
         read(line, *, iostat=ios) np, nkh, h, vol, ptype
         if (ios /= 0) call bee_error('read_pair_list', 'cannot read the header of '// &
                                      trim(pair_file))
         if (nkh /= nk) call bee_error('read_pair_list', trim(pair_file)// &
                                       ' has another number of k-points')
         x = [real(np, dp), vol, real(index('exciton window  trion   ', trim(ptype)), dp)]
      end if
      call para_bcast(x)
      np = nint(x(1)); vol = x(2)
      ptype = trim(merge('exciton', merge('window ', 'trion  ', nint(x(3)) == 9), &
                         nint(x(3)) == 1))
      allocate(pk(np), pl(np), pm(np))
      if (ionode) then
         do i = 1, np
            read(u, *, iostat=ios) j, pk(i), pm(i), pl(i)
            if (ios /= 0 .or. j /= i) call bee_error('read_pair_list', 'bad line in '// &
                                                     trim(pair_file))
         end do
         close(u)
      end if
      call bcast_int(pk); call bcast_int(pl); call bcast_int(pm)
   end subroutine read_pair_list

   subroutine bcast_int(a)
      integer, intent(inout) :: a(:)
      real(dp), allocatable :: x(:)
      x = real(a, dp)
      call para_bcast(x)
      a = nint(x)
   end subroutine bcast_int

   !> Cell volume (bohr^3) of the header of pair_file; 0 if there is none.
   real(dp) function pair_volume() result(vol)
      integer  :: u, ios, h(7)
      real(dp) :: x(1)
      logical  :: ex
      character(len=256) :: line
      x = 0.0_dp
      if (ionode .and. len_trim(pair_file) > 0) then
         inquire(file=pair_file, exist=ex)
         if (ex) then
            u = open_old(pair_file)
            read(u, '(a)', iostat=ios) line
            read(u, *, iostat=ios) h, x(1)
            if (ios /= 0) x = 0.0_dp
            close(u)
         end if
      end if
      call para_bcast(x)
      vol = x(1)
   end function pair_volume

   !> g_file is the text tensor of kernels = 'G' (no BEE tag, six indices)?
   logical function is_text_g(fname) result(txt)
      character(len=*), intent(in) :: fname
      character(len=512) :: line
      real(dp) :: x(1)
      complex(dp) :: z
      integer  :: u, ios, i(6)
      x = 0.0_dp
      if (ionode) then
         u = open_old(fname)
         do
            read(u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
            read(line, *, iostat=ios) i, z
            if (ios == 0) x = 1.0_dp
            exit
         end do
         close(u)
      end if
      call para_bcast(x)
      txt = x(1) > 0.5_dp
   end function is_text_g

   !> The text tensor G(l,m,a,b,k,p) as a distributed matrix over all pairs of
   !> the window. Every rank reads the file and keeps its columns.
   subroutine read_text_g(nb)
      integer, intent(in) :: nb
      character(len=512) :: line
      complex(dp) :: z
      integer :: u, ios, k, p, l, m, a, b, i, c0, c1, col
      np = nb*nb*nk
      tda = .false.
      allocate(pk(np), pl(np), pm(np))
      i = 0
      do k = 1, nk
         do m = 1, nb
            do l = 1, nb
               i = i + 1
               pk(i) = k; pl(i) = l; pm(i) = m
            end do
         end do
      end do
      call block_range(np, rank, c0, c1)
      allocate(kmat(np, max(1, c1-c0+1)))
      kmat = zero
      u = open_old(g_file)
      do
         read(u, '(a)', iostat=ios) line
         if (ios /= 0) exit
         if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
         read(line, *, iostat=ios) k, p, l, m, a, b, z
         if (ios /= 0) call bee_error('read_text_g', 'bad line in '//trim(g_file)// &
                                      ': '//trim(line))
         if (min(l,m,a,b) < band_min .or. max(l,m,a,b) > band_max) cycle
         if (min(k,p) < 1 .or. max(k,p) > nk) cycle
         l = l - band_min + 1; m = m - band_min + 1
         a = a - band_min + 1; b = b - band_min + 1
         col = a + nb*(b-1 + nb*(p-1))
         if (col >= c0 .and. col <= c1) kmat(l + nb*(m-1 + nb*(k-1)), col-c0+1) = z
      end do
      close(u)
   end subroutine read_text_g

end module bee_interaction
