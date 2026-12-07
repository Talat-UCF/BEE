!> All user-settable parameters of BEE, with their default values.
!> Every variable here can be set in the input file through the namelist
!> group named in the comment above it (see bee_input.f90).
!> Sizes that depend on the system (number of k-points, grid, sites...)
!> default to 0 and must be given in the input.
module bee_variables
   use bee_kinds
   implicit none
   public

   integer, parameter :: len_path = 256
   integer, parameter :: max_orb  = 32

   ! =========================================================== &control
   !> 'kernel'  : build the k-space kernel matrices from wavefunctions
   !> 'exciton' : static exciton spectrum (Casida/TDA-like eigenproblem)
   !> 'trion'   : as 'exciton' plus the electron-electron term W
   !> 'dmft'    : Matsubara DMFT with the IPT impurity solver
   !> 'fxc'     : dynamical xc kernel f_xc(omega) from a DMFT self-energy
   character(len=16) :: calculation = 'exciton'
   integer           :: verbosity   = 1       !< 0 quiet, 1 normal, 2 debug

   ! ============================================================ &system
   integer  :: nk     = 0           !< number of k-points (required)
   integer  :: ik_ref = 0           !< reference k-point: hole (and, for
                                    !< trions, the second electron); 0 = nk
   character(len=len_path) :: energy_file = 'energy'     !< E(k), one per line
   character(len=8)        :: energy_unit = 'hartree'    !< 'hartree' or 'ev'
   character(len=len_path) :: weight_file = 'weight.dat' !< kx ky kz w(k)

   ! ============================================================ &kernel
   character(len=len_path) :: psi_file            = 'psi.dat'
   character(len=len_path) :: density_file        = 'density.dat'
   character(len=len_path) :: density_nonloc_file = 'density_nonloc.dat'
   character(len=len_path) :: kernel_prefix       = 'F_tr_kq_'
   character(len=len_path) :: w_output_file       = 'W_kq.dat'
   !> space separated list of: local LDA GEA PW91 PBE corr LR Slater W
   character(len=256) :: kernels = 'LR'
   integer  :: n1 = 0, n2 = 0, n3 = 0  !< real-space grid along a1, a2, a3
   integer  :: nbnd_file = 0           !< bands stored per k in psi_file
   integer  :: iv = 0                  !< valence band index (hole)
   integer  :: ic = 0                  !< conduction band index (electron)
   real(dp) :: a1(3) = 0.0_dp, a2(3) = 0.0_dp, a3(3) = 0.0_dp  !< bohr
   real(dp) :: n_min = 1.0e-12_dp      !< density below which fx = 0
   real(dp) :: g_lr = -1.0_dp          !< strength of the -1/|r-r'| LR kernel
   real(dp) :: g_self_lr = -1.0_dp     !< on-site (r = r') value, LR kernel
   real(dp) :: g_self_slater = -2.0_dp !< on-site value, Slater kernel
   logical  :: minimum_image = .false. !< periodic minimum-image distances

   ! ============================================================ &casida
   character(len=len_path) :: kernel_file = 'F_tr_kq_LR.dat' !< e-h kernel
   character(len=len_path) :: corr_file   = ' '              !< optional
   character(len=len_path) :: w_file      = 'W_kq.dat'       !< trions only
   real(dp) :: kernel_scale   = 1.0_dp   !< extra factor on the e-h kernel
   real(dp) :: epsilon        = 1.0_dp   !< screening of the e-h kernel
   real(dp) :: x_corr         = 0.0_dp   !< weight of the correlation kernel
   real(dp) :: epsilon_ee     = 1.0_dp   !< screening of W (trions)
   real(dp) :: ee_spin_factor = 0.5_dp   !< only opposite-spin electron
   !> 'column'   : K(i,j)*w(j), upper triangle used (original BEE behaviour)
   !> 'symmetric': K(i,j)*sqrt(w(i)*w(j)) (exactly Hermitian)
   character(len=16) :: weighting = 'column'
   logical  :: write_vectors = .true.
   logical  :: spectra       = .false.   !< absorption_0 / emission_0
   !> 'legacy'  : original definition (row of the eigenvector matrix)
   !> 'weighted': sum_k w(k) |A(k,lambda)|^2
   character(len=16) :: oscillator = 'legacy'
   real(dp) :: omega_min      = 0.0_dp   !< eV
   real(dp) :: omega_step     = 0.02_dp  !< eV
   integer  :: n_omega        = 1001
   real(dp) :: gamma2         = 0.01_dp  !< eV^2, added to (w-E)^2
   real(dp) :: temperature_em = 0.01_dp  !< eV, emission (Boltzmann factor)
   real(dp) :: emission_scale = 0.8_dp/1600.0_dp

   ! ======================================================= &dmft / &fxc
   character(len=len_path) :: dos_file = 'Total_DOS.dat'
   integer  :: n_orb = 0              !< orbitals per site (per spin)
   integer  :: n_eps = 0              !< energy points in dos_file
   real(dp) :: mu    = 0.0_dp         !< chemical potential (eV)

   ! ============================================================== &dmft
   integer  :: n_site      = 0        !< sites (atoms) in dos_file
   integer  :: imp_site    = 0        !< correlated site; 0 = n_site
   integer  :: n_corr      = 0        !< correlated orbitals (1..n_corr)
   integer  :: dos_column_map(max_orb) = 0  !< file column -> orbital;
                                            !< 0 = identity
   real(dp) :: d_eps       = 0.015_dp !< energy step of dos_file (eV)
   integer  :: i_fermi     = 0        !< last eps index below E_F; 0 = auto
   real(dp) :: temperature = 0.1_dp   !< eV
   integer  :: n_matsubara = 50       !< frequencies -n..n-1
   real(dp) :: u_start     = 4.0_dp   !< Hubbard U (eV), first value
   real(dp) :: u_step      = 0.0_dp   !< increment of U in a scan
   integer  :: n_u         = 1        !< number of U values
   real(dp) :: j_over_u    = 0.25_dp  !< Hund J = j_over_u * U
   real(dp) :: alpha_u     = 1.0_dp   !< scale of second-order Sigma
   real(dp) :: sigma_init  = 0.1_dp   !< Sigma_start = -i*sigma_init
   real(dp) :: mix         = 0.32_dp  !< linear mixing of Sigma
   real(dp) :: mix_late    = 0.2_dp   !< mixing once dSigma < mix_switch
   real(dp) :: mix_switch  = 1500.0_dp
   real(dp) :: tol_sigma   = 0.1_dp
   real(dp) :: tol_mu      = 1.0e-6_dp
   integer  :: max_iter    = 1000
   logical  :: update_mu   = .false.  !< Newton search of mu (n_electrons)
   real(dp) :: n_electrons = 0.0_dp
   real(dp) :: mu_damping  = 0.001_dp !< Newton step damping
   logical  :: ipt_interpolation = .false. !< A,B interpolation of IPT

   ! =============================================================== &fxc
   character(len=len_path) :: sigma_file = 'Sigma_total.out'
   integer  :: n_w        = 0         !< real frequencies -n_w..n_w-1
   integer  :: skip_cols  = 2         !< columns after eps in dos_file
   real(dp) :: mu0        = 0.0_dp    !< chemical potential, bare G0
   real(dp) :: delta      = 0.1_dp    !< broadening i*delta (eV)
   real(dp) :: a_sr       = 1.0_dp    !< scale of Re Sigma (0 = DFT+U)
   real(dp) :: a_si       = 1.0_dp    !< scale of Im Sigma (0 = DFT+U)
   integer  :: copy_to(2)   = 0       !< (orbital, spin) replaced by ...
   integer  :: copy_from(2) = 0       !< ... this (orbital, spin); 0 = off

end module bee_variables
