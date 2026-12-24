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
   !> 'trion'   : two electrons and a hole (or as 'exciton' plus the term W)
   !> 'biexciton': two electrons and two holes
   !> 'dmft'    : Matsubara DMFT with the IPT impurity solver
   !> 'fxc'     : dynamical xc kernel f_xc(omega) from a DMFT self-energy
   !> 'density' : n, |grad n|, lap n (and n(r,r')) from the wavefunctions
   !> 'import'  : read the QE save directory: psi_file, dipole_file,
   !>             density_file, weights, energies (one run; default route)
   !> 'import_exciting': the same files from an exciting BSE run
   !> 'kmesh'   : K_POINTS card of the full k-point mesh (QE nscf without symmetry)
   !> 'psi'     : psi_file on the real-space grid from QE's pwfn.data
   !> 'dipole'  : dipole_file (interband dipole matrix) from QE's pwfn.data
   !> 'tddft'   : real-time density-matrix TDDFT (high harmonics)
   !> 'qed_tddft': tddft coupled to photon modes (QED-TDDFT)
   character(len=16) :: calculation = 'exciton'
   integer           :: verbosity   = 1       !< 0 quiet, 1 normal, 2 debug

   ! ============================================================ &system
   integer  :: nk     = 0           !< number of k-points (required)
   integer  :: ik_ref = 0           !< reference k-point: hole (and, for
                                    !< trions, the second electron); 0 = nk
   !> conduction-band DFT energies eps_c(k), one per line
   character(len=len_path) :: energy_file = 'energy'
   !> optional valence-band energies eps_v(k) (exciton: E(k) = eps_c - eps_v)
   character(len=len_path) :: energy_v_file = ' '
   character(len=8)        :: energy_unit = 'hartree'    !< 'hartree' or 'ev'
   character(len=len_path) :: weight_file = 'weight.dat' !< kx ky kz w(k)

   ! ============================================================ &kernel
   character(len=len_path) :: psi_file            = 'psi_grid.dat'
   character(len=len_path) :: density_file        = 'density.dat'
   character(len=len_path) :: density_nonloc_file = 'density_nonloc.dat'
   !> output prefix; blank = 'F_tr_kq_' (trion pairs) or 'F_kq_' (exciton)
   character(len=len_path) :: kernel_prefix       = ' '
   character(len=len_path) :: w_output_file       = 'W_kq.dat'
   character(len=len_path) :: g_output_file       = 'G_kp.dat'
   !> kernels = 'overlap': <u_nk|u_m,k+b> between neighbouring k-points
   character(len=len_path) :: overlap_output_file = 'overlaps.dat'
   !> space separated list of: local LDA GEA PW91 PBE corr LR Slater W G
   !> fxcG vbar poles LRC contact overlap
   character(len=256) :: kernels = 'LR'
   !> kernels 'fxcG' and 'vbar' (exciton pairs): f_xc(G,G') at q -> 0 and
   !> |q+G| of a Yambo run, converted by tools/fxc_to_bee.py; kernel 'poles':
   !> the pole section of a file written by tools/poles_to_bee.py
   character(len=len_path) :: fxcg_file = 'fxc_bee.bin'
   !> 'trion'  : B(r,k) = psi_{ic,k}(r) psi*_{iv,k_ref}(r)  (hole fixed)
   !> 'exciton': B(r,k) = psi_{ic,k}(r) psi*_{iv,k}(r)      (vertical)
   !> 'window' : B = psi_{l,k}(r) psi*_{m,k}(r) for all bands l, m of
   !>            iv-n_val+1 .. ic+n_cond-1 (the interaction of 'tddft')
   character(len=16) :: pair_type = 'trion'
   !> 'standard': textbook GEA/PW91/PBE/PW92 and PGG (Slater) kernels
   !> 'legacy'  : formulas of the original codes (old results)
   character(len=16) :: xc_form = 'standard'
   integer  :: n1 = 0, n2 = 0, n3 = 0  !< real-space grid along a1, a2, a3
   integer  :: nbnd_file = 0           !< bands stored per k in psi_file
   integer  :: iv = 0                  !< valence band index (hole)
   integer  :: ic = 0                  !< conduction band index (electron)
   !> number of valence bands (iv-n_val+1..iv) and conduction bands
   !> (ic..ic+n_cond-1) in the pair basis; 1, 1 = one pair per k-point
   integer  :: n_val = 1, n_cond = 1
   !> list of the pairs (k, v, c): written by 'kernel' ('pairs.dat' if
   !> blank); 'exciton'/'trion': blank = one pair per k-point with
   !> energy_file, else the pairs of this file with band_energy_file
   character(len=len_path) :: pair_file = ' '
   !> momentum of the exciton pairs, psi_{c,k+q} psi*_{v,k} (crystal
   !> coordinates; a difference of two k-points of the mesh). Not zero: the
   !> kernels LR (periodic or slab), vbar, contact and the local ones, with
   !> v(q+G) including G = 0; needs kpoints_file
   real(dp) :: q_pair(3) = 0.0_dp
   real(dp) :: a1(3) = 0.0_dp, a2(3) = 0.0_dp, a3(3) = 0.0_dp  !< bohr
   real(dp) :: n_min = 1.0e-12_dp      !< density below which f_xc = 0
   !> long-range kernel f(q) = -alpha_lr/q^2, i.e. -alpha_lr/(4 pi |r-r'|)
   real(dp) :: alpha_lr = 4.0_dp*pi
   !> Coulomb sum of the LR kernel, exciton and window pairs:
   !> 'periodic': the crystal, sum over all G /= 0 of 4 pi/G^2 (and the
   !>             q -> 0 term if lr_direction is set)
   !> 'slab'    : the same with the interaction cut off between the periodic
   !>             images of a layer (vacuum along a3); no q -> 0 term
   !> 'home'    : 1/|r - r'| inside one unit cell only (the original code;
   !>             depends on where the cell is cut). Trion pairs always use it
   character(len=8) :: coulomb_sum = 'periodic'
   !> direction of q -> 0 in the LR ('periodic') and LRC kernels: the
   !> polarisation of the light; 0 0 0 = LR without the q -> 0 term. This
   !> term, -alpha_lr/q^2 at G = 0, is strong: it needs the small alpha_lr
   !> of an LRC kernel (about 0.2 for Si), not the default 4 pi
   real(dp) :: lr_direction(3) = 0.0_dp
   !> plane waves |G|^2 < g_cutoff (Ry) in the factored kernels LR and contact
   real(dp) :: g_cutoff = 10.0_dp
   !> 'home' only: nearest periodic image of r' ...
   logical  :: minimum_image = .false.
   !> ... or the sum over images R = n1 a1 + n2 a2 + n3 a3, |ni| <= shells(i)
   integer  :: image_shells(3) = 0
   !> 'file': read density_file (and density_nonloc_file for Slater)
   !> 'psi' : compute them from psi_file (bands 1..n_occ)
   character(len=8) :: density_source = 'file'
   integer  :: n_occ = 0               !< occupied bands in psi_file
   logical  :: write_nonloc = .false.  !< 'density' run: also n(r,r')
   integer  :: g_bands(2) = 0          !< band window of the G kernel
   ! calculation = 'psi' (also uses psi_file, n1, n2, n3, nbnd_file) and
   ! calculation = 'dipole' (also uses nbnd_file, dipole_file, dipole_kind)
   !> formatted wavefunction file written by pw.x -pw2casino
   character(len=len_path) :: pwfn_file = 'pwfn.data'
   !> 'bloch'   : psi_nk(r) = Omega^(-1/2) sum_G c_nk(G) exp(i(k+G).r)
   !> 'periodic': u_nk(r)   = Omega^(-1/2) sum_G c_nk(G) exp(iG.r)
   !> 'legacy'  : Omega^(-1/2) sum_G c_nk(G) exp(-iG.r) = u_nk(-r)
   !>             (the convention of the original wf_spin.f90)
   character(len=16) :: psi_phase = 'bloch'
   integer  :: n_g_max = 0             !< G-vectors used; 0 = all
                                       !< (wf_spin.f90 used 2000)
   integer  :: psi_spin = 1            !< spin channel of a spin-polarised run
   logical  :: psi_normalize = .false. !< rescale to dV sum_r |psi|^2 = 1
   real(dp) :: dipole_tol = 1.0e-3_dp  !< eV; pairs closer in energy get
                                       !< no position dipole ('dipole' run)
   ! calculation = 'import' reads the QE save directory and also uses
   ! psi_file, n1, n2, n3 (all 0 = FFT grid of QE), nbnd_file (0 = all),
   ! psi_phase, n_g_max, psi_spin, psi_normalize, dipole_file, dipole_kind,
   ! dipole_tol, n_occ (0 = nelec/2), iv, ic, weight_file, energy_file,
   ! energy_v_file; calculation = 'kmesh' uses k_mesh and k_shift.
   character(len=len_path) :: qe_save_dir = ' '   !< outdir/prefix.save
   ! calculation = 'import_exciting' (module bee_exciting) uses the keywords of
   ! 'import' above, except n1, n2, n3 (taken from exciting_file), k_mesh,
   ! k_shift, n_g_max, psi_spin and n_occ (taken from the occupations)
   character(len=len_path) :: exciting_dir = '.'  !< directory of the exciting run
   !> HDF5 file with the states (h5fname, in exciting_dir), written by the task
   !> fastBSE_groundstate_properties; ' ' = no wavefunctions and no density
   character(len=len_path) :: exciting_file = ' '
   !> full k-point mesh; 0 0 0 = the Monkhorst-Pack mesh of the QE run
   integer  :: k_mesh(3)  = 0
   integer  :: k_shift(3) = 0          !< 0 or 1, as in QE K_POINTS automatic
   logical  :: write_psi     = .true.  !< 'import': psi_file
   logical  :: write_dipole  = .true.  !< 'import': dipole_file
   !> 'import': the velocity matrix of all bands (needed by tddft for the
   !> current of the electrons moving within the bands)
   logical  :: write_velocity = .true.
   character(len=len_path) :: velocity_output_file = 'velocity_matrix.dat'
   !> 'import': add the non-local pseudopotential to dipoles and velocities,
   !> v = p + i[V_nl, r] (norm-conserving UPF files of the save directory)
   logical  :: dipole_nonlocal = .true.
   logical  :: write_density = .true.  !< 'import': density_file
   !> psi_file format: 'text' ("(re,im)" lines) or 'binary' (stream file,
   !> about 4 times smaller and much faster; read by every later step)
   character(len=8) :: psi_format = 'text'
   character(len=len_path) :: kpoints_file = 'kpoints.dat'
   !> kernel files: 'text' (lines "i j (re,im)"), 'binary' (stream file),
   !> 'auto' (text up to 3000 pairs, else binary; 'factored' for window
   !> pairs) or 'factored' (fxcG, vbar, LR, LRC and contact as y^H M y, a much
   !> smaller file for the iterative solver and for tddft; the other kernels
   !> as 'auto'). The exciton, trion and tddft runs recognise the format
   character(len=8) :: kernel_format = 'auto'

   ! ============================================================ &casida
   character(len=len_path) :: kernel_file = 'F_tr_kq_LR.dat' !< e-h kernel
   character(len=len_path) :: corr_file   = ' '              !< optional
   !> exciton: pole couplings of a frequency-dependent f_xc (written by the
   !> kernel run with kernels = '... poles'): extended Casida matrix
   character(len=len_path) :: pole_file   = ' '
   character(len=len_path) :: w_file      = 'W_kq.dat'       !< trions only
   real(dp) :: kernel_scale   = 1.0_dp   !< extra factor on the e-h kernel
   real(dp) :: epsilon        = 1.0_dp   !< screening of the e-h kernel
   real(dp) :: x_corr         = 0.0_dp   !< weight of the correlation kernel
   real(dp) :: epsilon_ee     = 1.0_dp   !< screening of W (trions)
   !> trion: 'three_particle' (two electrons and a hole on the k mesh, see
   !> bee_trion; uses psi_file, kpoints_file, the grid, bands, coulomb_sum and
   !> g_cutoff of &kernel) or 'fixed_hole' (the original model: hole and second
   !> electron stay in k_ref; kernel_file and w_file of the kernel run)
   character(len=16) :: trion_model = 'three_particle'
   !> three_particle: 'direct' = screened electron-hole attraction W, the
   !> interaction that a nanoquanta f_xc stands for; 'LR' = the TDDFT kernel LR
   character(len=8)  :: eh_kernel   = 'direct'
   character(len=8)  :: trion_spin  = 'both'   !< spins of the electrons
                                               !< 'singlet', 'triplet', 'both'
   integer  :: ik_trion = 0                    !< total momentum (0 = ik_ref)
   !> bohr, layers: W = v/[epsilon_ee (1 + r0 q)]; r0 = 2 pi x the 2D
   !> polarisability = (eps_xx(0) - 1) |a3|/2 of the supercell
   real(dp) :: screening_length = 0.0_dp
   !> biexciton (two electrons and two holes on the k mesh, see bee_biexciton;
   !> files, grid, bands, eh_kernel and screening as for three_particle trions):
   !> spins of the two electrons and of the two holes
   character(len=8) :: electron_spin = 'singlet'   !< 'singlet','triplet','both'
   character(len=8) :: hole_spin     = 'singlet'
   real(dp) :: q_biexciton(3) = 0.0_dp !< total momentum (crystal coordinates)
   !> fewer states: only k-points within k_radius (bohr^-1) of one of the
   !> n_center points k_center (crystal coordinates; e.g. the valleys K and K'),
   !> and only energies within e_window (eV) of the band edges; 0 = all
   real(dp) :: k_radius = 0.0_dp
   integer  :: n_center = 1
   real(dp) :: k_center(3,12) = 0.0_dp
   real(dp) :: e_window = 0.0_dp
   real(dp) :: ee_spin_factor = 0.5_dp   !< fixed_hole: only opposite-spin electron
   real(dp) :: exciton_energy = 0.0_dp   !< eV, trions: E(k) = eps_c + E_exc
   !> 'auto'     : 'symmetric' if the kernel is Hermitian, else 'general'
   !> 'symmetric': sqrt(w) K sqrt(w), Hermitian solver (ZHEEV)
   !> 'general'  : K(i,j) w(j), non-Hermitian solver (ZGEEV)
   !> 'legacy'   : K(i,j) w(j) given to ZHEEV (original BEE; only the
   !>              upper triangle is used, which is not the same problem)
   character(len=16) :: weighting = 'auto'
   real(dp) :: herm_tol = 1.0e-8_dp      !< relative test of K = K^H
   !> exciton: .false. = full Casida equation with de-excitations (static
   !> density kernels, no pole_file)
   logical  :: tamm_dancoff  = .true.
   logical  :: write_vectors = .true.
   !> 'lapack' (all states, one process), 'scalapack' (all states, parallel;
   !> make SCALAPACK=yes), 'iterative' (the n_states lowest states and
   !> epsilon, parallel) or 'auto' (lapack up to 3000 pairs)
   character(len=16) :: solver = 'auto'
   integer  :: n_states      = 20          !< lowest states computed ('iterative')
                                           !< and written to 'vectors'
   real(dp) :: solver_tol    = 1.0e-5_dp   !< eV, residual |H x - E x|
   integer  :: max_iter_eig  = 200         !< iterations for the lowest states
   real(dp) :: epsilon_tol   = 1.0e-3_dp   !< change of Im epsilon / its maximum
   integer  :: max_lanczos   = 10000       !< Lanczos steps for epsilon
   logical  :: spectra       = .false.   !< absorption_0 / emission_0
   !> 'weighted': sum_k w(k) |X(k)|^2          (BEE definition)
   !> 'coherent': |sum_k sqrt(w(k)) X(k)|^2 / sum_k w(k)  (constant dipole)
   !> 'none'    : 1 for every state (density of excitations)
   !> 'legacy'  : row of the eigenvector matrix (original code)
   character(len=16) :: oscillator = 'weighted'
   !> 'lorentzian': (delta/pi) / ((w - E)^2 + delta^2), delta = broadening
   !> 'legacy'    : 1 / ((w - E)^2 + gamma2)
   character(len=16) :: lineshape = 'lorentzian'
   real(dp) :: broadening     = 0.1_dp   !< eV
   real(dp) :: omega_min      = 0.0_dp   !< eV
   real(dp) :: omega_step     = 0.02_dp  !< eV
   integer  :: n_omega        = 1001
   real(dp) :: gamma2         = 0.01_dp  !< eV^2, legacy lineshape
   real(dp) :: temperature_em = 0.01_dp  !< eV, emission (Boltzmann factor)
   !> 'exciton' with pair_file: dielectric function epsilon_0 (and the
   !> independent-particle epsilon_ip_0) from dipole_file (position, bohr)
   !> and band_energy_file; scissor (see &tddft) also shifts the pairs
   logical  :: write_epsilon = .false.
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
   !> 'full'    : sum over all w' of G(W + w') G(w')  (Eq. 10 of the paper)
   !> 'positive': only w' >= 0 (original fxc.f90)
   character(len=16) :: bubble_range = 'full'
   logical  :: write_orbital = .false. !< also f_xc of every orbital

   ! ============================================================= &tddft
   !> band energies (eV): one line per k-point ('table', the file
   !> band_energies.dat written by the 'psi' and 'dipole' runs) or the
   !> pw.x output layout ('qe': blocks introduced by a line with 'bands')
   character(len=len_path) :: band_energy_file = 'band_energies.dat'
   character(len=8)        :: energy_format    = 'table'
   integer  :: nbnd_total = 0         !< bands per k in energy/dipole files
   integer  :: band_min   = 0         !< first band of the window
   integer  :: band_max   = 0         !< last band of the window
   ! n_occ (see &kernel): bands 1..n_occ are occupied at t = 0
   !> dipole matrix D_lm(k), written by calculation = 'dipole'
   character(len=len_path) :: dipole_file   = 'dipole_matrix.dat'
   !> unit of dipole_file: 'bohr' (atomic units: position in bohr, nabla
   !> and momentum in 1/bohr) or 'angstrom' (A and 1/A)
   character(len=8)  :: dipole_unit = 'bohr'
   !> 'blocks': for k, j1, j2 = 1..nbnd_total three lines Dx, Dy, Dz
   !>           (written by calculation = 'dipole'; alias 'legacy')
   !> 'list'  : lines "ik j1 j2 Dx Dy Dz" (only the pairs present)
   character(len=8)  :: dipole_format = 'blocks'
   !> 'length'  : H = E(t) . D, D Hermitian (PRB 106, 235124)
   !> 'velocity': H = -i (hbar^2/m) A(t) . D, D = <l|grad|m>
   !>             (the A.p/m term of minimal coupling; A = -int E dt)
   !> 'legacy'  : i A(t) . D with D(c,v) = conj(D(v,c)) and the file
   !>             values as they are (original code)
   character(len=16) :: gauge = 'length'
   !> 'position': dipole/Berry-connection matrix (Hermitian), length gauge
   !> 'nabla'   : <l|grad|m> (anti-Hermitian), velocity gauge
   !> 'momentum': p = -i grad (Hermitian), velocity gauge (D = i p)
   !> ('dipole' run: what to write; also 'legacy', the original formula)
   character(len=16) :: dipole_kind = 'position'
   !> 'offdiag': every l /= m pair of the window; 'all': also l = m;
   !> 'vc': only valence-conduction pairs
   character(len=16) :: dipole_elements = 'offdiag'
   !> velocities for the current: velocity_matrix.dat of the import run (all
   !> elements, 1/bohr), or lines "ik band vx vy vz" (diagonal, eV A)
   character(len=len_path) :: velocity_file = ' '
   !> overlaps.dat of the kernel run (kernels = 'overlap'): the electrons
   !> also move within the bands (length gauge); ' ' = they do not
   character(len=len_path) :: overlap_file  = ' '
   !> eV: neighbouring bands closer than this at any k-point form a group,
   !> within which the overlaps replace the dipole matrix (overlap_file)
   real(dp) :: group_tol = 0.05_dp
   !> bohr^3, for tddft_epsilon.dat; 0 = from overlap_file or pair_file
   real(dp) :: cell_volume = 0.0_dp
   real(dp) :: coupling = 1.0_dp      !< extra factor on the field term
   !> eV, added to every conduction band (bands n_occ+1..band_max); it
   !> opens the gap by this amount (negative values close it)
   real(dp) :: scissor  = 0.0_dp
   real(dp) :: t2       = 3.291_dp    !< fs, dephasing of v-c coherences
   real(dp) :: t2_intra = 0.0_dp      !< fs, of v-v and c-c ones; 0 = t2
   real(dp) :: t1       = 0.0_dp      !< fs, decay of the occupations; 0 = off
   character(len=len_path) :: t2_file = ' ' !< lines "l m T2(fs)" for single pairs
   real(dp) :: t_max    = 131.64_dp   !< fs
   integer  :: n_time   = 65536       !< time steps
   character(len=8) :: propagator = 'rk4'  !< 'rk4' or 'heun'
   real(dp) :: e_max    = 0.1_dp      !< peak field (V/A)
   real(dp) :: omega0   = 0.39_dp     !< eV, carrier photon energy
   character(len=8) :: envelope = 'cos2'   !< 'cos2', 'gaussian', 'sech2'
   real(dp) :: tau      = 6.930_dp    !< fs, envelope width
   real(dp) :: t_center = 65.82_dp    !< fs, envelope centre
   real(dp) :: pol_e1(3) = [0.0_dp, 1.0_dp, 0.0_dp] !< E || cos(phi) e1 ...
   real(dp) :: pol_e2(3) = [0.0_dp, 0.0_dp, 1.0_dp] !< ... + sin(phi) e2
   real(dp) :: phi_min = 0.0_dp, phi_max = 90.0_dp   !< degrees
   integer  :: n_phi   = 1
   !> interaction B: 'none'; 'kernel': the kernels of the exciton run, given
   !> by the keywords of &casida (kernel_file, corr_file, x_corr, kernel_scale,
   !> epsilon, pair_file, pole_file); 'adiabatic' or 'memory': f_xc times the
   !> contact integrals of g_file (kernels = 'contact' with pair_type =
   !> 'window' and its pair_file, or the text file of kernels = 'G')
   character(len=16) :: fxc_mode = 'none'
   !> 'tda' (pairs of pair_type 'exciton'), 'full' (pairs of 'window':
   !> excitations and de-excitations coupled) or 'auto' (by the pairs)
   character(len=8)  :: kernel_coupling = 'auto'
   character(len=len_path) :: g_file = 'G_kp.dat'
   character(len=len_path) :: fxc_file = ' '     !< f_xc(omega) (fxc run)
   real(dp) :: fxc_static = 0.0_dp    !< f_xc(omega=0) if fxc_file is blank
   real(dp) :: fxc_shift  = 0.0_dp    !< added to f_xc(0) (old code: -U_eff)
   integer  :: n_memory   = 0         !< memory steps ('memory')
   !> 'trace'   : J_inter = dP/dt, P = sum_k w Tr'[rho D] (length gauge)
   !> 'velocity': J_inter = sum_k w Tr'[rho v] (default with overlap_file;
   !>             always in the velocity gauge)
   !> 'real_part': J_inter = dP/dt, P = sum_k w sum_{l/=m} 2 Re(D_lm rho_lm)
   character(len=16) :: current = ' '      !< ' ' = 'trace' or 'velocity'
   character(len=8)  :: fft_window = 'none' !< 'none' or 'hann'
   integer  :: n_harmonics  = 15
   integer  :: output_every = 16      !< time stride of tddft_time.dat

   ! =============================================================== &qed
   ! calculation = 'qed_tddft': the &tddft run (length gauge) coupled to
   ! n_modes photon modes q_a with polarisation e (the pulse polarisation)
   !   q_a'' + w_a^2 q_a = photon_classical w_a lambda P(t)
   !                       - photon_quantum sum_b int N_ab(t - t') q_b(t')
   !   P(t) = sum_k w(k) Tr[(rho_k - rho_k(0)) e.D_k],
   !   E_ph(t) = -sum_a w_a lambda q_a  (added to E(t) if photon_feedback)
   integer  :: n_modes = 1
   !> mode energies (eV): centres of n_modes equal intervals of
   !> [omega_mode_min, omega_mode_max]
   real(dp) :: omega_mode_min = 0.3_dp, omega_mode_max = 1.5_dp
   !> coupling lambda (eV^(1/2)/A), lambda = sqrt(4 pi 14.3996 / V_mode)
   !> for a mode volume V_mode in A^3
   real(dp) :: photon_lambda = 0.1_dp
   real(dp) :: photon_classical = 1.0_dp  !< factor on w lambda P
   real(dp) :: photon_quantum   = 1.0_dp  !< factor on the N term
   !> N_ab(t) = -2 w_a w_b lambda^2 exp(-t/t2) S(t),
   !> S(t) = sum_k w(k) sum_{v,c} |e.D_vc(k)|^2 sin((e_c - e_v) t):
   !> 'adiabatic': N_ab(t) -> delta(t) int N_ab dt (instantaneous)
   !> 'memory'   : the full time convolution
   !> 'none'     : no N term
   character(len=16) :: photon_memory = 'adiabatic'
   logical  :: photon_feedback = .true.   !< E_ph acts on the electrons

end module bee_variables
