# BEE: Binding Energies and Excitations

BEE computes **exciton, trion and biexciton binding energies** (static properties) and
**dynamical response** (DMFT self-energies, frequency-dependent
exchange-correlation kernels and real-time TDDFT for high-harmonic
generation) of solids. Its inputs come from a **Quantum ESPRESSO**
plane-wave calculation.

BEE is developed by Talat S. Rahman research group at the University of Central
Florida (UCF) and is distributed under the GNU General Public License v3.0
(see `LICENSE`).

---

## What BEE can do

One executable, `bee.x`. The `calculation` keyword selects the task:

| `calculation` | Type     | What it does |
|---------------|----------|--------------|
| `import`      | QE data  | Reads the QE save directory (`outdir/prefix.save`) in one run and writes everything later steps need: wavefunctions psi_nk(r) on the grid (exact), dipole matrix, density, k-point weights, band energies. The QE run may use symmetry: BEE unfolds the irreducible k-points to the full uniform mesh (checked on the atoms and the QE weights). **Default route.** |
| `kmesh`       | QE data  | Writes the `K_POINTS crystal` card of the full k-point mesh, for a QE nscf run without symmetry (optional). |
| `psi`         | QE data  | Older route: real-space wavefunctions from `pw.x -pw2casino` (`prefix.pwfn.data`), plus band energies and k-points. |
| `dipole`      | QE data  | Older route: interband dipole matrix D_nm(k) (position, momentum or gradient form) from the same pw2casino file. |
| `density`     | static   | Ground-state density n(r), \|grad n\|, lap n and the two-point density \|gamma(r,r')\|^2 on the real-space grid, from the occupied QE wavefunctions. |
| `kernel`      | static   | Electron-hole kernel matrices F(p,q) from the QE wavefunctions: `local`, `LDA`, `GEA`, `PW91`, `PBE` (exchange), `corr` (PW92 correlation), long-range `LR` (f = -alpha/q^2, summed over the crystal, over a layer or over one cell: `coulomb_sum`) and its G = 0 part `LRC`, `Slater` (PGG exchange), the trion electron-electron term `W`, the contact integrals `contact` (or `G` as text) for f_xc(t) in `tddft`, the overlaps between neighbouring k-points `overlap`, and for exciton pairs the plane-wave kernels `fxcG` (f_xc(G,G') of a Yambo run, converted with `tools/fxc_to_bee.py`), `vbar` (exchange 4 pi/\|q+G\|^2, G /= 0, with that run's Coulomb cutoff) and `poles` (the pole couplings of a frequency-dependent f_xc(omega) = f_bg + sum_n u_n u_n^H/(omega - wbar_n) from a Yambo BSE run, converted with `tools/poles_to_bee.py`). Pairs are fixed-hole (`trion`), vertical (`exciton`) or all pairs of a band window (`window`, for `tddft`), one band pair per k-point or several valence and conduction bands (`n_val`, `n_cond`). |
| `exciton`     | static   | Two-particle (Casida, Tamm-Dancoff) eigenproblem on the k-mesh with exact treatment of the k-point weights. Exciton energies, eigenvectors, the dielectric function epsilon(omega) from the dipoles (with and without the kernel), model absorption and emission spectra. With `pole_file`, a frequency-dependent f_xc in pole form through an extended Casida matrix (one extra row per pole). |
| `trion`       | static   | Trion binding energies: two electrons and one hole on the full k-mesh with the screened Coulomb interaction (or the kernel `LR`) between all three, for a chosen total momentum and spin state, and the exciton energies of every momentum q. `trion_model = 'fixed_hole'` is the original model: like `exciton`, plus the repulsion `W` with a second electron, hole and second electron fixed at `ik_ref`. |
| `biexciton`   | static   | Biexciton binding energies: two electrons and two holes on the full k-mesh with the same interactions as `trion` between all four (two repulsions, four attractions), for a chosen total momentum and chosen spins of the electrons and holes, and the exciton energies of every momentum q. |
| `dmft`        | dynamics | Single-site DMFT on the Matsubara axis with the IPT impurity solver, for one correlated site of a supercell (DOS from QE). |
| `fxc`         | dynamics | Frequency-dependent xc kernel f_xc(omega) = 1/chi0 - 1/chi from a real-frequency self-energy, in the up-up, down-down, spin-flip and charge channels, for any number of orbitals. |
| `tddft`       | dynamics | Real-time propagation of the band density matrix in a laser pulse (length or velocity gauge) with the interaction of the static runs (LR, Slater, local, fxcG, vbar, f_xc poles) or an f_xc(t) from DMFT, motion of the electrons within the bands, separate dephasing times and decay of the occupations; currents, high-harmonic spectra versus polarisation angle, and epsilon(omega) after a weak pulse. |
| `qed_tddft`   | dynamics | `tddft` coupled to cavity photon modes (QED-TDDFT): classical (Maxwell) source term, photon memory kernel from the band structure, photon field acting back on the electrons; photon number and energy versus time. |

## Workflow

Each step is one run of `bee.x` with its own input file; every step reads
files written by the steps before it.

    QE: pw.x scf -> pw.x nscf (uniform k-mesh, with or without symmetry) [+ projwfc.x]
      -> import
      -> kernel -> exciton
      -> trion | biexciton
      -> dmft -> (analytic continuation) -> fxc
      -> tddft | qed_tddft

1. **Quantum ESPRESSO.** Run `pw.x` (scf, then nscf with the bands you
   need) on a uniform k-point mesh (`K_POINTS automatic`). Symmetry can
   stay on: `import` rebuilds the states on the full mesh from the
   irreducible k-points. A run with `nosym = .true.` and `noinv = .true.`
   (all mesh points, equal weights) is read as it is.
   QE built with or without HDF5 both work (HDF5 needs `make HDF5=yes`).
   For DMFT, also run `projwfc.x` (projected DOS).
2. **`import`** reads `outdir/prefix.save` once and writes `psi_file`
   (wavefunctions on the grid; `psi_format = 'binary'` for large systems),
   `dipole_matrix.dat`, `density.dat`, `weight.dat`, `kpoints.dat`,
   `band_energies.dat` and, with `ic`, the conduction-band `energy`
   file. It prints `nk`, `a1`, `a2`, `a3`, `n1`, `n2`, `n3` for the inputs
   of the next steps. `write_psi`, `write_dipole`, `write_density` switch
   parts off.

After step 2 everything that comes from QE is in place. The older route,
`pw.x -pw2casino` (with `blip_convert = .false.` in `outdir/pw2casino.dat`,
otherwise QE writes the binary blip file `bwfn.data.b1`) followed by the
separate runs `psi`, `dipole` and `density`, is still available.

Static properties:

5. **`kernel`** writes the kernel matrices `F_tr_kq_<name>.dat` or
   `F_kq_<name>.dat` (needed by `exciton`), `W_kq.dat`
   (needed by the fixed-hole `trion`) and, for `tddft`, `F_win_<name>.dat`
   (`pair_type = 'window'`) and `overlaps.dat` (`kernels = 'overlap'`).
   `LR` sums the Coulomb interaction over the crystal; for a layer set
   `coulomb_sum = 'slab'` (vacuum along a3).
   `q_pair = q1, q2, q3` (crystal coordinates, a difference of two mesh
   points) builds the kernel for excitons of momentum q: hole at k, electron
   at k + q. Kernels `LR`, `vbar`, `contact` and the local ones; the exciton
   run needs no further change.
6. **`exciton`** (and the fixed-hole `trion`) solves the Casida equation with the kernel
   files, the energies (`energy_file`, e.g. one column of
   `band_energies.dat` with `energy_unit = 'ev'`) and the weights. With
   several bands (`n_val`, `n_cond` in the kernel run) set
   `pair_file = 'pairs.dat'`: the pairs and their energies then come from
   `pairs.dat` and `band_energies.dat`, and `write_epsilon = .true.`
   (exciton) writes epsilon(omega) from `dipole_matrix.dat`. Choose band
   windows that do not cut a group of degenerate states at any k-point.
   A frequency-dependent f_xc in pole form: `tools/poles_to_bee.py` takes
   the BSE dump of a yambo-fxc run (`YAMBO_CHI_PROTO_DUMP`), its
   `fxc_export.py` .npz and `import.out`, and writes f_bg (the static
   background at the lowest bright state) with the poles; the kernel run
   with `kernels = 'fxcG poles'` and `fxcg_file` set to that file writes
   `F_kq_fxcG.dat` (f_bg) and `F_kq_poles.dat`, and the exciton run reads
   the second with `pole_file`. That file holds only the G of f_bg: take
   `vbar` (`corr_file`) from a kernel run with the `fxc_to_bee.py` file of
   the same Yambo run (all G). Each pole adds one state to `Eq0`.
   Many pairs (dense k-meshes, 5 x 5 bands): run both steps with
   `mpirun -np N`. Above 3000 pairs the kernel files are binary and the
   exciton and trion runs use `solver = 'iterative'` (the `n_states`
   lowest states and epsilon of all states). For `fxcG` and `vbar` add
   `kernel_format = 'factored'`: the kernel is then never stored as a
   matrix. `solver = 'scalapack'` (`make SCALAPACK=yes`) gives all states.
   See "Large runs" in `INSTALL.md`.
   `tamm_dancoff = .false.` (exciton, static density kernels) solves the
   full Casida equation with de-excitations.
   **`trion`** needs only the files of `import`: the grid, the bands
   (`iv`, `ic`, `n_val`, `n_cond`), `coulomb_sum` and `g_cutoff` in
   `&kernel`, and in `&casida` the interaction
   W = v/[`epsilon_ee` (1 + `screening_length` q)], the total momentum
   `ik_trion` and `trion_spin` (`examples/trion_mesh/bee.in`). Memory grows
   as nk^3 (3 GB for 576 k-points and one band pair, all ranks together).
   **`biexciton`** reads the same files and the same keywords; the total
   momentum is `q_biexciton` (crystal coordinates, default 0), the spins are
   `electron_spin` and `hole_spin` (`examples/biexciton/bee.in`). For dense
   meshes keep only the k-points within `k_radius` of the valleys `k_center`,
   and set `n_states = 1`. The binding energy needs a dense mesh: compare two
   meshes and two radii.
   **W from Yambo** (`HDF5=yes`): with `yambo_save` (the `SAVE` folder) and
   `yambo_w_dir` (the folder of `ndb.em1s`) in `&kernel`, both use the static
   W(q,G,G') of a Yambo run instead of the model above; `epsilon_ee` and
   `screening_length` are then ignored. Yambo's k mesh must be the k mesh of
   the BEE run, from the same QE run. For a layer give also `yambo_bse_dir`,
   the folder of a BSE run with `rim_w` (`ndb.RIM_W`: W averaged around q = 0);
   without it the binding is much too large. `w_ng` limits the number of G
   vectors. `eh_kernel = 'direct'` takes this W for the attraction and the
   repulsion, `eh_kernel = 'LR'` only for the repulsion.

Dynamics:

7. **`dmft`** gives the self-energy on the Matsubara axis from the
   projected DOS. Its analytic continuation to real frequencies (`sigma_file`)
   is done outside BEE.
8. **`fxc`** turns the real-frequency self-energy into f_xc(omega)
   (`fxc_tot`, ...). It therefore comes after `dmft`.
9. **`tddft`** propagates the density matrix in the pulse with
   `band_energies.dat` and `dipole_matrix.dat`. Options:
   * `fxc_mode = 'kernel'`: the electron-hole interaction of the exciton
     run, given by the same `&casida` keywords (`kernel_file`, `epsilon`,
     `corr_file`, `x_corr`, `pole_file`, `pair_file`). With exciton pairs it
     is the Tamm-Dancoff form; with `pair_type = 'window'` pairs of the same
     bands excitations and de-excitations are coupled.
   * `overlap_file = 'overlaps.dat'` with `velocity_file =
     'velocity_matrix.dat'` (written by `import`): the electrons also move
     within the bands (strong fields, high harmonics). Needs a dense k-mesh
     and a window `band_min`..`band_max` that does not cut crossing bands:
     the `overlap` run lists the smallest singular value of every window
     (above 0.5: usable). Write the overlaps for more bands than you need
     (`n_val`, `n_cond`) and choose the window from this list.
   * `t2`, `t2_intra`, `t2_file`: dephasing times; `t1`: decay of the
     occupations.
   * `fxc_mode = 'adiabatic'` or `'memory'`: f_xc of step 8 times the
     contact integrals (`g_file`, `kernels = 'contact'` with `pair_type =
     'window'`).
   After a weak and short pulse `tddft_epsilon.dat` is the dielectric
   function, to compare with `epsilon_0` of the exciton run.
10. **`qed_tddft`** is step 9 plus the photon modes (`&qed`).

## Quantum ESPRESSO interface and plane-wave basis

The formalism in BEE is derived for a **plane-wave basis** with Bloch states
psi_nk(r) in a periodic cell. Matrix elements are evaluated as sums over a
uniform real-space grid of the unit cell (n1 x n2 x n3 points, volume per
point dV = Omega/(n1 n2 n3)). The singular r = r' term of 1/|r-r'| is replaced
by its integral over a sphere of volume dV. Codes that use localized basis
sets (Gaussian or numerical orbitals) are not supported at present.

All reading of QE-derived data lives in `src/bee_qe.f90` (and, for TDDFT,
in `src/bee_tddft.f90`).

| File (input keyword) | Content | Origin |
|----------------------|---------|--------|
| `energy_file`  | DFT conduction-band energies eps_c(k), one per k-point (Hartree or eV) | extracted from the QE data directory (`pw.x`) |
| `energy_v_file` (optional) | valence-band energies eps_v(k) | extracted from the QE data directory |
| `qe_save_dir`  | QE save directory: `data-file-schema.xml` (cell, k-points, weights, energies) and `wfcN.hdf5` or `wfcN.dat` (plane-wave coefficients) | `pw.x` (`outdir/prefix.save`) |
| `weight_file`  | `kx ky kz w(k)` (2 pi/alat; weights sum to 2, spin) | written by `import` (or copied from the QE output) |
| `pwfn_file`    | plane-wave coefficients, G-vectors, k-points, eigenvalues (`prefix.pwfn.data`) | older route: `pw.x -pw2casino` with `blip_convert = .false.` |
| `psi_file`     | psi_nk(r) on the real-space grid, loops k, band, i1, i2, i3 (default `psi_grid.dat`; text or binary) | **reconstructed** by BEE (`import`, or `psi` from `pwfn_file`) |
| `density_file`, `density_nonloc_file` | n, \|grad n\|, lap n; \|gamma(r,r')\|^2 | computed by BEE (`calculation = 'density'`) |
| `band_energy_file` (tddft) | all band energies (eV), one line per k-point (default `band_energies.dat`) or `pw.x` output blocks | written by BEE (`psi`, `dipole`) or QE output |
| `dipole_file` (tddft) | dipole matrix D_lm(k) for all band pairs and k-points, atomic units (default `dipole_matrix.dat`) | **computed** by BEE (`import`, or `dipole` from `pwfn_file`) |
| `velocity_file` (tddft) | velocity matrix v_lm(k) of all bands (1/bohr), or lines `ik band vx vy vz` | written by BEE (`import`, `velocity_matrix.dat`) |
| UPF files in `qe_save_dir` | non-local projectors for dipoles and velocities (norm-conserving; fully relativistic UPF version 2 files are averaged over j as in `pw.x`) | copied there by `pw.x` |
| `dos_file` (dmft, fxc) | orbital- and spin-projected DOS | QE `projwfc.x` |
| `sigma_file` (fxc) | real-frequency self-energy | DMFT + analytic continuation |

## Quick start

    module load intel/2024.2 impi/2021.15
    make                       # builds bin/bee.x with mpiifx and MKL
    make check                 # regression tests (trion binding energies)
    cd examples/trion
    mpirun -np 4 ../../bin/bee.x bee.in > bee.out

Full build instructions, including GNU compilers, are in [INSTALL.md](INSTALL.md).

## Input file

The input is plain text made of Fortran namelists. Only the groups needed by
the chosen `calculation` have to be present. Lines starting with `!` are
comments. Example (`examples/trion/bee.in`):

    &control
      calculation = 'trion'
    /
    &system
      nk = 217, ik_ref = 217
      energy_file = 'energy', energy_unit = 'hartree'
      weight_file = 'weight.dat'
    /
    &casida
      kernel_file = 'F_tr_kq_LR.dat', epsilon = 0.449
      w_file = 'W_kq.dat', epsilon_ee = 0.2, ee_spin_factor = 0.5
      trion_model = 'fixed_hole'
    /

| Group      | Used by                    | Main keywords |
|------------|----------------------------|---------------|
| `&control` | all                        | `calculation`, `verbosity` |
| `&system`  | density, kernel, exciton, trion, biexciton, tddft, qed_tddft | `nk`, `ik_ref`, `energy_file`, `energy_v_file`, `energy_unit`, `weight_file` |
| `&kernel`  | import, kmesh, psi, dipole, density, kernel, trion, biexciton | `qe_save_dir`, `k_mesh`, `k_shift`, `write_psi`, `write_dipole`, `write_velocity`, `velocity_output_file`, `dipole_nonlocal`, `write_density`, `psi_format`, `psi_file`, `kernels`, `pair_type`, `xc_form`, `n1 n2 n3`, `nbnd_file`, `iv`, `ic`, `n_val`, `n_cond`, `pair_file`, `a1 a2 a3` (bohr), `alpha_lr`, `coulomb_sum`, `lr_direction`, `g_cutoff`, `q_pair`, `overlap_output_file`, `minimum_image`, `image_shells`, `density_source`, `n_occ`, `write_nonloc`, `g_bands`, `pwfn_file`, `psi_phase`, `n_g_max`, `psi_spin`, `psi_normalize`, `dipole_file`, `dipole_kind`, `dipole_tol`, `fxcg_file`, `kernel_format`, `yambo_save`, `yambo_w_dir`, `yambo_bse_dir`, `w_ng` |
| `&casida`  | exciton, trion and biexciton (with `&kernel`) | `kernel_file`, `kernel_scale`, `epsilon`, `corr_file`, `x_corr`, `w_file`, `epsilon_ee`, `ee_spin_factor`, `exciton_energy`, `weighting`, `pair_file`, `band_energy_file`, `pole_file`, `scissor`, `write_epsilon`, `dipole_file`, `write_vectors`, `spectra`, `oscillator`, `lineshape`, `broadening`, `omega_*`, `solver`, `n_states`, `solver_tol`, `max_iter_eig`, `epsilon_tol`, `max_lanczos`, `tamm_dancoff`, `trion_model`, `eh_kernel`, `trion_spin`, `ik_trion`, `screening_length`, `electron_spin`, `hole_spin`, `q_biexciton`, `k_radius`, `n_center`, `k_center`, `e_window` |
| `&dmft`    | dmft                       | `dos_file`, `n_site`, `n_orb`, `n_eps`, `d_eps`, `dos_column_map`, `imp_site`, `n_corr`, `temperature`, `n_matsubara`, `u_start`, `u_step`, `n_u`, `j_over_u`, `mix`, `tol_sigma`, `update_mu`, `n_electrons` |
| `&fxc`     | fxc                        | `dos_file`, `n_orb`, `n_eps`, `skip_cols`, `sigma_file`, `n_w`, `mu`, `mu0`, `delta`, `a_sr`, `a_si`, `bubble_range`, `write_orbital` |
| `&tddft`   | tddft, qed_tddft           | `band_energy_file`, `energy_format`, `nbnd_total`, `band_min`, `band_max`, `n_occ`, `dipole_file`, `dipole_unit`, `gauge`, `dipole_kind`, `velocity_file`, `overlap_file`, `group_tol`, `scissor`, `t2`, `t2_intra`, `t2_file`, `t1`, `cell_volume`, `t_max`, `n_time`, `e_max`, `omega0`, `envelope`, `tau`, `t_center`, `pol_e1`, `pol_e2`, `n_phi`, `fxc_mode`, `kernel_coupling`, `g_file`, `fxc_file`, `current`; with `fxc_mode = 'kernel'` also `&casida` |
| `&qed`     | qed_tddft                  | `n_modes`, `omega_mode_min`, `omega_mode_max`, `photon_lambda`, `photon_classical`, `photon_quantum`, `photon_memory`, `photon_feedback` |

Every keyword, its default and its meaning are listed in
`src/bee_variables.f90`. A run with `verbosity = 2` prints all parameters.
Ready-to-edit inputs for each calculation are in `examples/`.

### Choices that change results

| Keyword | Default (standard) | Original codes |
|---------|--------------------|----------------|
| `trion_model` (trion) | `'three_particle'`: two electrons and a hole move on the mesh | `'fixed_hole'`: hole and second electron stay at `ik_ref` |
| `weighting` (exciton, trion) | `'auto'`: exact treatment of the k-point weights | `'legacy'` |
| `xc_form` (kernel) | `'standard'`: textbook GEA/PW91/PBE/PW92 kernels, PGG for Slater | `'legacy'` |
| `oscillator`, `lineshape` | `'weighted'`, `'lorentzian'` | `'legacy'`, `'legacy'` |
| `bubble_range` (fxc) | `'full'`: Eq. (10) of JPCM 29, 455601 | `'positive'` |
| `gauge` (tddft) | `'length'` (E.D, Hermitian) | `'legacy'` (i A.D) |
| `psi_phase` (psi) | `'bloch'`: full Bloch states, all G-vectors | `'legacy'` with `n_g_max = 2000` |
| `dipole_kind` (dipole) | `'position'`: r_nm = -i p_nm/(e_n - e_m) | `'legacy'` |
| `coulomb_sum` (kernel `LR`, exciton) | `'periodic'`: all cells of the crystal | `'home'`: one cell |
| `dipole_nonlocal` (import) | `.true.`: r_nm = -i v_nm/(e_n - e_m), v = p + i[V_nl, r] | `.false.`: v = p |
| `scissor` (tddft) | input, eV added to the conduction bands (0.56 in the example) | fixed in the code |

The legacy options reproduce the numbers of the original codes. The
equations behind every option are in `docs/bee_subroutines.tex`.

## Output files

| calculation | Files |
|-------------|-------|
| import  | `psi_file`, `dipole_file`, `velocity_matrix.dat`, `density.dat`, `weight.dat`, `kpoints.dat` (full mesh: Cartesian and crystal k, source QE k-point, symmetry operation, time reversal), `band_energies.dat`, `energy` (band `ic`, Hartree); all in mesh order |
| kmesh   | `kpoints_card.txt` (`K_POINTS crystal` card for the nscf run) |
| psi     | `psi_file`, `band_energies.dat` (band energies in eV, one line per k-point), `kpoints_pwfn.dat` |
| dipole  | `dipole_file` (k, n, m: three lines x, y, z), `band_energies.dat`, `kpoints_pwfn.dat` |
| density | `density.dat` (n, \|grad n\|, lap n), `density_nonloc.dat` |
| kernel  | `F_tr_kq_<name>.dat` or `F_kq_<name>.dat`, `W_kq.dat`: lines `i j (re,im)` (i, j: pairs) or, above 3000 pairs, binary (layout in `src/bee_matrix.f90`); `F_kq_poles.dat` (`npole np`, the pole energies `n wbar` in Hartree, then `p n (re,im)`); `pairs.dat` (the pairs k, v, c and the cell volume); `G_kp.dat`: `k p l m a b (re,im)`; `F_win_<name>.dat`, `pairs_window.dat`: pairs of `pair_type = 'window'`; `overlaps.dat` |
| exciton | `Eq0` (state, energy in eV relative to E(k_ref); negative = bound; the `n_states` lowest with `solver = 'iterative'`), `vectors`, `absorption_0`, `emission_0`; with `write_epsilon`: `epsilon_0` and `epsilon_ip_0` (omega in eV, Im eps xx yy zz, Re eps xx yy zz) |
| trion   | `Eq0` (state, energy in eV from 2 eps_c - eps_v at `ik_ref`, binding energy, spins, largest component), `exciton_dispersion.dat` (lowest exciton of every q). `trion_model = 'fixed_hole'`: the files of `exciton` |
| biexciton | `Eq0` (state, energy in eV from 2 (eps_c - eps_v) at `ik_ref`, binding energy, spins of the electrons and of the holes, largest component), `exciton_dispersion.dat` (lowest exciton of every q) |
| dmft    | `Sigma_U<U>.dat`, `Sigma_MF_U<U>.dat`, `Gw_imp_U<U>.dat`, `dos_imp_up.dat`, `dos_imp_down.dat`, `norm` |
| fxc     | `fxc_11`, `fxc_44`, `fxc_23`, `fxc_32`, `fxc_tot` (and `fxc_*_orbN`): omega, Re, Im |
| tddft   | `tddft_field.dat`, `tddft_time.dat` (occupations and currents), `tddft_spectrum.dat`, `tddft_harmonics.dat`, `tddft_epsilon.dat` (omega in eV, Im and Re epsilon along the polarisation, weight of the pulse) |
| qed_tddft | the same files with prefix `qed_`, and `qed_photons.dat` (photon field, polarisation, sum of q^2, photon energy and number) |

## Repository layout

    src/            Fortran sources (one module per file)
    examples/       one input per calculation; examples/trion holds the fixed-hole regression tests
    tests/          regression data: QE save directories of bulk Si, full mesh
                    (tests/si/si.save) and irreducible k-points (tests/si/si_ibz.save);
                    compare_import.sh compares two import runs;
                    tests/model: two-band model with an exact solution (tddft)
    docs/           bee_subroutines.tex: physics and numerics of every routine
    legacy/         the original stand-alone programs, kept for reference
    Makefile        build system (Intel or GNU, with or without MPI)

## Documentation

`docs/bee_subroutines.tex` describes what every module and subroutine does,
the equations it implements and the numerical choices. The PDF is built
by GitHub Actions on every push (Actions tab, workflow "docs", artifact
`bee_subroutines-pdf`). To build it yourself: `pdflatex bee_subroutines.tex`
(twice), or upload the file to Overleaf.

## Contributing

`main` is protected. Members of the group work on branches; external users
fork the repository. All changes reach `main` through a pull request that
needs two approvals and a passing test. See [CONTRIBUTING.md](CONTRIBUTING.md).

## References

Methods implemented in BEE:

1. V. Turkowski, N. Ud Din and T. S. Rahman, "Time-dependent density-functional theory and excitons in bulk and two-dimensional semiconductors", Computation **5**, 39 (2017). (excitons, kernels)
2. N. Ud Din, V. Turkowski and T. S. Rahman, "Excited states in hydrogenated single-layer MoS2", J. Phys.: Condens. Matter **33**, 075201 (2020). (excitons)
3. A. Ramirez-Torres, V. Turkowski and T. S. Rahman, "Time-dependent density-matrix functional theory for trion excitations: application to monolayer MoS2", Phys. Rev. B **90**, 085419 (2014). (trions)
4. V. Turkowski, A. Kabir, N. Nayyar and T. S. Rahman, "Dynamical mean-field theory for molecules and nanostructures", J. Chem. Phys. **136**, 114108 (2012). (DMFT)
5. V. Turkowski and T. S. Rahman, "Nonadiabatic exchange-correlation kernel for strongly correlated materials", J. Phys.: Condens. Matter **29**, 455601 (2017). (fxc)
6. S. R. Acharya, V. Turkowski, G. P. Zhang and T. S. Rahman, "Ultrafast electron correlations and memory effects at work: femtosecond demagnetization in Ni", Phys. Rev. Lett. **125**, 017202 (2020). (fxc, memory)
7. D. Alam, N. Ud Din, M. Chini and V. Turkowski, "Electron-electron interactions and high-order harmonics in solids", Phys. Rev. B **106**, 235124 (2022). (TDDFT, HHG)
8. V. Turkowski and T. S. Rahman, "Quantum electrodynamics - time-dependent density-functional theory for optical response of novel excitonic materials", MRS Communications (2026), doi:10.1557/s43579-026-01055-1. (QED-TDDFT)

Functionals and methods used inside BEE: Casida (1995); Petersilka, Gossmann and Gross, PRL 76, 1212 (1996) (PGG kernel); Perdew and Wang, PRB 45, 13244 (1992) (PW92); Perdew et al., PRB 46, 6671 (1992) (PW91); Perdew, Burke and Ernzerhof, PRL 77, 3865 (1996) (PBE); Kajueter and Kotliar, PRL 77, 131 (1996) (IPT interpolation); Giannozzi et al., J. Phys.: Condens. Matter 21, 395502 (2009) and 29, 465901 (2017) (Quantum ESPRESSO).

## Citing BEE

If you use BEE in published work, please cite the references above that
correspond to the calculations you ran.

## License

GNU General Public License v3.0. See `LICENSE`.
