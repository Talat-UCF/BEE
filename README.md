# BEE: Binding Energies and Excitations

BEE computes **exciton and trion binding energies** (static properties) and
**dynamical response quantities** (DMFT self-energies and frequency-dependent
exchange-correlation kernels) of solids. Its inputs come from a
**Quantum ESPRESSO** plane-wave calculation.

BEE is developed by Talat S. Rahman research group at the University of Central
Florida (UCF) and is distributed under the GNU General Public License v3.0
(see `LICENSE`).

---

## What BEE can do

One executable, `bee.x`. The `calculation` keyword selects the task:

| `calculation` | Type     | What it does |
|---------------|----------|--------------|
| `kernel`      | static   | Builds the electron-hole kernel matrices F(k,q) on the k-mesh from the QE wavefunctions: `local`, `LDA`, `GEA`, `PW91`, `PBE`, `corr` (PW92 correlation), long-range `LR`, `Slater`, and the electron-electron term `W` for trions. |
| `exciton`     | static   | Solves the two-particle (Casida / Bethe-Salpeter-type, Tamm-Dancoff) eigenproblem with the hole fixed at `k_ref`. Gives exciton energies and eigenvectors, and optionally model absorption and emission spectra. |
| `trion`       | static   | Like `exciton`, plus the repulsion `W` with a second electron. Gives trion binding energies. |
| `dmft`        | dynamics | Single-site DMFT on the Matsubara axis with the IPT impurity solver, for one correlated site of a supercell (DOS from QE). |
| `fxc`         | dynamics | Frequency-dependent xc kernel f_xc(omega) from a real-frequency self-energy, through f_xc = 1/chi0 - 1/chi, in the up-up, down-down, spin-flip and charge channels. |

Typical workflow for static properties:

    QE (pw.x + post-processing)  ->  bee.x (kernel)  ->  bee.x (exciton | trion)

Typical workflow for dynamics:

    QE projected DOS  ->  bee.x (dmft)  ->  real-frequency Sigma  ->  bee.x (fxc)

## Quantum ESPRESSO interface and plane-wave basis

The formalism in BEE is derived for a **plane-wave basis** with Bloch states
psi_nk(r) in a periodic cell. Matrix elements are evaluated as sums over a
uniform real-space grid of the unit cell (n1 x n2 x n3 points, volume per
point dV = Omega/(n1 n2 n3)). The singular r = r' term of 1/|r-r'| is replaced
by its integral over a sphere of volume dV. Codes that use localized basis
sets (Gaussian or numerical orbitals) are not supported at present.

All reading of QE-derived data lives in one module, `src/bee_qe.f90`.

| File (input keyword) | Content | Origin |
|----------------------|---------|--------|
| `energy_file`  | E(k), one value per k-point (Hartree or eV) | from QE band energies *(to confirm)* |
| `weight_file`  | `kx ky kz w(k)`, k-points and weights (weights sum to 2, spin) | from QE k-point list *(to confirm)* |
| `psi_file`     | psi_nk(r) on the real-space grid, loops k, band, i1, i2, i3 | **reconstructed** from the QE plane-wave coefficients *(to confirm)* |
| `density_file` | n(r), \|grad n\|(r), lap n(r) on the grid | n from QE; derivatives **reconstructed** *(to confirm)* |
| `density_nonloc_file` | n(r,r') on all pairs of grid points | **reconstructed** from the occupied orbitals *(to confirm)* |
| `dos_file` (dmft, fxc) | orbital- and spin-projected DOS | from QE `projwfc.x` *(to confirm)* |
| `sigma_file` (fxc) | real-frequency self-energy | from DMFT + analytic continuation *(to confirm)* |

> The scripts that produce the reconstructed quantities are not yet part of
> this repository.

## Quick start

    module load intel/2024.2 impi/2021.15
    make                       # builds bin/bee.x with mpiifx and MKL
    make check                 # regression test (trion binding energies)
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
    /

| Group      | Used by                    | Main keywords |
|------------|----------------------------|---------------|
| `&control` | all                        | `calculation`, `verbosity` |
| `&system`  | kernel, exciton, trion     | `nk`, `ik_ref`, `energy_file`, `energy_unit`, `weight_file` |
| `&kernel`  | kernel                     | `psi_file`, `density_file`, `density_nonloc_file`, `kernels`, `n1 n2 n3`, `nbnd_file`, `iv`, `ic`, `a1 a2 a3` (bohr), `minimum_image` |
| `&casida`  | exciton, trion             | `kernel_file`, `kernel_scale`, `epsilon`, `corr_file`, `x_corr`, `w_file`, `epsilon_ee`, `ee_spin_factor`, `weighting`, `spectra`, `oscillator`, `omega_*`, `gamma2` |
| `&dmft`    | dmft                       | `dos_file`, `n_site`, `n_orb`, `n_eps`, `d_eps`, `dos_column_map`, `imp_site`, `n_corr`, `temperature`, `n_matsubara`, `u_start`, `u_step`, `n_u`, `j_over_u`, `mix`, `tol_sigma`, `update_mu`, `n_electrons` |
| `&fxc`     | fxc                        | `dos_file`, `n_orb`, `n_eps`, `skip_cols`, `sigma_file`, `n_w`, `mu`, `mu0`, `delta`, `a_sr`, `a_si`, `copy_to`, `copy_from` |

Every keyword, its default and its meaning are listed in
`src/bee_variables.f90`. A run with `verbosity = 2` prints all parameters.
Ready-to-edit inputs for each calculation are in `examples/`.

## Output files

| calculation | Files |
|-------------|-------|
| kernel  | `F_tr_kq_<name>.dat` and `W_kq.dat`: lines `i j (re,im)` |
| exciton, trion | `Eq0` (state, energy in eV relative to E(k_ref); negative = bound), `vectors`, `absorption_0`, `emission_0` |
| dmft    | `Sigma_U<U>.dat`, `Sigma_MF_U<U>.dat`, `Gw_imp_U<U>.dat`, `dos_imp_up.dat`, `dos_imp_down.dat`, `norm` |
| fxc     | `fxc_11`, `fxc_44`, `fxc_23`, `fxc_32`, `fxc_tot`: omega, Re, Im |

## Repository layout

    src/            Fortran sources (one module per file)
    examples/       one input per calculation; examples/trion is the regression test
    docs/           bee_subroutines.tex: physics and numerics of every routine
    legacy/         the original stand-alone programs, kept for reference
    Makefile        build system (Intel or GNU, with or without MPI)

## Documentation

`docs/bee_subroutines.tex` describes what every module and subroutine does,
the equations it implements and the numerical choices. Build it with
`pdflatex bee_subroutines.tex`.

## Contributing

`main` is protected. Members of the group work on branches; external users
fork the repository. All changes reach `main` through a pull request that
needs two approvals and a passing test. See [CONTRIBUTING.md](CONTRIBUTING.md).

## Citing BEE

If you use BEE in published work, please cite: *(reference to be added)*.

## License

GNU General Public License v3.0. See `LICENSE`.
