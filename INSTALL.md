# Installing BEE

## Requirements

* A Fortran 2008 compiler: Intel `ifx` (oneAPI 2024 or newer) or GNU `gfortran` 9 or newer
* LAPACK (Intel MKL, OpenBLAS or reference LAPACK/BLAS)
* MPI (optional): Intel MPI 2021 or Open MPI / MPICH
* HDF5 1.10 or newer (optional): only to read QE save directories written
  by a QE built with HDF5 (files `wfcN.hdf5`). BEE uses the HDF5 C library
  only, so any HDF5 installation works with ifx or gfortran.
* GNU make

## 1. Intel compilers and Intel MPI (recommended on the cluster)

    module purge
    module load intel/2024.2 impi/2021.15
    which mpiifx ifx                  # both must be found
    git clone https://github.com/Talat-UCF/BEE.git
    cd BEE
    make                              # mpiifx + MKL, optimised
    make check                        # must print TEST PASSED twice

The executable is `bin/bee.x`.

Other Intel builds:

    make MPI=no                       # serial, ifx
    make BUILD=debug                  # -O0 -g -traceback -check all -fpe0
    make clean

If your Intel MPI has no `mpiifx` (versions before 2021.11), the Makefile
uses the classic wrapper with ifx, `mpiifort -fc=ifx`, by itself.

## 2. GNU compilers

    sudo apt install gfortran liblapack-dev libopenmpi-dev openmpi-bin   # Debian/Ubuntu
    make COMPILER=gnu                 # mpif90 (Open MPI or MPICH)
    make COMPILER=gnu MPI=no          # serial gfortran
    make COMPILER=gnu check

To use another LAPACK, for example OpenBLAS:

    make COMPILER=gnu LAPACK="-lopenblas"

## 3. Make options

| Variable   | Values              | Default   |
|------------|---------------------|-----------|
| `COMPILER` | `intel`, `gnu`      | `intel`   |
| `MPI`      | `yes`, `no`         | `yes`     |
| `BUILD`    | `release`, `debug`  | `release` |
| `FC`       | any compiler        | chosen from `COMPILER` and `MPI` |
| `FFLAGS`   | any flags (command line only) | chosen from `COMPILER` and `BUILD`; an `FFLAGS` set in the shell environment is ignored |
| `FFLAGS_EXTRA` | flags added to those of `BUILD` | none (e.g. `-xHost`) |
| `LAPACK`   | link line           | `-qmkl=sequential` (intel), `-llapack -lblas` (gnu) |
| `HDF5`     | `yes`, `no`         | `no` |
| `HDF5_LIBS`| link line for HDF5  | `-lhdf5` |
| `SCALAPACK`| `yes`, `no`         | `no`; `yes` adds `solver = 'scalapack'` (needs `MPI=yes`; MKL, or `libscalapack-openmpi-dev` with gnu) |
| `RUN`      | launcher for `make check` | none (e.g. `RUN="mpirun -np 2"`) |

### HDF5 (QE save directories with `wfcN.hdf5`)

If `ls outdir/prefix.save` shows `wfc1.hdf5`, build BEE with HDF5:

    module load hdf5                  # name differs per cluster; see "module avail hdf5"
    make HDF5=yes HDF5_LIBS="-L$HDF5_DIR/lib -lhdf5"
    make HDF5=yes HDF5_LIBS="-L$HDF5_DIR/lib -lhdf5" check

On Debian/Ubuntu: `sudo apt install libhdf5-dev` and
`make HDF5=yes HDF5_LIBS=-lhdf5_serial`. At run time the library must be
found: add its directory to `LD_LIBRARY_PATH` if `bee.x` reports a missing
`libhdf5.so`. With `HDF5=yes`, `make check` also runs the import tests on
`tests/si/si.save` (full mesh) and `tests/si/si_ibz.save` (irreducible
k-points, unfolded by symmetry and compared with the full mesh), and a
4 valence x 4 conduction band exciton with epsilon(omega) on both. The other
tests on this data cover the iterative solver, the poles, the dynamics, and
the trion and exciton runs with momentum q (`tests/si/trion`), and the
biexcitons (`tests/si/biexciton`).

`make check` also imports a small exciting run (`tests/exciting`, needs no
HDF5). `import_exciting` needs `HDF5=yes` only for the wavefunctions.

## 4. Running

    bin/bee.x bee.in > bee.out                  # serial
    mpirun -np 8 bin/bee.x bee.in > bee.out     # MPI

The input file name is the first argument (default `bee.in`). Data files
are looked up relative to the directory where `bee.x` runs.

What is parallel (MPI): `kernel` (wavefunctions, pairs and kernel matrices
are distributed over the ranks), `exciton` and `trion` (except `solver =
'lapack'`, see below), `biexciton`, the grid sums of `density`, the Matsubara and real
frequency loops of `dmft` and `fxc`, and the k-points of `tddft` and
`qed_tddft`. `import`, `psi` and `dipole` read the QE files in serial (even
under `mpirun`, only rank 0 works and writes; the density part of `import`
is parallel).

### Large runs (many k-points and bands)

The size is the number of pairs, n_pairs = nk x n_val x n_cond (exciton) or
nk x n_cond (trion). `solver` in `&casida`:

| `solver`      | states | use |
|---------------|--------|-----|
| `'lapack'`    | all    | up to 3000 pairs (`'auto'` takes it there); one process works |
| `'iterative'` | the `n_states` lowest, and epsilon(omega) of all states | larger problems; `'auto'` above 3000 pairs |
| `'scalapack'` | all    | when every state is needed (`spectra`); `make SCALAPACK=yes` |

The full matrix takes 16 n_pairs^2 bytes in total (3.3 GB for 14,400 pairs,
53 GB for 57,600), shared by the ranks; `'scalapack'` needs about four times
that. With `kernel_format = 'factored'` in the kernel run, `fxcG`, `vbar`, `LR`
and `LRC` are stored as 16 n_G n_pairs bytes (1.1 GB for 1211 G vectors and 57,600
pairs) and the iterative solver never builds the matrix.

* `biexciton`: about (nk n_cond nk n_val)^2/(4 nk) amplitudes, 4.8e7 for 576
  k-points and one band pair, and about 100 vectors of this size for one state
  (`n_states = 1`): the output prints the memory before it starts. `k_radius`
  and `e_window` keep only the k-points and states that matter: with k-points
  within 0.2 bohr^-1 of K and K', a 36x36 mesh of WS2 needs 2 GB. At most nk
  ranks have work. Build with an optimised BLAS (MKL, OpenBLAS): nearly all the
  time is spent in matrix products.
* epsilon(omega) needs more Lanczos steps for a smaller `broadening`; the
  output says when it is converged (`epsilon_tol`, `max_lanczos`).
* `vectors` holds only the `n_states` lowest states with `'iterative'` and
  `'scalapack'`.
* `verbosity = 2` prints the convergence of both solvers.
* `tddft` with `fxc_mode = 'kernel'` multiplies the kernel four times per
  time step: use `kernel_format = 'factored'`. For `LR`, `g_cutoff` (Ry)
  sets the number of plane waves; converge it.
* All ranks of a node share its memory: the kernel output prints the memory
  per rank of the wavefunctions and of one kernel matrix.

Example SLURM script:

    #!/bin/bash
    #SBATCH --job-name=bee
    #SBATCH --nodes=1
    #SBATCH --ntasks=32
    #SBATCH --time=04:00:00
    module purge
    module load intel/2024.2 impi/2021.15
    export OMP_NUM_THREADS=1
    srun /path/to/BEE/bin/bee.x bee.in > bee.out

## 5. Troubleshooting

* `mpiifx: command not found`: load `impi/2021.15` after `intel/2024.2`,
  or use `make FC="mpiifort -fc=ifx"` (the Makefile does this by itself
  when `mpiifx` is missing).
* Undefined reference to `zheev_`, `zgeev_` or `zgemm_`: the LAPACK/BLAS
  link line is missing; set `LAPACK=...`.
* Segmentation fault right at the start of `kernel` on large grids: the
  Intel build already uses `-heap-arrays`; also try `ulimit -s unlimited`.
* `make check` fails: run `make BUILD=debug check` and send
  `examples/trion/bee.out` and `examples/trion/bee_legacy.out` with the issue.
* Memory: the `Slater` kernel with `density_source = 'psi'` keeps the occupied
  bands at all k-points on every rank (nr x n_occ x nk complex numbers:
  1 GB for a 12x12x60 grid, 13 bands and 576 k-points). `Slater` adds
  the rank's own nr x (nr/ranks) part of n(r,r'). The bands of the pairs
  take nr x (n_val + n_cond) x nk complex numbers and each kernel matrix
  n_pairs^2, both shared by the ranks. With `solver = 'lapack'` set
  `write_vectors = .false.` for many pairs (the file `vectors` has n_pairs^2
  lines). `G` needs (nb^2 nk)^2 complex numbers.
