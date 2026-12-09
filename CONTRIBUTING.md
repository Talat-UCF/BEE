# Contributing to BEE

## Group members (write access)

    git clone https://github.com/Talat-UCF/BEE.git
    cd BEE
    git switch -c feature/short-description      # never work on main
    # ... edit, build, test ...
    make BUILD=debug check
    git add <files>
    git commit -m "Short description of the change"
    git push -u origin feature/short-description

Then open a pull request on GitHub from your branch into `main`.

## External contributors

1. Fork the repository on GitHub (button "Fork").
2. Clone your fork, create a branch, commit and push to your fork.
3. Open a pull request from your fork into `Talat-UCF/BEE:main`.

## Rules for main

* Nobody pushes to `main` directly.
* A pull request needs **2 approving reviews** and a passing
  `build-and-test` check. Pushing new commits dismisses old approvals.
* All review conversations must be resolved before merging.

## Code style

* Free-form Fortran, `implicit none` in every module and routine.
* One module per file in `src/`; new user parameters go in
  `bee_variables.f90` and the namelist in `bee_input.f90`.
* Anything that reads Quantum ESPRESSO data goes in `bee_qe.f90`.
* Use `real(dp)` / `complex(dp)` from `bee_kinds`; no `real*8`.
* Document new routines in `docs/bee_subroutines.tex`.
* If a change alters results, say so in the pull request and update the
  reference in `examples/trion/Eq0.ref` only when the change is intended.
