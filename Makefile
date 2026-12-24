# ======================================================================
#  BEE - Binding Energies and Excitations : Makefile
#
#  make                       Intel oneAPI + Intel MPI (mpiifx), MKL
#  make MPI=no                Intel ifx, serial
#  make COMPILER=gnu          GNU gfortran + MPI wrapper mpif90
#  make COMPILER=gnu MPI=no   GNU gfortran, serial
#  make BUILD=debug           checks, traceback, no optimisation
#  make HDF5=yes              read QE save directories written in HDF5
#                             (HDF5_LIBS="-L<dir> -lhdf5" if not found)
#  make SCALAPACK=yes         parallel solver for all states (solver =
#                             'scalapack'); needs MPI=yes
#  make check                 build and run the regression test
#  make check RUN="mpirun -np 2"   same, with 2 MPI processes
#  make clean
# ======================================================================
# Recipe lines start with '> ' instead of a TAB, so the file survives
# copy and paste (GNU make 3.82 or newer).
.RECIPEPREFIX := >

COMPILER ?= intel
MPI      ?= yes
BUILD    ?= release
RUN      ?=
HDF5     ?= no
SCALAPACK ?= no

SRCDIR := src
OBJDIR := build
BINDIR := bin
TARGET := $(BINDIR)/bee.x

ifeq ($(COMPILER),intel)
  MODFLAG        := -module $(OBJDIR)
  FFLAGS_release := -O2 -fp-model precise -heap-arrays
  FFLAGS_debug   := -O0 -g -traceback -check all -fpe0 -warn all -heap-arrays
  ifeq ($(SCALAPACK),yes)
    LAPACK       ?= -L$(MKLROOT)/lib/intel64 -L$(MKLROOT)/lib -lmkl_scalapack_lp64 \
                    -lmkl_intel_lp64 -lmkl_sequential -lmkl_core \
                    -lmkl_blacs_intelmpi_lp64 -lpthread -lm -ldl
  else
    LAPACK       ?= -qmkl=sequential
  endif
else ifeq ($(COMPILER),gnu)
  MODFLAG        := -J$(OBJDIR)
  FFLAGS_release := -O2
  FFLAGS_debug   := -O0 -g -fbacktrace -fcheck=all \
                    -ffpe-trap=invalid,zero,overflow -Wall
  ifeq ($(SCALAPACK),yes)
    LAPACK       ?= -lscalapack-openmpi -llapack -lblas
  else
    LAPACK       ?= -llapack -lblas
  endif
else
  $(error COMPILER must be intel or gnu)
endif

# Compiler: mpiifx / ifx / mpif90 / gfortran, unless FC is given
# on the command line or in the environment (make's built-in FC is f77).
# Intel MPI before 2021.11 has no mpiifx: then mpiifort -fc=ifx is used.
ifeq ($(origin FC),default)
  ifeq ($(COMPILER),intel)
    ifeq ($(MPI),yes)
      FC := $(if $(shell command -v mpiifx 2>/dev/null),mpiifx,mpiifort -fc=ifx)
    else
      FC := ifx
    endif
  else
    FC := $(if $(filter yes,$(MPI)),mpif90,gfortran)
  endif
endif

CPPFLAGS :=
ifeq ($(MPI),yes)
  CPPFLAGS += -DBEE_MPI
endif
ifeq ($(SCALAPACK),yes)
  ifneq ($(MPI),yes)
    $(error SCALAPACK=yes needs MPI=yes)
  endif
  CPPFLAGS += -DBEE_SCALAPACK
endif
# HDF5: only the C library is used (no Fortran modules), so any libhdf5
# >= 1.10 works with either compiler
ifeq ($(HDF5),yes)
  CPPFLAGS  += -DBEE_HDF5
  HDF5_LIBS ?= -lhdf5
else
  HDF5_LIBS :=
endif

# Flags come from BUILD; an FFLAGS set in the shell environment (some
# modules do that) is ignored. To add flags: make FFLAGS_EXTRA="..."
# (or replace them all with make FFLAGS="..." on the command line).
ifneq ($(origin FFLAGS),command line)
  FFLAGS := $(FFLAGS_$(BUILD)) $(FFLAGS_EXTRA)
endif

# Source files in dependency order
SRCS := bee_kinds.f90 bee_parallel.F90 bee_variables.f90 bee_io.f90  \
        bee_input.f90 bee_qe.f90 bee_hdf5.F90 bee_qe_save.f90         \
        bee_symmetry.f90 bee_pseudo.f90 bee_xc.f90 bee_density.f90    \
        bee_import.f90                                                \
        bee_fft.f90 bee_pairs.f90 bee_matrix.f90 bee_solver.F90       \
        bee_intraband.f90 bee_kernels.f90 bee_casida.f90 bee_dmft.f90 \
        bee_fxc.f90 bee_interaction.f90 bee_tddft.f90 bee_yambo.f90   \
        bee_yambo_w.f90 bee_trion.f90 bee_biexciton.f90 bee.f90
OBJS := $(addprefix $(OBJDIR)/,$(addsuffix .o,$(basename $(SRCS))))

CHECKS := check-trion
ifeq ($(HDF5),yes)
  CHECKS += check-import check-unfold check-pairs check-solvers check-poles check-dynamics check-trions-q check-biexciton check-yambo-w
endif

.PHONY: all clean check check-trion check-import check-unfold check-pairs \
        check-solvers check-poles check-dynamics check-trions-q check-biexciton check-yambo-w

all: $(TARGET)

$(TARGET): $(OBJS) | $(BINDIR)
> $(FC) $(FFLAGS) -o $@ $(OBJS) $(LAPACK) $(HDF5_LIBS)

$(OBJDIR)/%.o: $(SRCDIR)/%.f90 | $(OBJDIR)
> $(FC) $(FFLAGS) $(MODFLAG) -c $< -o $@

$(OBJDIR)/%.o: $(SRCDIR)/%.F90 | $(OBJDIR)
> $(FC) $(CPPFLAGS) $(FFLAGS) $(MODFLAG) -c $< -o $@

$(OBJDIR) $(BINDIR):
> mkdir -p $@

# Module dependencies
$(OBJDIR)/bee_parallel.o:  $(OBJDIR)/bee_kinds.o
$(OBJDIR)/bee_variables.o: $(OBJDIR)/bee_kinds.o
$(OBJDIR)/bee_io.o:        $(OBJDIR)/bee_parallel.o
$(OBJDIR)/bee_input.o:     $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_io.o
$(OBJDIR)/bee_qe.o:        $(OBJDIR)/bee_io.o
$(OBJDIR)/bee_hdf5.o:      $(OBJDIR)/bee_parallel.o
$(OBJDIR)/bee_qe_save.o:   $(OBJDIR)/bee_hdf5.o $(OBJDIR)/bee_io.o
$(OBJDIR)/bee_symmetry.o:  $(OBJDIR)/bee_qe_save.o
$(OBJDIR)/bee_xc.o:        $(OBJDIR)/bee_kinds.o
$(OBJDIR)/bee_density.o:   $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o $(OBJDIR)/bee_pairs.o
$(OBJDIR)/bee_import.o:    $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o \
                           $(OBJDIR)/bee_qe_save.o $(OBJDIR)/bee_symmetry.o \
                           $(OBJDIR)/bee_density.o $(OBJDIR)/bee_pseudo.o
$(OBJDIR)/bee_pseudo.o:    $(OBJDIR)/bee_qe_save.o
$(OBJDIR)/bee_kernels.o:   $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o $(OBJDIR)/bee_xc.o \
                           $(OBJDIR)/bee_density.o $(OBJDIR)/bee_pairs.o \
                           $(OBJDIR)/bee_matrix.o $(OBJDIR)/bee_intraband.o
$(OBJDIR)/bee_pairs.o:     $(OBJDIR)/bee_qe.o $(OBJDIR)/bee_fft.o
$(OBJDIR)/bee_matrix.o:    $(OBJDIR)/bee_io.o
$(OBJDIR)/bee_solver.o:    $(OBJDIR)/bee_matrix.o
$(OBJDIR)/bee_casida.o:    $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o \
                           $(OBJDIR)/bee_matrix.o $(OBJDIR)/bee_solver.o
$(OBJDIR)/bee_dmft.o:      $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_io.o
$(OBJDIR)/bee_fxc.o:       $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_io.o
$(OBJDIR)/bee_fft.o:       $(OBJDIR)/bee_kinds.o
$(OBJDIR)/bee_interaction.o: $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_matrix.o \
                           $(OBJDIR)/bee_casida.o
$(OBJDIR)/bee_intraband.o: $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_io.o
$(OBJDIR)/bee_tddft.o:     $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_io.o $(OBJDIR)/bee_fft.o \
                           $(OBJDIR)/bee_qe.o $(OBJDIR)/bee_interaction.o \
                           $(OBJDIR)/bee_intraband.o
$(OBJDIR)/bee_trion.o:     $(OBJDIR)/bee_casida.o $(OBJDIR)/bee_kernels.o $(OBJDIR)/bee_solver.o \
                           $(OBJDIR)/bee_pairs.o $(OBJDIR)/bee_yambo_w.o
$(OBJDIR)/bee_yambo.o:     $(OBJDIR)/bee_hdf5.o
$(OBJDIR)/bee_yambo_w.o:   $(OBJDIR)/bee_yambo.o $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o
$(OBJDIR)/bee_biexciton.o: $(OBJDIR)/bee_trion.o
$(OBJDIR)/bee.o:           $(OBJDIR)/bee_trion.o $(OBJDIR)/bee_biexciton.o $(OBJDIR)/bee_input.o $(OBJDIR)/bee_kernels.o $(OBJDIR)/bee_import.o \
                           $(OBJDIR)/bee_casida.o $(OBJDIR)/bee_dmft.o $(OBJDIR)/bee_fxc.o \
                           $(OBJDIR)/bee_density.o $(OBJDIR)/bee_tddft.o

# Regression tests: trion binding energies of the reference system,
# original weighting (Eq0_legacy.ref) and exact weighting (Eq0.ref)
COMPARE = awk '{d=$$2-$$4; if(d<0)d=-d; if(d>m)m=d} END{printf "   max |dE| = %.3e eV\n",m; \
          if(m>1e-5){print "   TEST FAILED"; exit 1} else print "   TEST PASSED"}'

# Import of a QE save directory (bulk Si, full 4x4x4 mesh, HDF5 files):
# all k-points found, grid norms 1, 8 electrons, the 0.621 eV gap of QE
CHECK_IMPORT = awk '/full mesh/ {m=1} /grid norm/ {a=$$(NF-1); b=$$NF} \
          /electrons in the cell/ {e=$$NF} /gap above band/ {g=$$(NF-1)} \
          END {d=a-1; if(d<0)d=-d; x=b-1; if(x<0)x=-x; if(x>d)d=x; \
          printf "   mesh found: %d, max |norm-1| = %.1e, electrons = %s, gap = %s eV\n",m,d,e,g; \
          if(m!=1 || d>1e-8 || e+0!=8 || g<0.6205 || g>0.6215){print "   TEST FAILED"; exit 1} \
          else print "   TEST PASSED"}'

check: $(CHECKS)

check-trion: $(TARGET)
> @echo " trion, weighting = 'legacy' (original code):"
> @cd examples/trion && $(RUN) ../../$(TARGET) bee_legacy.in > bee_legacy.out
> @paste examples/trion/Eq0 examples/trion/Eq0_legacy.ref | $(COMPARE)
> @echo " trion, weighting = 'auto':"
> @cd examples/trion && $(RUN) ../../$(TARGET) bee.in > bee.out
> @paste examples/trion/Eq0 examples/trion/Eq0.ref | $(COMPARE)

check-import: $(TARGET)
> @echo " import of the QE save directory tests/si/si.save:"
> @cd tests/si && $(RUN) ../../$(TARGET) import.in > import.out
> @$(CHECK_IMPORT) tests/si/import.out

# Irreducible k-points of the same Si (QE with symmetry), unfolded by BEE:
# energies, density and dipoles must agree with the nosym run above
check-unfold: check-import
> @echo " import of tests/si/si_ibz.save (8 k-points, unfolded by symmetry):"
> @cd tests/si/ibz && $(RUN) ../../../$(TARGET) import.in > import.out
> @grep "full mesh" tests/si/ibz/import.out
> @grep -q "8 saved k-points used as they are, 56 obtained by symmetry" \
          tests/si/ibz/import.out || { echo "   TEST FAILED"; exit 1; }
> @bash tests/compare_import.sh tests/si tests/si/ibz 4

# Several bands (4 valence x 4 conduction, 1024 pairs): LR exciton kernel,
# excitons and epsilon(omega) of the full mesh and of the unfolded
# irreducible k-points must agree (energies 1e-4 eV, epsilon 1e-3 of its
# largest value)
CHECK_PAIRS = awk 'FNR==1 {f++} f==1 && FNR<=50 {e[FNR]=$$2} \
          f==2 && FNR<=50 {d=e[FNR]-$$2; if(d<0)d=-d; if(d>m)m=d} \
          f==3 && !/^\#/ {for(i=2;i<=7;i++) a[FNR,i]=$$i} \
          f==4 && !/^\#/ {for(i=2;i<=7;i++) {x=a[FNR,i]-$$i; if(x<0)x=-x; if(x>dx)dx=x; \
                              y=$$i; if(y<0)y=-y; if(y>mx)mx=y}} \
          END {printf "   max |dE| = %.3e eV, max |d eps| / max |eps| = %.3e\n",m,dx/mx; \
          if(m>1e-4 || dx/mx>1e-3 || mx==0){print "   TEST FAILED"; exit 1} \
          else print "   TEST PASSED"}'

check-pairs: check-unfold
> @echo " 4 valence x 4 conduction bands, full mesh and unfolded (Si):"
> @mkdir -p tests/si/ibz/pairs
> @cp tests/si/pairs/kernel.in tests/si/pairs/exciton.in tests/si/ibz/pairs/
> @for d in tests/si/pairs tests/si/ibz/pairs; do \
     (cd $$d && $(RUN) $(CURDIR)/$(TARGET) kernel.in > kernel.out && \
      $(RUN) $(CURDIR)/$(TARGET) exciton.in > exciton.out) || exit 1; done
> @awk '/lowest states/ {getline; print "   lowest exciton:", $$2, "eV (relative to the gap at Gamma)"}' \
          tests/si/pairs/exciton.out
> @$(CHECK_PAIRS) tests/si/pairs/Eq0 tests/si/ibz/pairs/Eq0 \
          tests/si/pairs/epsilon_0 tests/si/ibz/pairs/epsilon_0

# Binary kernel file and iterative solver (20 lowest states, epsilon by
# Lanczos) against the text kernel and LAPACK of check-pairs
check-solvers: check-pairs
> @echo " binary kernel and iterative solver against LAPACK (Si, 1024 pairs):"
> @cd tests/si/solvers && $(RUN) $(CURDIR)/$(TARGET) kernel.in > kernel.out
> @cd tests/si/solvers && $(RUN) $(CURDIR)/$(TARGET) exciton.in > exciton.out
> @$(CHECK_PAIRS) tests/si/pairs/Eq0 tests/si/solvers/Eq0 \
          tests/si/pairs/epsilon_0 tests/si/solvers/epsilon_0

# Frequency-dependent f_xc in pole form: poles_to_bee.py must reproduce the
# 1s of a synthetic BSE; on the Si pairs (synthetic kernel) the lowest state
# E_1 of the extended Casida must be an eigenvalue of the static Casida with
# f(E_1) (python3 with numpy, skipped without)
check-poles: check-import
> @echo " f_xc poles, tools/poles_to_bee.py on a synthetic Yambo dump:"
> @bash tests/poles/run_test.sh
> @echo " f_xc poles, extended Casida against the static kernel f(E_1) (Si):"
> @bash tests/si/poles/run_test.sh $(CURDIR)/$(TARGET) "$(RUN)"

# Dynamics: epsilon(omega) after a weak pulse with the LR kernel and the motion
# within the bands against epsilon_0 of check-pairs (0.5 % of its largest
# value); a two-band model in a strong pulse against its exact solution
# (python3 with numpy, skipped without)
CHECK_EPS = awk '/^\#/ || NF==0 {next} FNR==NR {a[sprintf("%.3f",$$1)]=$$2; if($$2>m)m=$$2; next} \
          {k=sprintf("%.3f",$$1); if(k in a){d=a[k]-$$2; if(d<0)d=-d; if(d>x)x=d; n++}} \
          END {printf "   %d energies, max |d Im eps| / max Im eps = %.3e\n",n,x/m; \
          if(n<50 || x/m>5e-3){print "   TEST FAILED"; exit 1} else print "   TEST PASSED"}'

check-dynamics: check-pairs
> @echo " dynamics with the LR kernel against the static epsilon (Si):"
> @cd tests/si/dynamics && $(RUN) $(CURDIR)/$(TARGET) kernel.in > kernel.out
> @cd tests/si/dynamics && $(RUN) $(CURDIR)/$(TARGET) tddft.in > tddft.out
> @$(CHECK_EPS) tests/si/pairs/epsilon_0 tests/si/dynamics/tddft_epsilon.dat
> @echo " two-band model in a strong pulse against the exact solution:"
> @if python3 -c "import numpy" 2>/dev/null; then \
     python3 tests/model/two_band.py write tests/model/run && \
     (cd tests/model/run && $(RUN) $(CURDIR)/$(TARGET) tddft.in > tddft.out) && \
     python3 tests/model/two_band.py compare tests/model/run; \
   else echo "   skipped (python3 with numpy not found)"; fi

# Two electrons and a hole on the mesh against a supercell calculation made
# without BEE; excitons of momentum q from the exciton run and the trion run
check-trions-q: check-import
> @echo " trions, two electrons and a hole on the mesh, against a supercell (Si):"
> @cd tests/si/trion && $(RUN) $(CURDIR)/$(TARGET) trion.in > trion.out
> @awk '/^\#/ {next} FNR==NR {a[$$3 $$1]=$$2; next} \
          {k=$$4 $$1; if(k in a){d=a[k]-$$2; if(d<0)d=-d; if(d>m)m=d; n++}} \
          END {printf "   %d states, max |dE| = %.3e eV\n",n,m; \
          if(n<16 || m>1e-5){print "   TEST FAILED"; exit 1} else print "   TEST PASSED"}' \
          tests/si/trion/Eq0.ref tests/si/trion/Eq0
> @echo " excitons of momentum q, exciton run against trion run (Si):"
> @cd tests/si/trion && $(RUN) $(CURDIR)/$(TARGET) kernel_q.in > kernel_q.out && \
     $(RUN) $(CURDIR)/$(TARGET) exciton_q.in > exciton_q.out && \
     awk '!/^\#/ {print $$2; exit}' Eq0 > Eq0_q.out && \
     $(RUN) $(CURDIR)/$(TARGET) trion_lr.in > trion_lr.out
> @awk '/^\#/ {next} FNR==NR {e=$$1; next} \
          $$1>0.499 && $$1<0.501 && $$2<1e-6 && $$3<1e-6 {d=$$4-e; if(d<0)d=-d; n++} \
          END {printf "   lowest exciton at q = (1/2,0,0): %.6f eV, |dE| = %.3e eV\n",e,d; \
          if(n!=1 || d>1e-6){print "   TEST FAILED"; exit 1} else print "   TEST PASSED"}' \
          tests/si/trion/Eq0_q.out tests/si/trion/exciton_dispersion.dat

# Two electrons and two holes against a supercell calculation made without BEE
check-biexciton: check-import
> @echo " biexcitons, two electrons and two holes, against a supercell (Si):"
> @cd tests/si/biexciton && $(RUN) $(CURDIR)/$(TARGET) biexciton.in > biexciton.out
> @awk '/^\#/ {next} FNR==NR {a[$$3 $$4 $$1]=$$2; next} \
          {k=$$4 $$5 $$1; if(k in a){d=a[k]-$$2; if(d<0)d=-d; if(d>m)m=d; n++}} \
          END {printf "   %d states, max |dE| = %.3e eV\n",n,m; \
          if(n<16 || m>1e-5){print "   TEST FAILED"; exit 1} else print "   TEST PASSED"}' \
          tests/si/biexciton/Eq0.ref tests/si/biexciton/Eq0

# trions and biexcitons with the W(q,G,G') of the Yambo run tests/si/yambo
check-yambo-w: check-import
> @echo " trions with W from Yambo, against a supercell (Si):"
> @cd tests/si/yambo_w && $(RUN) $(CURDIR)/$(TARGET) trion.in > trion.out
> @awk '/^\#/ {next} FNR==NR {a[$$3 $$1]=$$2; next} \
          {k=$$4 $$1; if(k in a){d=a[k]-$$2; if(d<0)d=-d; if(d>m)m=d; n++}} \
          END {printf "   %d states, max |dE| = %.3e eV\n",n,m; \
          if(n<16 || m>1e-5){print "   TEST FAILED"; exit 1} else print "   TEST PASSED"}' \
          tests/si/yambo_w/Eq0_trion.ref tests/si/yambo_w/Eq0
> @echo " biexcitons with W from Yambo, against a supercell (Si):"
> @cd tests/si/yambo_w && $(RUN) $(CURDIR)/$(TARGET) biexciton.in > biexciton.out
> @awk '/^\#/ {next} FNR==NR {a[$$3 $$4 $$1]=$$2; next} \
          {k=$$4 $$5 $$1; if(k in a){d=a[k]-$$2; if(d<0)d=-d; if(d>m)m=d; n++}} \
          END {printf "   %d states, max |dE| = %.3e eV\n",n,m; \
          if(n<16 || m>1e-5){print "   TEST FAILED"; exit 1} else print "   TEST PASSED"}' \
          tests/si/yambo_w/Eq0_biexciton.ref tests/si/yambo_w/Eq0

clean:
> rm -rf $(OBJDIR) $(BINDIR)
