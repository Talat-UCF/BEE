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

SRCDIR := src
OBJDIR := build
BINDIR := bin
TARGET := $(BINDIR)/bee.x

ifeq ($(COMPILER),intel)
  MODFLAG        := -module $(OBJDIR)
  FFLAGS_release := -O2 -fp-model precise -heap-arrays
  FFLAGS_debug   := -O0 -g -traceback -check all -fpe0 -warn all -heap-arrays
  LAPACK         ?= -qmkl=sequential
else ifeq ($(COMPILER),gnu)
  MODFLAG        := -J$(OBJDIR)
  FFLAGS_release := -O2
  FFLAGS_debug   := -O0 -g -fbacktrace -fcheck=all \
                    -ffpe-trap=invalid,zero,overflow -Wall
  LAPACK         ?= -llapack -lblas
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
        bee_symmetry.f90 bee_xc.f90 bee_density.f90 bee_import.f90    \
        bee_yambo.f90 bee_import_yambo.f90                            \
        bee_kernels.f90 bee_fxc_static.f90 bee_casida.f90 bee_dmft.f90 bee_fxc.f90       \
        bee_fft.f90 bee_tddft.f90 bee.f90
OBJS := $(addprefix $(OBJDIR)/,$(addsuffix .o,$(basename $(SRCS))))

CHECKS := check-trion
ifeq ($(HDF5),yes)
  CHECKS += check-import check-unfold check-pairs check-yambo check-fxc
endif

.PHONY: all clean check check-trion check-import check-unfold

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
$(OBJDIR)/bee_density.o:   $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o
$(OBJDIR)/bee_import.o:    $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o \
                           $(OBJDIR)/bee_qe_save.o $(OBJDIR)/bee_symmetry.o \
                           $(OBJDIR)/bee_density.o
$(OBJDIR)/bee_yambo.o:     $(OBJDIR)/bee_hdf5.o
$(OBJDIR)/bee_import_yambo.o: $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o \
                           $(OBJDIR)/bee_yambo.o $(OBJDIR)/bee_density.o
$(OBJDIR)/bee_kernels.o:   $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o $(OBJDIR)/bee_xc.o \
                           $(OBJDIR)/bee_density.o
$(OBJDIR)/bee_fxc_static.o: $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o \
                           $(OBJDIR)/bee_kernels.o
$(OBJDIR)/bee_casida.o:    $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o
$(OBJDIR)/bee_dmft.o:      $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_io.o
$(OBJDIR)/bee_fxc.o:       $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_io.o
$(OBJDIR)/bee_fft.o:       $(OBJDIR)/bee_kinds.o
$(OBJDIR)/bee_tddft.o:     $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_io.o $(OBJDIR)/bee_fft.o \
                           $(OBJDIR)/bee_qe.o
$(OBJDIR)/bee.o:           $(OBJDIR)/bee_input.o $(OBJDIR)/bee_kernels.o $(OBJDIR)/bee_import.o \
                           $(OBJDIR)/bee_import_yambo.o $(OBJDIR)/bee_fxc_static.o \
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

# Import of a Yambo run of bulk Si: energies and density must agree with the
# import of the QE run it was made from (references in tests/si/yambo)
check-yambo: $(TARGET)
> @echo " import of the Yambo run tests/si/yambo (8 k-points, unfolded):"
> @cd tests/si/yambo && $(RUN) ../../../$(TARGET) import.in > import.out
> @bash tests/compare_yambo.sh tests/si/yambo

# Screened term of the BSE and static f_xc of the same run: rank, the part of
# the screened term that f_xc loses (printed by fxc_static) against the
# difference of the two kernel files, and the BSE energies (Eq0.ref)
CHECK_FXC = awk 'FILENAME ~ /fxc.out/ {if(/rank/) r=$$5; if(/misses/) l=$$NF; next} \
          {gsub(/[(),]/," "); n=split($$0,x," "); d+=(x[3]-x[7])^2+(x[4]-x[8])^2; a+=x[3]^2+x[4]^2} \
          END {m=sqrt(d/a); printf "   rank %d, lost part %.4f, from the kernel files %.4f\n",r,l,m; \
          if(r!=62 || l==0 || (m/l-1)^2>1e-6){print "   TEST FAILED"; exit 1} else print "   TEST PASSED"}'

check-fxc: check-yambo
> @echo " screened term of the BSE and static f_xc (tests/si/yambo, 64 pairs):"
> @cd tests/si/yambo && for i in fxc kernel exciton; do \
     $(RUN) ../../../$(TARGET) $$i.in > $$i.out || exit 1; done
> @cd tests/si/yambo && paste -d' ' F_kq_W.dat F_kq_fxcG.dat > compare.dat && \
     $(CHECK_FXC) fxc.out compare.dat
> @paste tests/si/yambo/Eq0 tests/si/yambo/Eq0.ref | $(COMPARE)

clean:
> rm -rf $(OBJDIR) $(BINDIR)
