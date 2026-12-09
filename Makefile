# ======================================================================
#  BEE - Binding Energies and Excitations : Makefile
#
#  make                       Intel oneAPI + Intel MPI (mpiifx), MKL
#  make MPI=no                Intel ifx, serial
#  make COMPILER=gnu          GNU gfortran + MPI wrapper mpif90
#  make COMPILER=gnu MPI=no   GNU gfortran, serial
#  make BUILD=debug           checks, traceback, no optimisation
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
# on the command line or in the environment (make's built-in FC is f77)
ifeq ($(origin FC),default)
  ifeq ($(COMPILER),intel)
    FC := $(if $(filter yes,$(MPI)),mpiifx,ifx)
  else
    FC := $(if $(filter yes,$(MPI)),mpif90,gfortran)
  endif
endif

CPPFLAGS :=
ifeq ($(MPI),yes)
  CPPFLAGS += -DBEE_MPI
endif

FFLAGS ?= $(FFLAGS_$(BUILD))

# Source files in dependency order
SRCS := bee_kinds.f90 bee_parallel.F90 bee_variables.f90 bee_io.f90  \
        bee_input.f90 bee_qe.f90 bee_xc.f90 bee_density.f90           \
        bee_kernels.f90 bee_casida.f90 bee_dmft.f90 bee_fxc.f90       \
        bee_fft.f90 bee_tddft.f90 bee.f90
OBJS := $(addprefix $(OBJDIR)/,$(addsuffix .o,$(basename $(SRCS))))

.PHONY: all clean check

all: $(TARGET)

$(TARGET): $(OBJS) | $(BINDIR)
> $(FC) $(FFLAGS) -o $@ $(OBJS) $(LAPACK)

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
$(OBJDIR)/bee_xc.o:        $(OBJDIR)/bee_kinds.o
$(OBJDIR)/bee_density.o:   $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o
$(OBJDIR)/bee_kernels.o:   $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o $(OBJDIR)/bee_xc.o \
                           $(OBJDIR)/bee_density.o
$(OBJDIR)/bee_casida.o:    $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_qe.o
$(OBJDIR)/bee_dmft.o:      $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_io.o
$(OBJDIR)/bee_fxc.o:       $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_io.o
$(OBJDIR)/bee_fft.o:       $(OBJDIR)/bee_kinds.o
$(OBJDIR)/bee_tddft.o:     $(OBJDIR)/bee_variables.o $(OBJDIR)/bee_io.o $(OBJDIR)/bee_fft.o \
                           $(OBJDIR)/bee_qe.o
$(OBJDIR)/bee.o:           $(OBJDIR)/bee_input.o $(OBJDIR)/bee_kernels.o \
                           $(OBJDIR)/bee_casida.o $(OBJDIR)/bee_dmft.o $(OBJDIR)/bee_fxc.o \
                           $(OBJDIR)/bee_density.o $(OBJDIR)/bee_tddft.o

# Regression tests: trion binding energies of the reference system,
# original weighting (Eq0_legacy.ref) and exact weighting (Eq0.ref)
COMPARE = awk '{d=$$2-$$4; if(d<0)d=-d; if(d>m)m=d} END{printf "   max |dE| = %.3e eV\n",m; \
          if(m>1e-5){print "   TEST FAILED"; exit 1} else print "   TEST PASSED"}'

check: $(TARGET)
> @echo " trion, weighting = 'legacy' (original code):"
> @cd examples/trion && $(RUN) ../../$(TARGET) bee_legacy.in > bee_legacy.out
> @paste examples/trion/Eq0 examples/trion/Eq0_legacy.ref | $(COMPARE)
> @echo " trion, weighting = 'auto':"
> @cd examples/trion && $(RUN) ../../$(TARGET) bee.in > bee.out
> @paste examples/trion/Eq0 examples/trion/Eq0.ref | $(COMPARE)

clean:
> rm -rf $(OBJDIR) $(BINDIR)
