# Makefile for postprocessing (PP)

QEROOT=/storage/data2/PROJ/BEE/duy/q-e

include $(QEROOT)/make.inc

MODFLAGS= $(BASEMOD_FLAGS) \
          $(MOD_FLAG) $(QEROOT)/PW/src \
          $(MOD_FLAG) $(QEROOT)/dft-d3/

PWOBJS = $(QEROOT)/PW/src/libpw.a
PPLIBS = $(QEROOT)/PP/src/libpp.a
QEOBJS = $(QEROOT)/Modules/libqemod.a $(QEROOT)/KS_Solvers/libks_solvers.a \
         $(QEROOT)/FFTXlib/libqefft.a $(QEROOT)/LAXlib/libqela.a $(QEROOT)/UtilXlib/libutil.a \
         $(QEROOT)/dft-d3/libdftd3qe.a

MODULES = $(PWOBJS) $(QEOBJS)

qe2bee.x : qe2bee.o $(PPLIBS) $(PWOBJS) $(MODULES) $(LIBOBJS)
	$(LD) $(LDFLAGS) -o $@ \
		qe2bee.o $(PPLIBS) $(PWOBJS) $(MODULES) $(LIBOBJS) $(QELIBS) 

clean:
	rm -f *.x *.o *.mod; touch *.*

#include make.depend
