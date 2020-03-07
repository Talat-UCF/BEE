SUFFIX=.f90

#QEROOT=/home/duy/data2/Code/q-e
QEROOT=/storage/data2/PROJ/BEE/duy/q-e

FC=mpif90
FLAG=


SOURCE=  kinds.o constants.o mp.o info.o io.o input.o qe.o density.o  interaction.o exciton.o main.o 
IOTKLIB=$(QEROOT)/iotk/src/libiotk.a
IOTKINC=-I$(QEROOT)/iotk/src/

INPUTFROMFILEOBJ=#$(QEROOT)/Modules/inpfile.o #$(QEROOT)/Modules/fft_base.o

FFTINC=-I$(QEROOT)/FFTXlib
SCFINC=-I$(QEROOT)/PW/src
QEMODINC=-I$(QEROOT)/Modules -I$(QEROOT)/UtilXlib -I$(QEROOT)/include -I$(QEROOT)/FoX/finclude -I$(QEROOT)/S3DE/iotk/include/ -I/shared/intel/composer_xe_2011_sp1.10.319/mkl/include

INC= $(IOTKINC) $(FFTINC) $(SCFINC) $(QEMODINC) 
OBJ= $(INPUTFROMFILEOBJ)



PWOBJS = $(QEROOT)/PW/src/libpw.a
PPLIBS = $(QEROOT)/PP/src/libpp.a
QEOBJS = $(QEROOT)/Modules/libqemod.a $(QEROOT)/KS_Solvers/libks_solvers.a \
         $(QEROOT)/FFTXlib/libqefft.a $(QEROOT)/LAXlib/libqela.a $(QEROOT)/UtilXlib/libutil.a \
         $(QEROOT)/dft-d3/libdftd3qe.a $(QEROOT)/clib/clib.a

QELIBS = $(QEROOT)/PP/src/libpp.a $(QEROOT)/PW/src/libpw.a $(QEROOT)/Modules/libqemod.a $(QEROOT)/KS_Solvers/libks_solvers.a $(QEROOT)/FFTXlib/libqefft.a $(QEROOT)/LAXlib/libqela.a $(QEROOT)/UtilXlib/libutil.a $(QEROOT)/dft-d3/libdftd3qe.a /storage/data2/PROJ/BEE/duy/q-e//clib/clib.a  /storage/data2/PROJ/BEE/duy/q-e//iotk/src/libiotk.a  -lmkl_scalapack_lp64 -lmkl_blacs_openmpi_lp64  -L/storage/data2/PROJ/BEE/duy/q-e//FoX/lib  -lFoX_dom -lFoX_sax -lFoX_wxml -lFoX_common -lFoX_utils -lFoX_fsys   -L/shared/intel/composer_xe_2011_sp1.10.319/mkl/lib/intel64 -lmkl_intel_lp64  -lmkl_sequential -lmkl_core  

#QELIBS= $(QEROOT)/Modules/libqemod.a $(QEROOT)/FFTXlib/libqefft.a
LIB= $(IOTKLIB) $(PWOBJS) $(QELIBS)

bee: $(SOURCE)  
	rm -f bee 
	$(FC) -o bee $(OBJ) $(SOURCE) $(LIB)

$(SOURCE):
	$(FC) -c $*$(SUFFIX) $(INC)  

clean:
	rm -f *.mod *.o bee; touch *.*

