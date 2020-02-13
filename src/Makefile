SUFFIX=.f90

#QEROOT=/home/duy/data2/Code/q-e
QEROOT=/shared/ESPRESSO/espresso-6.0

FC=mpif90
FLAG=


SOURCE=  kinds.o mp.o info.o io.o input.o density.o  interaction.o exciton.o main.o 
IOTKLIB=$(QEROOT)/iotk/src/libiotk.a
IOTKINC=$(QEROOT)/iotk/src/
INPUTFROMFILEOBJ=$(QEROOT)/Modules/inpfile.o

LIB= $(IOTKLIB)
INC= $(IOTKINC)
OBJ= $(INPUTFROMFILEOBJ)

bee: $(SOURCE)  
	rm -f bee 
	$(FC) -o bee $(OBJ) $(SOURCE) $(LIB)

$(SOURCE):
	$(FC) -c $*$(SUFFIX) -I$(INC) 
clean:
	rm -f *.mod *.o bee; touch *.*

