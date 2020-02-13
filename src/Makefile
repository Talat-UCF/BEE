SUFFIX=.f90

QEROOT=/home/duy/data2/Code/q-e

FC=mpif90
FLAG=


SOURCE=  kinds.o mp.o info.o input.o io.o density.o  interaction.o exciton.o main.o 
IOTKLIB=$(QEROOT)/iotk/src/libiotk.a
IOTKINC=$(QEROOT)/iotk/src/

LIB= $(IOTKLIB)
INC= $(IOTKINC)

bee: $(SOURCE)  
	rm -f bee 
	$(FC) -o bee $(SOURCE) $(LIB)

$(SOURCE):
	$(FC) -c $*$(SUFFIX) -I$(INC) 
clean:
	rm -f *.mod *.o bee; touch *.*

