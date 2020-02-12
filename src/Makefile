SUFFIX=.f90
FC=mpif90
FLAG=

LIB=$(MKL) $(LINPACK)

SOURCE=  kinds.o mp.o info.o input.o io.o density.o  interaction.o exciton.o main.o 

bee: $(SOURCE)  
	rm -f bee 
	$(FC) -o bee $(SOURCE) $(FLAG) $(LIB)  

$(SOURCE):
	$(FC) -c $*$(SUFFIX) 
clean:
	rm -f *.mod *.o bee; touch *.*

