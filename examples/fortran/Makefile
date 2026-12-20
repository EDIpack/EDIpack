FC=mpif90

INC=$(shell pkg-config --cflags edipack scifor)
LIB=$(shell pkg-config --libs   edipack scifor)

FFLAG = -O2 -ffree-line-length-none -cpp

# Extends the implicit support of the Makefile to .f90 files
.SUFFIXES: .f90

all:
	@echo ""	
	$(FC) $(FFLAG)  hm_bethe.f90 -o hm_bethe.exe $(INC) $(LIB) 

clean: 
	@echo "Cleaning:"
	@rm -f *.exe *.mod *.o *~
