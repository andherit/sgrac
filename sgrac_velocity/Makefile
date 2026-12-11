FC ?= gfortran
FFLAGS ?= -O2 -Wall -Wextra -fcheck=all
SRC = src
SUPPORT_SRC = ../sgrac_slip_support/src
FORPARSE_SRC = ../sgrac_slip_smooth/src
BIN_DIR ?= ../bin
EXE = $(BIN_DIR)/sgrac-velocity

OBJS = generic.o forparse.o sgrac_vtk_field_io.o sgrac_velocity.o

.PHONY: all clean
all: $(EXE)

$(EXE): $(OBJS) | $(BIN_DIR)
	$(FC) $(FFLAGS) -o $@ $(OBJS)

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

generic.o: $(SUPPORT_SRC)/generic.f90
	$(FC) $(FFLAGS) -c $<

forparse.o: $(FORPARSE_SRC)/forparse.f90
	$(FC) $(FFLAGS) -c $<

sgrac_vtk_field_io.o: $(SUPPORT_SRC)/sgrac_vtk_field_io.f90 generic.o
	$(FC) $(FFLAGS) -c $<

sgrac_velocity.o: $(SRC)/sgrac_velocity.f90 generic.o forparse.o sgrac_vtk_field_io.o
	$(FC) $(FFLAGS) -c $<

clean:
	rm -f *.o *.mod $(EXE)
