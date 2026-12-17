FC = gfortran
FFLAGS ?= -O2 -Wall -Wextra -fcheck=all -fbacktrace
TRILAT_SRC ?= /home/herrero/Atelier/mesh/trilat-time/src
SUPPORT_SRC = ../sgrac_slip_support/src
FORPARSE_SRC = ../sgrac_slip_smooth/src
BIN_DIR ?= ../bin
EXE = $(BIN_DIR)/sgrac-time

KERNEL = generic.o lists.o LAT_mesh.o LAT_time.o time_debug.o time.o
OBJS = $(KERNEL) forparse.o sgrac_vtk_field_io.o sgrac_time.o

.PHONY: all clean
all: $(EXE)

$(EXE): $(OBJS) | $(BIN_DIR)
	$(FC) $(FFLAGS) -o $@ $(OBJS)

$(BIN_DIR) build:
	mkdir -p $@

# gfortran unit 0 is stderr. Adapt diagnostic writes and failure statuses in
# build-local sources, including the kernel's unconditional startup message.
build/%.f90: $(TRILAT_SRC)/%.f90 Makefile | build
	sed -E 's/write([[:space:]]*)\([[:space:]]*\*[[:space:]]*,/write\1(0,/Ig; s/([[:space:]])stop([[:space:]]*["\x27])/\1error stop\2/I; s/^([[:space:]]*stop)[[:space:]]*$$/\1 1/I' $< > $@

$(KERNEL): %.o: build/%.f90
	$(FC) $(FFLAGS) -c $<

lists.o time_debug.o: generic.o
LAT_mesh.o: generic.o lists.o
LAT_time.o: generic.o LAT_mesh.o
time.o: generic.o lists.o LAT_mesh.o LAT_time.o time_debug.o

forparse.o: $(FORPARSE_SRC)/forparse.f90
	$(FC) $(FFLAGS) -c $<

sgrac_vtk_field_io.o: $(SUPPORT_SRC)/sgrac_vtk_field_io.f90 generic.o
	$(FC) $(FFLAGS) -c $<

sgrac_time.o: src/sgrac_time.f90 $(KERNEL) forparse.o sgrac_vtk_field_io.o
	$(FC) $(FFLAGS) -c $<

clean:
	rm -f *.o *.mod $(EXE) $(KERNEL:%.o=build/%.f90)
