################################################################################
# MAKEFILE - Just edit if you know what you are doing!! 
################################################################################

# Directory of MUMPS library
topdir = ./MUMPS
libdir = $(topdir)/lib

# Compiler
FC = mpif90 
include $(topdir)/Makefile.inc

LIBMUMPS_COMMON = $(libdir)/libmumps_common$(PLAT)$(LIBEXT)

LIBDMUMPS = $(libdir)/libdmumps$(PLAT)$(LIBEXT) $(LIBMUMPS_COMMON)

# GNU solver profiles. Keep these in sync with the CMake BESLE target.
PROFILE ?= Release
ifeq ($(PROFILE),Release)
  OPTF = -O3
else ifeq ($(PROFILE),Debug)
  OPTF = -g -O0 -Wall -fcheck=bounds -fbacktrace -finit-real=snan \
         -finit-integer=-99999 -ffpe-trap=invalid,zero,overflow
else
  $(error PROFILE must be Release or Debug)
endif
FCFLAGS = -fopenmp -fimplicit-none -Waliasing -Wsurprising -fPIC -fno-range-check \
          -Dintel_ -DALLOW_NON_INIT -fno-fast-math -ffp-contract=off

# List of executables to be built 
PROGRAMS = BESLE

# "make" builds all
all: $(PROGRAMS) move
recompile: move_back $(PROGRAMS) move2
fix: $(PROGRAMS) move2

# Explicit prerequisites also matter when GNU Make considers the program
# object before the other prerequisites of the implicit link rule.
SOLVER_OBJECTS = Global_variables.o Model_inputs.o Set_parameters.o BESLE_MPI.o \
  Global_functions.o Input.o Failure_Analysis.o Discretization.o BC_Module.o \
  Int_points.o Fourier_Coefficients.o DRM.o Comp_H_G.o Vectors_b.o \
  General_Matrices.o General_Sparce_Vectors.o Module_Solver.o Response_D_T.o \
  Response_S_S.o Homogenization.o Output.o

Model_inputs.o Input.o Response_D_T.o: Global_variables.o
Set_parameters.o: Model_inputs.o
Global_functions.o: BESLE_MPI.o Global_variables.o
BC_Module.o Failure_Analysis.o Int_points.o Fourier_Coefficients.o DRM.o \
  Module_Solver.o Response_S_S.o Homogenization.o Output.o: Global_functions.o
Discretization.o: Set_parameters.o Failure_Analysis.o
Comp_H_G.o: Fourier_Coefficients.o DRM.o
Vectors_b.o: BC_Module.o
General_Matrices.o General_Sparce_Vectors.o: Vectors_b.o
BESLE.o: $(SOLVER_OBJECTS) src/Static_front.inc
BESLE: $(SOLVER_OBJECTS)

# Building prog from prog.o; $^ (GNU extension) is
%: %.o
	@echo ' '
	@echo 'Building target: $@'
	@echo 'Invoking: GNU Fortran Linker'
	$(FC) $(FCFLAGS) -o $@ $(OPTF) $^ $(LIBDMUMPS) $(LORDERINGS) $(LIBS) $(LIBBLAS) $(LIBOTHERS) 
	@echo 'Finished building target: $@'
	@echo ' '
	
# Rebuild all objects when switching profiles, including on recompile.
.besle-profile-$(PROFILE): Makefile
	rm -f .besle-profile-Release .besle-profile-Debug
	touch $@

%.o: src/%.f90 .besle-profile-$(PROFILE)
	@echo ' '
	@echo 'Building file: $<'
	@echo 'Invoking: GNU Fortran Compiler'
	$(FC) $(FCFLAGS) $(OPTF) -I. -I$(topdir)/include -I$(topdir)/src -c $< 
	@echo 'Finished building: $<'
	@echo ' '


	
# Utility targets
.PHONY: clean veryclean

move:
	mkdir ./OOC
	mkdir ./obj
	mkdir ./Results
	mv *.mod obj/
	mv *.o obj/

move2:
	mv *.mod obj/
	mv *.o obj/
	rm -f ./OOC/mumps*

move_back:
	mv obj/*.mod ./
	mv obj/*.o ./ 

clean:
	rm -f .besle-profile-Release .besle-profile-Debug
	rm -rf obj Results OOC 
	rm -f *.o *.mod *.MOD $(PROGRAMS) 
