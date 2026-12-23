#=======================================================================
#  Makefile: "make" builds the program boutnp
#=======================================================================
#  h5pfc is the compiler wrapper of parallel HDF5 (it calls mpif90).
#  All reals are explicitly double precision (kind dp in param.F90): no
#  flag such as -r8 or -fdefault-real-8 is needed. All run options are
#  in input.nml.

FC = h5pfc
FFLAGS = -O3 -march=native -fallow-argument-mismatch
#  one MPI process per core is the usual choice; for threads as well:
#FFLAGS += -fopenmp
#  to look for errors:
#FFLAGS = -O0 -g -fbacktrace -fcheck=all -ffpe-trap=invalid,zero,overflow -fallow-argument-mismatch
#  Intel compiler:
#FFLAGS = -O3 -xHost

LIBS = -lfftw3 -llapack -lblas
#  Intel MKL (with FFTW):
#LIBS = -lfftw3 -lmkl_intel_lp64 -lmkl_sequential -lmkl_core

PROGRAM = boutnp

MODULES = param.o

OBJECTS = main.o ReadInputFile.o InitArrays.o OpenLogs.o QuitRoutine.o \
          mpi_routines.o matrix_transpose.o HdfRoutines.o \
          InitTimeMarchScheme.o CreateGrid.o InitPressureSolver.o \
          SetTempBCs.o CreateInitialConditions.o \
          ReadFlowField.o InterpolateGrid.o WriteFlowField.o \
          TimeMarcher.o \
          ExplicitTermsQT.o ExplicitTermsQR.o ExplicitTermsQZ.o \
          ExplicitTermsTemp.o \
          ImplicitAndUpdateQT.o ImplicitAndUpdateQR.o \
          ImplicitAndUpdateQZ.o ImplicitAndUpdateTemp.o \
          SolveImpEqnUpdate_QT.o SolveImpEqnUpdate_QR.o \
          SolveImpEqnUpdate_QZ.o SolveImpEqnUpdate_Temp.o \
          TridiagSolvers.o \
          CalcLocalDivergence.o SolvePressureCorrection.o \
          CorrectVelocity.o CorrectPressure.o \
          CalcMaxCFL.o CheckMaxVel.o CheckDivergence.o WriteLogs.o \
          GlobalQuantities.o CalcPlateNu.o CalcDissipationNu.o \
          StatRoutines.o SlabDump.o Dump3DFiles.o

$(PROGRAM): $(MODULES) $(OBJECTS)
	$(FC) $(FFLAGS) $(MODULES) $(OBJECTS) $(LIBS) -o $@

param.o: param.F90
	$(FC) $(FFLAGS) -c $<

%.o: %.F90 $(MODULES)
	$(FC) $(FFLAGS) -c $<

clean:
	rm -f *.o *.mod $(PROGRAM)

.PHONY: clean
