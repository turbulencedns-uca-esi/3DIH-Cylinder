
#=====================================================
# Note: use -C=all to catch array out of bounds errors
#============================================================================ 
# Compiler options -qrealsize=8
#============================================================================
#FC = mpif90 -Ofast -cpp -Wall -fdefault-real-8 -fbounds-check -fdefault-double-8 -fopenmp
FC = h5pfc -O3 -cpp -fdefault-real-8 -fdefault-double-8 -fno-openmp  -fallow-argument-mismatch

#FC = h5pfc -O3 -qautodbl=dbl4 -qwarn64 -qtune=auto -qfixed=72
#FC += -qarch=auto -qstrict -WF,-qfpp -compiler xlf90_r -qsmp=noomp
#FC = h5pfc -O0 -qautodbl=dbl4 -qwarn64 -qtune=auto -qfixed=72
#FC += -qarch=auto -qstrict -WF,-qfpp -compiler xlf90_r -qsmp=noomp -g
#FC = mpfort -qautodbl=dbl4 -qwarn64 -O0 -qstrict -WF,-qfpp -compiler xlf90_r -qfixed=72
#FC += -g -qfullpath -qlinedebug -qtbtable -qsmp=noomp -WF,-DDEBUG 
#FC += -WF,-DMPI, -WF,-DLIBM
#FC += -WF,-DSTATS -WF,-DBALANCE
#FC += -WF,-DDEBUG
#FC = ftn -h noomp -O3 -hfp3 -s real64 -eZ
FC += -DSTATS -DBALANCE -DFLUCT
FC += -DMPI
FC += -DSTATS2
#FC += -DDEBUG
#FC += -K trap=fp,inv

#=======================================================================
# Library
#======================================================================
#LINKS = -lfftw3 -lessl -llapack -lhdf5_fortran -lhdf5 -lgpfs -lz
#LINKS = -L/usr/local/lib -llapack -lblas -lfftw3 -L/Users/evdp/Documents/Codes/libs/hdf5/lib -hdf5 -hdf5_fortran
LINKS = -llapack -lblas -lfftw3
#LINKS = -lfftw3 -lmkl_intel_lp64 -lmkl_sequential -lmkl_core
#============================================================================ 
# make PROGRAM   
#============================================================================

PROGRAM = boutnp

OBJECTS = cfl.o coetar.o continua.o cordin.o densbo.o densmc.o \
          divg.o divgck.o gcurv.o hdnl1.o hdnl2.o hdnl3.o \
          hdnlro.o indic.o inirea.o initia.o inqpr.o invtr1.o \
          invtr2.o invtr3.o invtrro.o matrix_transpose.o meshes.o \
          mpi_routines.o ntrvb_line.o openfi.o outh.o outpf.o \
          papero.o param.o phcalcTP.o prcalc.o radialgrid.o solq1i.o \
          solq1j.o solq1k.o solq2i.o solq2j.o solq2k.o solq3i.o \
          solq3j.o solq3k.o solroi.o solroj.o solrok.o \
          tripvmy_line.o tsch.o updvp.o vmaxv.o wson.o \
          stst.o balance.o phiniTP_intel.o interp.o stst2.o mkmov.o inimov.o

MODULES = param.o
#============================================================================ 
# Linking    
#============================================================================

$(PROGRAM) : $(OBJECTS)
	$(FC) $(OBJECTS) $(LINKS) -o $@

#============================================================================
#  Dependencies
#============================================================================

param.o:   param.F 
	$(FC) -c $(OP_COMP) param.F

%.o:   %.F $(MODULES)
	$(FC) -c $(OP_COMP) $< 
        

#============================================================================
#  Clean up
#============================================================================

clean :
	rm *.o 
	rm *.i

