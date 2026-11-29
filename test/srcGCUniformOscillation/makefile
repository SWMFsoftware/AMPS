SHELL =/bin/sh

DEFAULT_TARGET : lib  

include ../../Makefile.conf

MAINLIBOBJ = main_lib.o 

MAINOBJ = main.o

# GCV-05 v3 (README section 21.8): compile the SOLVER-API ADAPTER of main.cpp if the pic.h of this build declares the
# Phase-1b ECSIM linear-solver settings (class cLinearSolverSettings, src/pic/ecsim/README.md section 5), else not
# (a v3 parameter file is then refused at run time).  This directory is <build>/main; pic.h is in <build>/pic.
GCV05_ECSIM_SOLVER_API := $(shell grep -q "class cLinearSolverSettings" ../pic/pic.h 2>/dev/null && echo 1 || echo 0)
main.o: FLAGC_EXTRA += -DGCV05_ECSIM_SOLVER_API=$(GCV05_ECSIM_SOLVER_API)

lib : $(MAINLIBOBJ)
	ar -rc mainlib.a $(MAINLIBOBJ)
	@echo "Target 'main' is done." 

amps : $(MAINOBJ) 
	ar -rc main.a $(MAINOBJ)

