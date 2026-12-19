SHELL =/bin/sh

DEFAULT_TARGET : lib  

include ../../Makefile.conf

MAINLIBOBJ = main_lib.o Orbiter.o BoundaryInjection.o SurfaceDataOrbiter.o ParticleInjection.o OrbiterRuntimeInput.o OrbiterMaterialInput.o PlateScatteringTest.o ForceRecord.o FacetForces.o
MAINOBJ = main.o

lib : $(MAINLIBOBJ)
	ar -rc mainlib.a $(MAINLIBOBJ)
	@echo "Target 'main' is done." 

amps : $(MAINOBJ) 
	ar -rc main.a $(MAINOBJ)

