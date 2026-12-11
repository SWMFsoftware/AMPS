SHELL =/bin/sh

DEFAULT_TARGET : lib  

include ../../Makefile.conf

MAINLIBOBJ = Mars.o MarsBackgroundAtmosphereFox.o BackgroundAtmosphere.o Runtime.o RateCoefficient.o SourceCache.o SourceBalance.o O/Oxygen.o C/Carbon.o C/Recombination.o C/Tables.o
MAINOBJ = main.o

# AMPS copies these directories into build/main. Hot C data are runtime
# tables named in the input deck, so no data file is a build dependency.
Runtime.o Mars.o BackgroundAtmosphere.o SourceCache.o SourceBalance.o main.o O/Oxygen.o C/Carbon.o C/Recombination.o: Runtime.h Mars.h RateCoefficient.h C/Carbon.h
RateCoefficient.o: RateCoefficient.h
C/Tables.o C/Carbon.o: C/Tables.h
C/Carbon.o: C/PhotonSpectrum.h C/EIDSpectrum.h C/CollisionCO.h C/CollisionCCO2.h
$(MAINLIBOBJ) $(MAINOBJ): MTGCM.h m-gitm.h AtmospherePoint.h

lib : $(MAINLIBOBJ)
	ar -rc mainlib.a $(MAINLIBOBJ)
	@echo "Target 'main' is done." 

amps : $(MAINOBJ) 
	ar -rc main.a $(MAINOBJ)

