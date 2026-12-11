SHELL =/bin/sh

DEFAULT_TARGET : lib  

include ../../Makefile.conf

MAINLIBOBJ = Mars.o MarsBackgroundAtmosphereFox.o BackgroundAtmosphere.o Runtime.o RateCoefficient.o SourceCache.o O/Oxygen.o C/Carbon.o C/Recombination.o C/EID1561.o C/EID1657.o
MAINOBJ = main.o

# AMPS copies these directories into build/main. Native C tables are staged
# ahead of configuration and need to invalidate their dependent objects.
Runtime.o Mars.o BackgroundAtmosphere.o SourceCache.o main.o O/Oxygen.o C/Carbon.o C/Recombination.o: Runtime.h Mars.h RateCoefficient.h
RateCoefficient.o: RateCoefficient.h
$(MAINLIBOBJ) $(MAINOBJ): MTGCM.h m-gitm.h
C/Carbon.o: $(wildcard C/data/native/*.h)
C/EID1561.o: C/Carbon.h $(wildcard C/data/native/1561/*)
C/EID1657.o: C/Carbon.h $(wildcard C/data/native/1657/*)

lib : $(MAINLIBOBJ)
	ar -rc mainlib.a $(MAINLIBOBJ)
	@echo "Target 'main' is done." 

amps : $(MAINOBJ) 
	ar -rc main.a $(MAINOBJ)

