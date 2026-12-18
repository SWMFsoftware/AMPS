SHELL = /bin/sh
.DEFAULT_GOAL := lib

include ../../Makefile.conf

# The top-level AMPS build copies mainlib.a before adding the shared
# PIC objects. The lunar driver supplies its entry point through main.a.
.PHONY: lib amps
lib: mainlib.a
amps: main.a

mainlib.a:
	$(AR) $@

main.a: main.o
	$(AR) $@ $^

# Track changes to the shared wind adapter as well as local headers.
main.o: FLAGC_EXTRA += -MMD -MP
-include main.d
