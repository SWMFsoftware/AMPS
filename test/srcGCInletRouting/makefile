SHELL = /bin/sh

DEFAULT_TARGET : lib

include ../../Makefile.conf

lib : main_lib.o
	ar -rc mainlib.a main_lib.o

amps : main.o
	ar -rc main.a main.o
