// test/srcAxisymmetricMHD/main_lib.cpp -- the library part of the AMPS test
// application test/axisymmetric-mhd.
//
// Every AMPS application has a main_lib.cpp: the top Makefile of AMPS builds
// it into build/main/mainlib.a (target `lib`) and starts libAMPS.a from that
// archive.  This application has no model code of its own in the AMPS core:
// its executable `amps` is the runner of the stand-alone tests of the
// axisymmetric ideal-MHD library (main.cpp), which uses nothing of AMPS, and
// the library itself is built by its own makefile (see the makefile here).
//
// The one variable below only keeps the standard layout of an application:
// it gives the archive an object with a symbol.  Nothing reads it.
namespace AMPSAxisymmetricMHDTests {
int ApplicationArchiveAnchor = 0;
}
