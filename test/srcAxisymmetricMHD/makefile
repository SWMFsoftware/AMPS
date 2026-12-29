# test/srcAxisymmetricMHD/makefile -- the AMPS test application
# test/axisymmetric-mhd: the stand-alone tests of the axisymmetric ideal-MHD
# library (src/models/axisymmetric_mhd), built the AMPS way, without CMake.
#
# What it is
#   The makefile that every AMPS application has, with the two targets the
#   top Makefile of AMPS calls in the copy of this directory, build/main:
#     lib    main_lib.o -> mainlib.a, the application's part of libAMPS.a.
#            It also runs the library's own makefile, which builds the
#            library, its programs (amhd-run, amhd-inspect, amhd-receipt),
#            the independent references and every test program.
#     amps   main.o -> main.a, from which the top Makefile links the
#            executable `amps`: the runner of the library's tests (main.cpp).
#   and two goals that only the nightly script calls (nightly.sh, tier T0):
#     mhd-library-no-sun     the library without its solar part
#                            (AMHD_SOLAR=0), in build/main/axisymmetric_mhd_no_sun
#     mhd-library-sanitize   the library with the address and undefined-
#                            behaviour sanitizers (AMHD_BUILD_TYPE=Debug
#                            AMHD_SANITIZE=1), in
#                            build/main/axisymmetric_mhd_sanitize
#   (DECISIONS.md items 49, 50, 54 and 61 of the library;
#   NIGHTLY_TEST_PROPOSAL_v1.md, sections 3.1 and 3.2, steps N3 and N4.)
#
# Use (from the AMPS root)
#   ./Config.pl -application=test/axisymmetric-mhd -spice-path=nospice -spice-kernels=nospice
#   make -j 8 amps
#   ./amps --list                       (the build is build/main/axisymmetric_mhd)
#   ./amps --group general --jobs 4
#   make -C build/main mhd-library-no-sun     (after `make amps`)
#   ./amps --build build/main/axisymmetric_mhd_no_sun --list
#   sh test/srcAxisymmetricMHD/nightly.sh <new directory> <jobs>   (what the nightly runs)
#
# How the library is built here, and why
#   Sources      compiled where they are, in src/models/axisymmetric_mhd, and
#                not from the copy that the AMPS configuration makes in
#                build/models: the macro checker of AMPS rewrites files of
#                that copy, and the library records the digest of its
#                sources.  Nothing is written into the source directory.
#   Build tree   build/main/axisymmetric_mhd (below the copy of this
#                directory), with the layout the library's makefile
#                describes.  `make clean` of AMPS removes it with build/.
#   Compiler     the C++ compiler of the AMPS configuration, COMPILE.mpicxx of
#                Makefile.conf.
#   Flags        the library's own fixed set (-std=c++17 -O3 -fno-fast-math
#                -ffp-contract=off, warnings as errors; see the head of the
#                library's makefile).  No compile option of the application
#                is passed on: SEARCH_C, FLAGC and the options given to
#                Config.pl do not reach the library, so that an option of AMPS
#                cannot change the solver's arithmetic.
#   Variant      `lib` makes the default build only: with the solar part,
#                Release, without sanitizers.  The goals mhd-library-no-sun
#                and mhd-library-sanitize make the other two variants, each
#                in its own tree beside it, with the same compiler; they are
#                not part of `lib` or `amps`, so that `make amps` takes as
#                long as before.
#   Parallelism  the library's makefile is started with $(MAKE), so it shares
#                the job slots of `make -j N amps`.
#   A variable of the library's makefile given on the command line of the AMPS
#   make, such as AMHD_VERBOSE=1, reaches it.  AMHD_BUILD and AMHD_CXX are set
#   here and cannot be given that way.
#
# What the executable `amps` is
#   main.cpp alone.  It is linked with libAMPS.a, as every application is,
#   and uses nothing of it.  The test programs stay separate programs that
#   `amps` starts: several tests judge what amhd-run and amhd-inspect do, the
#   independent references must contain no solver code, and one test proves
#   that the reader of the archive links without the writer.
#
# Failure behaviour
#   If the library or its makefile is not where it is expected, make stops
#   with a message before anything is built.  A failure of the library's
#   makefile (a compiler warning is an error there) fails the target `lib`,
#   and so `make amps`.
#
# Requires GNU make (the library's makefile needs 3.81 or later).

SHELL = /bin/sh

DEFAULT_TARGET: lib

include ../../Makefile.conf

# ---------------------------------------------------------------------------
# Places.  This makefile is used in <AMPS root>/<working source directory>/main,
# as the line `include ../../Makefile.conf` above already assumes.
# ---------------------------------------------------------------------------
# The AMPS root.
MHDTEST_ROOT := $(abspath $(CURDIR)/../..)
# The library, in the source tree.
MHDTEST_LIBRARY := $(MHDTEST_ROOT)/src/models/axisymmetric_mhd
# The build tree of the library; the runner is given this directory (--build).
MHDTEST_TREE := $(CURDIR)/axisymmetric_mhd

ifeq ($(wildcard $(MHDTEST_LIBRARY)/makefile),)
$(error the makefile of the axisymmetric MHD library is not at $(MHDTEST_LIBRARY)/makefile; this makefile must be used in <AMPS root>/build/main)
endif

MAINLIBOBJ = main_lib.o
MAINOBJ = main.o

# The build trees of the two other variants (see "Variant" above).
MHDTEST_TREE_NO_SUN := $(CURDIR)/axisymmetric_mhd_no_sun
MHDTEST_TREE_SANITIZE := $(CURDIR)/axisymmetric_mhd_sanitize

.PHONY: mhd-library mhd-library-no-sun mhd-library-sanitize

# The application's part of libAMPS.a, and the library with all its programs.
lib: $(MAINLIBOBJ) mhd-library
	ar -rc mainlib.a $(MAINLIBOBJ)
	@echo "Target 'lib' is done."

# The library's own makefile.  Its goal is `all`.  Only the two variables
# named here are set; everything else has the default of that makefile.
mhd-library:
	+$(MAKE) -f $(MHDTEST_LIBRARY)/makefile AMHD_BUILD=$(MHDTEST_TREE) AMHD_CXX="$(COMPILE.mpicxx)"

# The library without its solar part (tier T0 of the nightly).  The runner
# lists this build without the solar tests.
mhd-library-no-sun:
	+$(MAKE) -f $(MHDTEST_LIBRARY)/makefile AMHD_BUILD=$(MHDTEST_TREE_NO_SUN) AMHD_CXX="$(COMPILE.mpicxx)" AMHD_SOLAR=0

# The library with the sanitizers (tier T0 of the nightly; the runner's tier
# nightly-sanitizer runs the groups general and bounded on it).  Debug (-g,
# no -O3), as the sanitized build of step N6 was made (DECISIONS.md item 61):
# the cylindrical reference is then compiled -O1 with range-checked arrays.
# The solar part is kept (AMHD_SOLAR keeps its default, 1).
mhd-library-sanitize:
	+$(MAKE) -f $(MHDTEST_LIBRARY)/makefile AMHD_BUILD=$(MHDTEST_TREE_SANITIZE) AMHD_CXX="$(COMPILE.mpicxx)" AMHD_BUILD_TYPE=Debug AMHD_SANITIZE=1

# The runner.  The top Makefile links build/main/main.a into `amps`.
amps: $(MAINOBJ)
	ar -rc main.a $(MAINOBJ)
	@echo "Target 'amps' is done."
