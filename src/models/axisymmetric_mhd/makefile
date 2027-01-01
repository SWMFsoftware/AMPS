# makefile -- plain-make build of the AMPS axisymmetric ideal-MHD library.
#
# What it is
#   The build of the library, written for GNU make: every static library,
#   every program (amhd-run, amhd-inspect, amhd-receipt, the independent
#   references and all test programs) and every header check, each with the
#   sources, definitions, include directories and compiler flags that the
#   former CMake build gave it.  It was added so that the library can be
#   built by the AMPS make build, without CMake (DECISIONS.md items 49 and 50;
#   NIGHTLY_TEST_PROPOSAL_v1.md, step N1).  Since the retirement of CMake
#   (DECISIONS.md item 59, step N6) it is the only build; the CMake files can
#   be read in commit a048540.  It builds; it runs no test: the runner of the
#   AMPS test application (test/srcAxisymmetricMHD/main.cpp) runs the tests of
#   tests/test_table.txt.
#
# Use
#   make -f <library>/makefile AMHD_BUILD=<build directory> [-j N] [goal ...]
#
#   Nothing is ever written into the source tree: AMHD_BUILD is required and
#   must lie outside the library.  The build tree has the layout of a CMake
#   build tree, so that a program is found in the same place:
#     <build>/amhd-run, <build>/amhd-test-*      programs of the library
#     <build>/archive/, <build>/reference/...    programs of the sub-packages
#     <build>/lib*.a, <build>/<package>/lib*.a   static libraries
#     <build>/obj/<target>/<source>.o            objects, one directory per target
#     <build>/generated/amps_mhd/source_identity.hpp   identity of the sources
#     <build>/identity/                          digests and the configuration stamp
#
# Goals
#   all (default)   everything
#   libraries       the static libraries only
#   <target name>   one library, program or header check, e.g. amhd-run
#   print-build     one line per target: flags, definitions, include
#                   directories, sources and libraries (a diagnostic; step
#                   N1 compared it with the CMake build)
#   clean           removes the files this makefile creates, and nothing else
#   help            this text in short
#
# Configuration (make variables; every one is recorded in
# <build>/identity/build_config.txt, and a change of any rebuilds everything)
#   AMHD_BUILD                 build directory (required)
#   AMHD_CXX                   C++17 compiler command            [c++; with
#                              AMHD_MPI=1: mpicxx]
#   AMHD_BUILD_TYPE            Release: -O3 -DNDEBUG; Debug: -g  [Release]
#   AMHD_SOLAR                 1: with the solar problem packs of part 2,
#                              stage B; 0: without any solar code        [1]
#   AMHD_SANITIZE              1: address and undefined-behaviour
#                              sanitizers, compile and link              [0]
#   AMHD_REFERENCE_OPT_FLAG    optimisation of the references            [-O2]
#   AMHD_CYLINDRICAL_OPT_FLAG  optimisation of the cylindrical reference
#                              [-O3; -O1 in a Debug build]
#   AMHD_LDLIBS                appended to every link line, e.g.
#                              -lstdc++fs for GCC 8                      []
#   AMHD_AR, AMHD_RANLIB       archiver                          [ar, ranlib]
#   AMHD_GIT                   git program, for the revision     [git]
#   AMHD_SHA256                SHA-256 program                   [sha256sum,
#                              else "shasum -a 256"]
#   AMHD_VERBOSE               1: show every command             [0]
#   AMHD_MPI                   1: with the library amhd_mpi (mpi/), and
#                              amhd-run as an MPI program; AMHD_CXX must be
#                              an MPI compiler wrapper.  Development only:
#                              runs on several processes qualify nothing
#                              (DECISIONS.md items 65 and 79).  0: no file
#                              of the build names MPI                    [0]
#
# Fixed, not configurable (proposal A2: reproducible arithmetic)
#   -std=c++17 without extensions; -Wall -Wextra -Werror -pedantic;
#   -fno-fast-math -ffp-contract=off (binary64, no fused multiply-add).
#
# Failure behaviour
#   A wrong or missing variable stops make with a message before anything is
#   built.  A compiler warning is an error.  A file that cannot be hashed
#   stops the build.  A library that is not named in AMHD_LINK_ORDER stops
#   make, so that it cannot be left out of a link line unnoticed.
#
# Requires GNU make 3.81 or later and a POSIX shell with find, sed, sort, tr,
# xargs, cmp, cp and printf.

.SUFFIXES:
.DELETE_ON_ERROR:
MAKEFLAGS += --no-builtin-rules
SHELL := /bin/sh
.DEFAULT_GOAL := all

# The library root: the directory of this file.  Sources are compiled by
# their absolute path, as in the CMake build, so that a file name that a
# program prints is the same in both builds.
AMHD_MAKEFILE := $(abspath $(lastword $(MAKEFILE_LIST)))
AMHD_SRC := $(patsubst %/,%,$(dir $(AMHD_MAKEFILE)))

.PHONY: all libraries print-build clean help FORCE
FORCE:

help:
	@echo "Axisymmetric MHD library, make build."
	@echo "  make -f $(AMHD_MAKEFILE) AMHD_BUILD=<build directory> [-j N] [goal]"
	@echo "Goals: all (default), libraries, <target name>, print-build, clean, help."
	@echo "Variables: AMHD_BUILD (required), AMHD_CXX [c++], AMHD_BUILD_TYPE [Release|Debug],"
	@echo "  AMHD_SOLAR [1|0], AMHD_SANITIZE [0|1], AMHD_REFERENCE_OPT_FLAG [-O2],"
	@echo "  AMHD_CYLINDRICAL_OPT_FLAG [-O3], AMHD_LDLIBS [], AMHD_VERBOSE [0|1],"
	@echo "  AMHD_MPI [0|1] (1: AMHD_CXX is an MPI compiler, [mpicxx])."
	@echo "The head of the makefile describes each of them."

# Everything below needs a build directory; `make help` alone does not.
ifneq ($(if $(MAKECMDGOALS),$(filter-out help,$(MAKECMDGOALS)),all),)

# ---------------------------------------------------------------------------
# Configuration and its checks
# ---------------------------------------------------------------------------
AMHD_BUILD ?=
AMHD_MPI ?= 0
ifeq ($(strip $(AMHD_MPI)),1)
AMHD_CXX ?= mpicxx
else
AMHD_CXX ?= c++
endif
AMHD_AR ?= ar
AMHD_RANLIB ?= ranlib
AMHD_GIT ?= git
AMHD_BUILD_TYPE ?= Release
AMHD_SOLAR ?= 1
AMHD_SANITIZE ?= 0
AMHD_VERBOSE ?= 0
AMHD_REFERENCE_OPT_FLAG ?= -O2
AMHD_LDLIBS ?=
ifeq ($(origin AMHD_SHA256),undefined)
AMHD_SHA256 := $(shell if command -v sha256sum >/dev/null 2>&1; then echo sha256sum; else echo "shasum -a 256"; fi)
endif

# $(call amhd_require_01,<variable name>): the variable must be 0 or 1.
amhd_require_01 = $(if $(and $(filter 1,$(words $($(1)))),$(filter 0 1,$($(1)))),,$(error $(1) must be 0 or 1; it is "$($(1))"))
$(call amhd_require_01,AMHD_SOLAR)
$(call amhd_require_01,AMHD_SANITIZE)
$(call amhd_require_01,AMHD_MPI)
$(call amhd_require_01,AMHD_VERBOSE)

ifeq ($(AMHD_MPI),1)
# The two names keep the C++ classes of MPI-2, which the library does not use
# and which do not compile without warnings, out of the MPI header.
AMHD_MPI_DEFS := -DOMPI_SKIP_MPICXX -DMPICH_SKIP_MPICXX
ifneq ($(shell printf '\043include <mpi.h>\nint main() { return 0; }\n' | $(AMHD_CXX) $(AMHD_MPI_DEFS) -x c++ -fsyntax-only - >/dev/null 2>&1 && echo yes),yes)
$(error AMHD_MPI=1 needs an MPI compiler: "$(AMHD_CXX)" does not find <mpi.h>; give one, e.g. AMHD_CXX=mpicxx)
endif
endif
ifeq ($(filter Release Debug,$(AMHD_BUILD_TYPE)),)
$(error AMHD_BUILD_TYPE must be Release or Debug; it is "$(AMHD_BUILD_TYPE)")
endif
ifeq ($(strip $(AMHD_BUILD)),)
$(error AMHD_BUILD is not set: give the build directory, e.g. make -f $(AMHD_MAKEFILE) AMHD_BUILD=/path/to/build)
endif
ifneq ($(words $(AMHD_BUILD)),1)
$(error AMHD_BUILD must not contain blanks; it is "$(AMHD_BUILD)")
endif
# The build directory, absolute.  (Every name of this file begins with AMHD_
# or amhd_, or is an attribute of a target, so that a variable given to an
# outer make cannot take the place of one.)
AMHD_B := $(abspath $(AMHD_BUILD))
ifneq ($(words $(AMHD_SRC)),1)
$(error the path of the library must not contain blanks; it is "$(AMHD_SRC)")
endif
ifneq ($(filter $(AMHD_SRC) $(AMHD_SRC)/%,$(AMHD_B)),)
$(error AMHD_BUILD ($(AMHD_B)) lies inside the library ($(AMHD_SRC)): nothing may be written into the source tree)
endif

# Build type, as CMake's CMAKE_CXX_FLAGS_RELEASE and CMAKE_CXX_FLAGS_DEBUG.
AMHD_TYPE_FLAGS.Release := -O3 -DNDEBUG
AMHD_TYPE_FLAGS.Debug := -g
AMHD_TYPE_FLAGS := $(AMHD_TYPE_FLAGS.$(AMHD_BUILD_TYPE))
# The cylindrical reference: -O3 as its brief requires; -O1 and range-checked
# array access in a Debug build, so that the sanitized tests finish in
# reasonable time (as reference/cylindrical/CMakeLists.txt had it; commit
# a048540).
ifeq ($(AMHD_BUILD_TYPE),Debug)
AMHD_CYLINDRICAL_OPT_FLAG ?= -O1
AMHD_DEFS.cylindrical := -DAMHD_CYLINDRICAL_BOUNDS_CHECK
else
AMHD_CYLINDRICAL_OPT_FLAG ?= -O3
AMHD_DEFS.cylindrical :=
endif
AMHD_DEFS.main :=
AMHD_DEFS.reference :=

# IEEE semantics are required (the references also refuse __FAST_MATH__ at
# compile time).
AMHD_FAST_MATH_SEEN := $(AMHD_CXX) $(AMHD_REFERENCE_OPT_FLAG) $(AMHD_CYLINDRICAL_OPT_FLAG)
ifneq ($(findstring fast-math,$(AMHD_FAST_MATH_SEEN))$(findstring Ofast,$(AMHD_FAST_MATH_SEEN)),)
$(error -ffast-math or -Ofast is given ($(AMHD_FAST_MATH_SEEN)): the library requires IEEE floating-point semantics)
endif

AMHD_WARNINGS := -Wall -Wextra -Werror -pedantic
# Floating point: binary64, no fast-math, no FMA contraction (A2: reproducible
# arithmetic independent of the target's FMA availability).
AMHD_FP := -fno-fast-math -ffp-contract=off
ifeq ($(AMHD_SANITIZE),1)
AMHD_SAN := -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all
else
AMHD_SAN :=
endif
AMHD_STD := -std=c++17

# Three flag sets ("styles"), in the order in which CMake wrote them.  The
# optimisation flag of a reference comes after the build-type flags, so it
# wins.
#   main         the library, the archive layer and their tests
#   reference    the independent references (planar, geometry, radial, solar,
#                manufactured)
#   cylindrical  the independent cylindrical reference
AMHD_FLAGS.main := $(strip $(AMHD_TYPE_FLAGS) $(AMHD_WARNINGS) $(AMHD_FP) $(AMHD_SAN))
AMHD_FLAGS.reference := $(strip $(AMHD_TYPE_FLAGS) $(AMHD_REFERENCE_OPT_FLAG) $(AMHD_WARNINGS) $(AMHD_FP) $(AMHD_SAN))
AMHD_FLAGS.cylindrical := $(strip $(AMHD_TYPE_FLAGS) $(AMHD_CYLINDRICAL_OPT_FLAG) $(AMHD_WARNINGS) $(AMHD_FP) $(AMHD_SAN))
AMHD_LINK_FLAGS := $(strip $(AMHD_TYPE_FLAGS) $(AMHD_SAN))
# Written beside every object: the headers it includes, for the next build.
AMHD_DEPFLAGS := -MMD -MP

ifeq ($(AMHD_VERBOSE),1)
AMHD_Q :=
else
AMHD_Q := @
endif

# Files of the build that describe it.
AMHD_ID := $(AMHD_B)/identity
AMHD_CONFIG_STAMP := $(AMHD_ID)/build_config.txt
AMHD_SOURCE_DIGEST := $(AMHD_ID)/source_tree_digest.txt
AMHD_REFERENCE_DIGEST := $(AMHD_ID)/reference_digest.txt
AMHD_CYLINDRICAL_DIGEST := $(AMHD_ID)/cylindrical_digest.txt
AMHD_GIT_REVISION := $(AMHD_ID)/git_revision.txt
AMHD_GENERATED_DIR := $(AMHD_B)/generated
AMHD_IDENTITY_HEADER := $(AMHD_GENERATED_DIR)/amps_mhd/source_identity.hpp

# ---------------------------------------------------------------------------
# How a target is described
# ---------------------------------------------------------------------------
# Every target T has these variables (paths relative to the library root):
#   T.kind   library | program | check
#   T.dir    its directory in the build tree ("" for the top)
#   T.style  main | reference | cylindrical: the flag set
#   T.src    its sources
#   T.pub    include directories it gives to whatever uses it (CMake: PUBLIC)
#   T.priv   include directories for its own sources only (CMake: PRIVATE)
#   T.deps   the libraries it uses
#   T.defs   its -D definitions
#   T.binc   include directories in the build tree (absolute)
#   T.needs  generated files its objects need before they are compiled
# From these the rules below derive, as CMake does:
#   include directories  its own first, then those of the libraries it uses,
#                        depth first, each once;
#   -pthread             when the archive reader is among the libraries;
#   libraries to link    every library it uses, directly or not, in the order
#                        of AMHD_LINK_ORDER; or, for the few programs that
#                        have it, exactly the list T.linkorder.

# $(call amhd_library,name,dir,style,sources,public include dirs,private include dirs,libraries it uses)
define amhd_library
AMHD_LIBRARIES += $(1)
$(1).kind := library
$(1).dir := $(2)
$(1).style := $(3)
$(1).src := $(4)
$(1).pub := $(5)
$(1).priv := $(6)
$(1).deps := $(7)
$(1).file := $$(call amhd_path,$(2))lib$(1).a
endef

# $(call amhd_program,name,dir,style,sources,private include dirs,libraries,definitions)
define amhd_program
AMHD_PROGRAMS += $(1)
$(1).kind := program
$(1).dir := $(2)
$(1).style := $(3)
$(1).src := $(4)
$(1).pub :=
$(1).priv := $(5)
$(1).deps := $(6)
$(1).defs := $(7)
$(1).file := $$(call amhd_path,$(2))$(1)
endef

# A header check: every public header of a package must compile alone.  One
# translation unit per header is written into <build>/<dir>/header_check/ and
# compiled; nothing is linked.
# $(call amhd_header_check,name,dir,style,include prefix,headers,private include dirs,libraries,second line)
# "second line" is an optional printf format with one %s (the header's name)
# for a second line of the translation unit.
define amhd_header_check
AMHD_CHECKS += $(1)
$(1).kind := check
$(1).dir := $(2)
$(1).style := $(3)
$(1).prefix := $(4)
$(1).headers := $(5)
$(1).pub :=
$(1).priv := $(6)
$(1).deps := $(7)
$(1).tail := $(8)
endef

# <build>/ or <build>/<dir>/
amhd_path = $(AMHD_B)/$(if $(strip $(1)),$(strip $(1))/)
# The words of a list, each once, in the order of first appearance.
amhd_uniq = $(if $(1),$(firstword $(1)) $(call amhd_uniq,$(filter-out $(firstword $(1)),$(1))))
# The public include directories seen through a list of libraries, depth first.
amhd_usage = $(foreach l,$(1),$($(l).pub) $(call amhd_usage,$($(l).deps)))
# A list of libraries with everything they use, directly or not.
amhd_closure = $(sort $(foreach l,$(1),$(l) $(call amhd_closure,$($(l).deps))))

AMHD_LIBRARIES :=
AMHD_PROGRAMS :=
AMHD_CHECKS :=

# Two names that are not files.  amhd_types is the header-only core
# (include/); amhd_threads stands for the thread library that the archive
# reader needs (CMake: Threads::Threads, as the flag -pthread).
amhd_types.pub := include
amhd_types.deps :=
amhd_threads.pub :=
amhd_threads.deps :=

# ---------------------------------------------------------------------------
# Libraries of the solver
# ---------------------------------------------------------------------------
# amhd_common: strict configuration parser, SHA-256, result rows and the byte
# format of a meridian restart.  No solver code.
$(eval $(call amhd_library,amhd_common,,main,\
  src/config.cpp src/sha256.cpp src/result_row.cpp src/meridian_restart.cpp,\
  ,,amhd_types))

# amhd_solver: the face-solver interface and registry, the built-in solvers
# "hll" and "hlld", the flux corrections, the planar finite-volume column and
# the two-dimensional meridian solver with its mesh, induction and audit.
$(eval $(call amhd_library,amhd_solver,,main,\
  src/riemann.cpp src/face_solver.cpp src/solvers/hll.cpp src/solvers/hlld.cpp \
  src/flux_correction.cpp src/corrections/shock_layer.cpp src/planar_column.cpp \
  src/meridian_mesh.cpp src/meridian_induction.cpp src/meridian_solver.cpp \
  src/meridian_audit.cpp,\
  ,src,amhd_types))

# amhd_problems: the planar pack and the non-solar meridian packs.
$(eval $(call amhd_library,amhd_problems,,main,\
  problems/planar/planar.cpp problems/meridian/meridian.cpp,\
  problems/planar/include problems/meridian/include,,amhd_solver))

# amhd_analysis: read-only scoring operators.
$(eval $(call amhd_library,amhd_analysis,,main,\
  analysis/planar_metrics.cpp analysis/characteristics.cpp analysis/ideal_jump.cpp \
  analysis/meridian_tracker.cpp analysis/region_map.cpp analysis/cap_metrics.cpp,\
  analysis/include,,amhd_problems))

# The solar packs `wind` and `cap` of part 2, stage B, and the deck of the
# profile solar-cap-1.  They exist only with AMHD_SOLAR=1, so that a build
# without it contains no solar data at all and the generic library never
# depends on them.
ifeq ($(AMHD_SOLAR),1)
$(eval $(call amhd_library,amhd_problems_solar,,main,\
  problems/solar/solar.cpp,\
  problems/solar/include,,amhd_solver))
$(eval $(call amhd_library,amhd_solar_deck,,main,\
  problems/solar/solar_deck.cpp,\
  ,,amhd_problems_solar amhd_common))
endif

# ---------------------------------------------------------------------------
# Independent references.  They include and link nothing of the solver.
# ---------------------------------------------------------------------------
# reference/: planar jump relations, the gas Riemann problem and the
# Lagrangian piston.
$(eval $(call amhd_library,amhd_reference,reference,reference,\
  reference/src/error.cpp reference/src/planar_jump.cpp reference/src/leading_front.cpp \
  reference/src/gas_riemann.cpp reference/src/lagrangian_piston.cpp \
  reference/src/lagrangian_piston_io.cpp,\
  reference/include,reference/src,))
$(eval $(call amhd_header_check,amhd_reference_header_check,reference,reference,amps_mhd_reference,\
  error units planar_jump gas_riemann lagrangian_piston,\
  reference/include,,))
$(eval $(call amhd_program,amhd-lagrangian-piston,reference,reference,\
  reference/apps/amhd_lagrangian_piston.cpp,,amhd_reference,))
$(eval $(call amhd_program,amhd-reference-check-piston,reference,reference,\
  reference/apps/amhd_reference_check_piston.cpp,,amhd_reference,))
$(foreach t,planar_jump leading_front gas_riemann,\
  $(eval $(call amhd_program,amhd_reference_test_$(t),reference,reference,\
    reference/tests/test_$(t).cpp,reference/tests,amhd_reference,)))
# The Lagrangian piston program records the digest of the reference sources
# and the commit of the checkout in its output (rules further below).
amhd-lagrangian-piston.defs = -DAMHD_REFERENCE_SOURCE_DIGEST=\"$$(cat $(AMHD_REFERENCE_DIGEST))\" -DAMHD_REFERENCE_GIT_REVISION=\"$$(cat $(AMHD_GIT_REVISION))\"
amhd-lagrangian-piston.needs := $(AMHD_REFERENCE_DIGEST) $(AMHD_GIT_REVISION)

# reference/cylindrical/: cylindrical (R, z) calculation of the magnetic ring.
$(eval $(call amhd_library,amhd_reference_cylindrical,reference/cylindrical,cylindrical,\
  reference/cylindrical/src/grid.cpp reference/cylindrical/src/analytic_fields.cpp \
  reference/cylindrical/src/solver.cpp reference/cylindrical/src/ring_problem.cpp \
  reference/cylindrical/src/ring_io.cpp reference/cylindrical/src/linear_ring.cpp,\
  reference/cylindrical/include,,amhd_reference))
$(eval $(call amhd_program,amhd-cylindrical-ring,reference/cylindrical,cylindrical,\
  reference/cylindrical/apps/amhd_cylindrical_ring.cpp,,amhd_reference_cylindrical,))
$(eval $(call amhd_program,amhd-cylindrical-ring-compare,reference/cylindrical,cylindrical,\
  reference/cylindrical/apps/amhd_cylindrical_ring_compare.cpp,,amhd_reference_cylindrical,))
$(foreach t,operators background conservation homologous bessel_mode linear_ring ring,\
  $(eval $(call amhd_program,amhd_reference_cylindrical_test_$(t),reference/cylindrical,cylindrical,\
    reference/cylindrical/tests/test_$(t).cpp,reference/cylindrical/tests,amhd_reference_cylindrical,)))
amhd-cylindrical-ring.defs = -DAMHD_CYLINDRICAL_SOURCE_DIGEST=\"$$(cat $(AMHD_CYLINDRICAL_DIGEST))\" -DAMHD_CYLINDRICAL_GIT_REVISION=\"$$(cat $(AMHD_GIT_REVISION))\"
amhd-cylindrical-ring.needs := $(AMHD_CYLINDRICAL_DIGEST) $(AMHD_GIT_REVISION)

# reference/geometry/: geometry and quadrature oracle of the ring mesh.
$(eval $(call amhd_library,amhd_reference_geometry,reference/geometry,reference,\
  reference/geometry/src/quadrature.cpp reference/geometry/src/ring_measures.cpp \
  reference/geometry/src/ring_integrals.cpp reference/geometry/src/ring_fields.cpp,\
  reference/geometry/include,reference/geometry/src,amhd_reference))
$(eval $(call amhd_header_check,amhd_reference_geometry_header_check,reference/geometry,reference,amps_mhd_reference,\
  ring_quadrature ring_measures ring_integrals ring_fields,\
  reference/geometry/include,amhd_reference,))
$(foreach t,quadrature_engine ring_measures ring_integrals ring_sums flux_function torsional_wave,\
  $(eval $(call amhd_program,amhd_reference_geometry_test_$(t),reference/geometry,reference,\
    reference/geometry/tests/test_$(t).cpp,reference/geometry/tests,amhd_reference_geometry,)))

# The references of part 2, stage B.  They hold the data of the solar
# verification problems, so they exist only with AMHD_SOLAR=1.
#   radial        R1  one-dimensional spherical reference of the pulse response
#   solar         R2  closed forms of the cap driver and its boundary integrals
#                 R4  closed forms of the wind, the static control and the pulse
#   manufactured  R3  manufactured shock and contact surfaces for the tracker
ifeq ($(AMHD_SOLAR),1)
$(eval $(call amhd_library,amhd_reference_radial,reference/radial,reference,\
  reference/radial/src/model.cpp reference/radial/src/solver.cpp \
  reference/radial/src/response.cpp reference/radial/src/response_file.cpp,\
  reference/radial/include,reference/radial/src,amhd_reference))
$(eval $(call amhd_header_check,amhd_reference_radial_header_check,reference/radial,reference,amps_mhd_reference_radial,\
  model solver response response_file,\
  reference/radial/include,amhd_reference,))
$(eval $(call amhd_program,amhd-radial-pulse,reference/radial,reference,\
  reference/radial/apps/amhd_radial_pulse.cpp,,amhd_reference_radial,))
$(foreach t,model closed_form differences equilibrium_drift convergence evaluator \
            response_file pulse_diagnostics program production_ladder,\
  $(eval $(call amhd_program,amhd_reference_radial_test_$(t),reference/radial,reference,\
    reference/radial/tests/test_$(t).cpp,reference/radial/tests,amhd_reference_radial,)))

$(eval $(call amhd_library,amhd_reference_solar,reference/solar,reference,\
  reference/solar/src/solar_core.cpp reference/solar/src/wind_profiles.cpp \
  reference/solar/src/cap_driver.cpp,\
  reference/solar/include,reference/solar/src,amhd_reference))
$(eval $(call amhd_header_check,amhd_reference_solar_header_check,reference/solar,reference,amps_mhd_reference_solar,\
  wind_profiles cap_driver,\
  reference/solar/include,amhd_reference,))
$(foreach t,quadrature constants_profiles wind_cells static_cells pulse cap_window cap_fluxes,\
  $(eval $(call amhd_program,amhd_reference_solar_test_$(t),reference/solar,reference,\
    reference/solar/tests/test_$(t).cpp,reference/solar/tests,amhd_reference_solar,)))

$(eval $(call amhd_library,amhd_reference_manufactured,reference/manufactured,reference,\
  reference/manufactured/src/parameters.cpp reference/manufactured/src/surfaces.cpp \
  reference/manufactured/src/field.cpp reference/manufactured/src/cell_means.cpp,\
  reference/manufactured/include,reference/manufactured/src,amhd_reference))
$(eval $(call amhd_header_check,amhd_reference_manufactured_header_check,reference/manufactured,reference,amps_mhd_reference_manufactured,\
  parameters surfaces field cell_means,\
  reference/manufactured/include,amhd_reference,))
$(foreach t,quadrature geometry jump field cuts variants,\
  $(eval $(call amhd_program,amhd_reference_manufactured_test_$(t),reference/manufactured,reference,\
    reference/manufactured/tests/test_$(t).cpp,reference/manufactured/tests,amhd_reference_manufactured,)))
endif

# ---------------------------------------------------------------------------
# Portable plasma archive (proposal Appendix C): the format codec, the
# read-only reader, the transactional writer and amhd-inspect.  The reader
# depends neither on the writer nor on the solver; amhd-test-archive-reader-only
# is linked with the reader alone to prove it.
# ---------------------------------------------------------------------------
$(eval $(call amhd_library,amhd_archive_codec,archive,main,\
  archive/src/codec.cpp src/sha256.cpp,\
  archive/include,,amhd_types))
$(eval $(call amhd_library,amhd_reader,archive,main,\
  archive/src/reader.cpp,\
  ,,amhd_archive_codec amhd_threads))
$(eval $(call amhd_library,amhd_writer,archive,main,\
  archive/src/writer.cpp,\
  ,,amhd_archive_codec))
$(eval $(call amhd_program,amhd-inspect,archive,main,\
  archive/apps/inspect.cpp archive/apps/replay_ledger.cpp,,amhd_reader,))
$(eval $(call amhd_header_check,amhd_archive_header_check,archive,main,amps_mhd,\
  schema reader writer,\
  archive/include,amhd_types,int amhd_archive_header_check_%s() { return 0; }))
$(eval $(call amhd_program,amhd-archive-make-fixture,archive,main,\
  archive/tests/make_fixture.cpp,,amhd_writer,))
$(foreach t,sha256 codec,\
  $(eval $(call amhd_program,amhd-test-archive-$(t),archive,main,\
    archive/tests/test_$(t).cpp,,amhd_archive_codec,)))
$(foreach t,roundtrip negative coverage transaction inspect,\
  $(eval $(call amhd_program,amhd-test-archive-$(t),archive,main,\
    archive/tests/test_$(t).cpp,,amhd_reader amhd_writer,)))
$(eval $(call amhd_program,amhd-test-archive-reader-only,archive,main,\
  archive/tests/test_reader_only.cpp,,amhd_reader,))
$(eval $(call amhd_program,amhd-test-archive-replay-ledger,archive,main,\
  archive/tests/test_replay_ledger.cpp,,amhd_reader amhd_writer,))

# ---------------------------------------------------------------------------
# Run output and the programs of the library
# ---------------------------------------------------------------------------
# amhd_meridian_output: the restart payload carried in sealed bundles of the
# archive layer.  Glue only; no solver code.
$(eval $(call amhd_library,amhd_meridian_output,,main,\
  src/meridian_output.cpp,\
  ,,amhd_common amhd_writer amhd_reader))
# amhd_meridian_series: the series archive written from a running meridian
# solver.  It joins the solver, the tracker and the writer; it names no
# problem pack.
$(eval $(call amhd_library,amhd_meridian_series,,main,\
  src/meridian_series.cpp,\
  ,,amhd_solver amhd_analysis amhd_writer))

# amhd_mpi: the group of processes on an MPI communicator (mpi/).  The only
# library that includes <mpi.h>; no other library uses it.
ifeq ($(AMHD_MPI),1)
$(eval $(call amhd_library,amhd_mpi,,main,\
  mpi/src/mpi_process_group.cpp,\
  mpi/include,,amhd_types))
amhd_mpi.defs := $(AMHD_MPI_DEFS)
endif

# amhd-run: the planar path (apps/run.cpp), the spherical-meridian path
# (apps/run_meridian.cpp) and, only with AMHD_SOLAR=1, the cap path
# (apps/run_solar.cpp).  A build without the solar packs compiles no solar
# code into the program, which then refuses `solar-cap-1` as not enabled.
# The cap path records the source identity of the build in its archives.
ifeq ($(AMHD_SOLAR),1)
$(eval $(call amhd_program,amhd-run,,main,\
  apps/run.cpp apps/run_meridian.cpp apps/run_solar.cpp,,\
  amhd_problems amhd_common amhd_meridian_output amhd_solar_deck amhd_meridian_series,\
  -DAMHD_SOLAR_ENABLED=1))
amhd-run.binc := $(AMHD_GENERATED_DIR)
amhd-run.needs := $(AMHD_IDENTITY_HEADER)
else
$(eval $(call amhd_program,amhd-run,,main,\
  apps/run.cpp apps/run_meridian.cpp,,\
  amhd_problems amhd_common amhd_meridian_output,\
  -DAMHD_SOLAR_ENABLED=0))
endif
ifeq ($(AMHD_MPI),1)
amhd-run.deps += amhd_mpi
amhd-run.defs += -DAMHD_MPI_ENABLED=1 $(AMHD_MPI_DEFS)
endif
$(eval $(call amhd_program,amhd-receipt,,main,apps/receipt.cpp,,amhd_common,))

# ---------------------------------------------------------------------------
# Test programs of the library (the programs only; which tests run, in what
# order and with what limits is not the matter of this file)
# ---------------------------------------------------------------------------
# Shared support: row writing and the adapter to the independent references.
$(eval $(call amhd_library,amhd_test_support,,main,\
  tests/support/test_support.cpp tests/support/oracle_adapter.cpp,\
  tests,,amhd_analysis amhd_common amhd_reference))

$(eval $(call amhd_program,amhd-planar-benchmark,,main,tests/planar_benchmark.cpp,,amhd_test_support,))
$(eval $(call amhd_program,amhd-piston,,main,tests/piston.cpp,,amhd_test_support,))
$(eval $(call amhd_program,amhd-test-column,,main,tests/test_column.cpp,,amhd_test_support,))
$(eval $(call amhd_program,amhd-test-flux-correction,,main,tests/test_flux_correction.cpp,,amhd_test_support,))
# Diagnostic tool for the start-up defect of the frozen benchmark: no rows,
# no receipt group, no vote.
$(eval $(call amhd_program,amhd-startup-study,,main,tests/startup_study.cpp,,amhd_test_support,))
$(eval $(call amhd_program,amhd-test-face-kernel,,main,tests/test_face_kernel.cpp,,amhd_solver,))
$(eval $(call amhd_program,amhd-test-uct,,main,tests/test_uct.cpp,,amhd_solver,))
$(eval $(call amhd_program,amhd-test-meridian-kernel,,main,tests/test_meridian_kernel.cpp,,\
  amhd_test_support amhd_solver amhd_reference_geometry,))
$(eval $(call amhd_program,amhd-test-meridian-solver,,main,tests/test_meridian_solver.cpp,,\
  amhd_test_support amhd_solver amhd_common,))
$(eval $(call amhd_program,amhd-test-meridian-runs,,main,tests/test_meridian_runs.cpp,,\
  amhd_test_support amhd_problems amhd_solver amhd_common,-DAMHD_SOLAR_ENABLED=$(AMHD_SOLAR)))
$(eval $(call amhd_program,amhd-test-degeneracy,,main,tests/test_degeneracy.cpp,,amhd_solver,))
$(eval $(call amhd_program,amhd-test-solver-registry,,main,tests/test_solver_registry.cpp,,amhd_problems,))
$(eval $(call amhd_program,amhd-test-config,,main,tests/test_config.cpp,,amhd_common,))
$(eval $(call amhd_program,amhd-test-region-map,,main,tests/test_region_map.cpp,tests,amhd_analysis,))
$(eval $(call amhd_program,amhd-test-cap-metrics,,main,tests/test_cap_metrics.cpp,tests,amhd_analysis,))
# One of its checks expects what amhd-run does with the token `solar-cap-1`,
# which depends on whether the solar packs are built.
$(eval $(call amhd_program,amhd-test-run-meridian,,main,tests/test_run_meridian.cpp,apps,\
  amhd_meridian_output amhd_problems,-DAMHD_SOLAR_ENABLED=$(AMHD_SOLAR)))

# Tests of part 2, stage B.
ifeq ($(AMHD_SOLAR),1)
$(foreach t,quiet boundary columns material,\
  $(eval $(call amhd_program,amhd-test-solar-$(t),,main,tests/test_solar_$(t).cpp,,\
    amhd_test_support amhd_problems_solar amhd_solver amhd_common,)))
$(eval $(call amhd_program,amhd-test-solar-inputs,,main,tests/test_solar_inputs.cpp,,\
  amhd_test_support amhd_problems_solar amhd_solver amhd_common amhd_reference_solar,))
$(eval $(call amhd_program,amhd-test-solar-cap-inputs,,main,tests/test_solar_cap_inputs.cpp,,\
  amhd_test_support amhd_solar_deck amhd_problems_solar amhd_solver amhd_common amhd_reference_solar,))
$(eval $(call amhd_program,amhd-test-solar-tracker,,main,tests/test_solar_tracker.cpp,,\
  amhd_test_support amhd_analysis amhd_problems_solar amhd_solver amhd_common \
  amhd_reference_manufactured amhd_reference,))
$(foreach t,incline wall,\
  $(eval $(call amhd_program,amhd-test-solar-$(t),,main,tests/test_solar_$(t).cpp,,\
    amhd_test_support amhd_solar_deck amhd_meridian_series amhd_analysis amhd_reader,)))
$(eval $(call amhd_program,amhd-test-solar-pulse,,main,tests/test_solar_pulse.cpp,reference/radial/tests,\
  amhd_test_support amhd_problems_solar amhd_solver amhd_common amhd_reference_radial amhd_reference_solar,))
$(eval $(call amhd_program,amhd-test-solar-scope,,main,tests/test_solar_scope.cpp,,\
  amhd_test_support amhd_common,))
$(eval $(call amhd_program,amhd-test-solar-archive,,main,tests/test_solar_archive.cpp,,\
  amhd_test_support amhd_solar_deck amhd_meridian_series amhd_meridian_output amhd_reader,))
$(eval $(call amhd_program,amhd-test-solar-restart,,main,tests/test_solar_restart.cpp,,\
  amhd_test_support amhd_solar_deck amhd_meridian_output,))
$(eval $(call amhd_program,amhd-test-solar-switch,,main,tests/test_solar_switch.cpp,,\
  amhd_test_support amhd_solar_deck amhd_problems_solar amhd_solver amhd_common,))
$(eval $(call amhd_program,amhd-test-solar-pilot,,main,tests/test_solar_pilot.cpp,,\
  amhd_test_support amhd_solar_deck amhd_meridian_series,))
$(eval $(call amhd_program,amhd-test-solar-campaign,,main,tests/test_solar_campaign.cpp,,\
  amhd_test_support amhd_solar_deck amhd_analysis amhd_reader amhd_reference_solar amhd_common,))

# The solver on a mesh that is cut into pieces (PARALLEL_TEST_PROPOSAL_v1.md):
# the group `parallel` inside one process, `parallel-mpi` on several.  Their
# cases use the solar packs.  amhd-test-parallel-seams compiles the solver's
# source file into itself, to look inside the pieces (its head says why); it is
# built a second time for MPI.  amhd-test-parallel-run starts amhd-run through
# mpirun and uses no MPI itself.
$(eval $(call amhd_program,amhd-test-parallel,,main,tests/test_parallel.cpp,,\
  amhd_test_support amhd_problems_solar amhd_meridian_output amhd_solver amhd_common,))
$(eval $(call amhd_program,amhd-test-parallel-seams,,main,tests/test_parallel_seams.cpp,src,\
  amhd_test_support amhd_problems_solar amhd_solver amhd_common,))
ifeq ($(AMHD_MPI),1)
$(eval $(call amhd_program,amhd-test-parallel-mpi,,main,tests/test_parallel_mpi.cpp,,\
  amhd_test_support amhd_problems_solar amhd_meridian_series amhd_solver amhd_common amhd_mpi,$(AMHD_MPI_DEFS)))
$(eval $(call amhd_program,amhd-test-parallel-seams-mpi,,main,tests/test_parallel_seams.cpp,src,\
  amhd_test_support amhd_problems_solar amhd_solver amhd_common amhd_mpi,\
  $(AMHD_MPI_DEFS) -DAMHD_PARALLEL_TESTS_MPI=1))
$(eval $(call amhd_program,amhd-test-parallel-run,,main,tests/test_parallel_run.cpp,,\
  amhd_test_support amhd_solar_deck amhd_problems_solar amhd_solver amhd_common,))
endif
endif

# ---------------------------------------------------------------------------
# Link order.  Every library stands before the libraries it uses, so that one
# pass of the linker resolves everything.  A program is linked with those of
# this list that it uses, in this order.
# ---------------------------------------------------------------------------
AMHD_LINK_ORDER := amhd_test_support amhd_solar_deck amhd_meridian_series amhd_meridian_output \
  amhd_analysis amhd_problems amhd_problems_solar amhd_solver amhd_common \
  amhd_reader amhd_writer amhd_archive_codec \
  amhd_reference_cylindrical amhd_reference_geometry amhd_reference_radial \
  amhd_reference_solar amhd_reference_manufactured amhd_reference
ifeq ($(AMHD_MPI),1)
AMHD_LINK_ORDER += amhd_mpi
endif
ifneq ($(filter-out $(AMHD_LINK_ORDER),$(AMHD_LIBRARIES)),)
$(error not in AMHD_LINK_ORDER: $(filter-out $(AMHD_LINK_ORDER),$(AMHD_LIBRARIES)); a library must be given its place there)
endif

# Ten programs are linked in the order in which the CMake build named their
# libraries (a library may stand twice there).  The order of static libraries
# does not change what a program computes, but it changes where the linker
# places the code; with these lists every program of this build is, byte for
# byte, the program of the CMake build (amhd-run apart from the text of its
# source identity), as steps N1 and N2 verified.  For the other programs the
# order above already gives that.  The CMake build is retired (DECISIONS.md
# item 59); the lists are kept, so that every program stays the one that was
# verified and that the runs of record used.  A list that does not name
# exactly the libraries its program uses stops make.
amhd-test-meridian-kernel.linkorder := amhd_test_support amhd_solver amhd_reference_geometry amhd_analysis \
  amhd_problems amhd_solver amhd_common amhd_reference
amhd-test-run-meridian.linkorder := amhd_meridian_output amhd_problems amhd_common amhd_writer amhd_reader \
  amhd_archive_codec amhd_solver
ifeq ($(AMHD_SOLAR),1)
amhd-run.linkorder := amhd_problems amhd_common amhd_meridian_output amhd_solar_deck amhd_meridian_series \
  amhd_reader amhd_common amhd_problems_solar amhd_writer amhd_archive_codec amhd_analysis amhd_problems amhd_solver
amhd-test-solar-archive.linkorder := amhd_test_support amhd_solar_deck amhd_meridian_series amhd_meridian_output \
  amhd_reader amhd_reference amhd_problems_solar amhd_analysis amhd_problems amhd_solver amhd_common amhd_writer \
  amhd_archive_codec
amhd-test-solar-campaign.linkorder := amhd_test_support amhd_solar_deck amhd_analysis amhd_reader \
  amhd_reference_solar amhd_common amhd_problems amhd_problems_solar amhd_solver amhd_archive_codec amhd_reference
amhd-test-solar-incline.linkorder := amhd_test_support amhd_solar_deck amhd_meridian_series amhd_analysis \
  amhd_reader amhd_reference amhd_common amhd_problems_solar amhd_problems amhd_solver amhd_writer amhd_archive_codec
amhd-test-solar-pilot.linkorder := amhd_test_support amhd_solar_deck amhd_meridian_series amhd_reference \
  amhd_common amhd_problems_solar amhd_analysis amhd_problems amhd_solver amhd_writer amhd_archive_codec
amhd-test-solar-restart.linkorder := amhd_test_support amhd_solar_deck amhd_meridian_output amhd_analysis \
  amhd_problems amhd_reference amhd_problems_solar amhd_solver amhd_common amhd_writer amhd_reader amhd_archive_codec
amhd-test-solar-scope.linkorder := amhd_test_support amhd_common amhd_analysis amhd_problems amhd_solver amhd_reference
amhd-test-solar-wall.linkorder := amhd_test_support amhd_solar_deck amhd_meridian_series amhd_analysis \
  amhd_reader amhd_reference amhd_common amhd_problems_solar amhd_problems amhd_solver amhd_writer amhd_archive_codec
else
amhd-run.linkorder := amhd_problems amhd_common amhd_meridian_output amhd_solver amhd_common amhd_writer \
  amhd_reader amhd_archive_codec
endif
ifeq ($(AMHD_MPI),1)
amhd-run.linkorder += amhd_mpi
endif
# The libraries that a list names without the program using them, and those
# the program uses without the list naming them.
amhd_linkorder_surplus = $(filter-out $($(1).closure),$($(1).linkorder))
amhd_linkorder_missing = $(filter-out $($(1).linkorder),$(filter $(AMHD_LINK_ORDER),$($(1).closure)))
amhd_check_linkorder = $(if $($(1).linkorder),$(if $(strip $(call amhd_linkorder_surplus,$(1)) $(call amhd_linkorder_missing,$(1))),$(error $(1).linkorder does not name exactly the libraries that $(1) uses; too many: [$(call amhd_linkorder_surplus,$(1))] missing: [$(call amhd_linkorder_missing,$(1))])))

# ---------------------------------------------------------------------------
# Rules
# ---------------------------------------------------------------------------
# The compile command of target $(1).  $< is the source and $* its path
# relative to the library root (for a header check: the header's name).
define amhd_compile
@mkdir -p $(@D)
@echo "  CXX     $(1): $*"
$(AMHD_Q)$(AMHD_CXX) $($(1).alldefs) $($(1).inc) $($(1).flags) $(AMHD_DEPFLAGS) -o $@ -c $<
endef

# What every target needs before its objects can be named: include
# directories, flags and the libraries behind it.
define amhd_derive
$(1).incdirs := $$(strip $$(call amhd_uniq,$$($(1).pub) $$($(1).priv) $$(call amhd_usage,$$($(1).deps))))
$(1).closure := $$(call amhd_closure,$$($(1).deps))
$(1).pthread := $$(if $$(filter amhd_threads,$$($(1).closure)),-pthread)
$(1).flags := $$(strip $$(AMHD_FLAGS.$$($(1).style)) $$($(1).pthread) $$(AMHD_STD))
$(1).inc := $$(addprefix -I,$$($(1).binc) $$(addprefix $$(AMHD_SRC)/,$$($(1).incdirs)))
$(1).alldefs = $$(strip $$(AMHD_DEFS.$$($(1).style)) $$($(1).defs))
$$(call amhd_check_linkorder,$(1))
$(1).links := $$(if $$($(1).linkorder),$$($(1).linkorder),$$(filter $$($(1).closure),$$(AMHD_LINK_ORDER)))
endef

# Objects of a library or a program: <build>/obj/<target>/<source>.o.  They
# are rebuilt when the source, a header it includes, the configuration or
# this file changes.
define amhd_object_rules
$(1).objs := $$(addprefix $$(AMHD_B)/obj/$(1)/,$$(addsuffix .o,$$($(1).src)))
$$($(1).objs): $$(AMHD_B)/obj/$(1)/%.o: $$(AMHD_SRC)/% $$(AMHD_CONFIG_STAMP) $$(AMHD_MAKEFILE) $$($(1).needs)
	$$(call amhd_compile,$(1))
endef

# A static library is made anew from its objects, never updated in place, so
# that it cannot keep an object of a source that was taken out.
define amhd_library_rules
$$($(1).file): $$($(1).objs)
	@mkdir -p $$(@D)
	@echo "  AR      $$(patsubst $$(AMHD_B)/%,%,$$@)"
	$$(AMHD_Q)rm -f $$@
	$$(AMHD_Q)$$(AMHD_AR) qc $$@ $$($(1).objs)
	$$(AMHD_Q)$$(AMHD_RANLIB) $$@
.PHONY: $(1)
$(1): $$($(1).file)
endef

define amhd_program_rules
$(1).libfiles := $$(foreach l,$$($(1).links),$$($$(l).file))
$$($(1).file): $$($(1).objs) $$($(1).libfiles)
	@mkdir -p $$(@D)
	@echo "  LINK    $$(patsubst $$(AMHD_B)/%,%,$$@)"
	$$(AMHD_Q)$$(AMHD_CXX) $$(AMHD_LINK_FLAGS) $$($(1).objs) -o $$@ $$($(1).libfiles) $$($(1).pthread) $$(AMHD_LDLIBS)
.PHONY: $(1)
$(1): $$($(1).file)
endef

# A header check.  The translation unit is one #include line (written as
# \043include, because a # would start a comment for make), and for the
# archive a second line.
define amhd_check_rules
$(1).tus := $$(addprefix $$(call amhd_path,$$($(1).dir))header_check/,$$(addsuffix .cpp,$$($(1).headers)))
$(1).src := $$(patsubst $$(AMHD_B)/%,%,$$($(1).tus))
$(1).objs := $$(addprefix $$(AMHD_B)/obj/$(1)/,$$(addsuffix .cpp.o,$$($(1).headers)))
$$($(1).tus): $$(call amhd_path,$$($(1).dir))header_check/%.cpp: $$(AMHD_MAKEFILE)
	@mkdir -p $$(@D)
	$$(AMHD_Q)printf '\043include "$$($(1).prefix)/%s.hpp"\n' '$$*' > $$@
	$$(AMHD_Q)$$(if $$($(1).tail),printf '$$($(1).tail)\n' '$$*' >> $$@,:)
$$($(1).objs): $$(AMHD_B)/obj/$(1)/%.cpp.o: $$(call amhd_path,$$($(1).dir))header_check/%.cpp $$(AMHD_CONFIG_STAMP) $$(AMHD_MAKEFILE)
	$$(call amhd_compile,$(1))
.PHONY: $(1)
$(1): $$($(1).objs)
endef

AMHD_TARGETS := $(AMHD_LIBRARIES) $(AMHD_PROGRAMS) $(AMHD_CHECKS)
$(foreach t,$(AMHD_TARGETS),$(eval $(call amhd_derive,$(t))))
$(foreach t,$(AMHD_LIBRARIES) $(AMHD_PROGRAMS),$(eval $(call amhd_object_rules,$(t))))
$(foreach t,$(AMHD_LIBRARIES),$(eval $(call amhd_library_rules,$(t))))
$(foreach t,$(AMHD_PROGRAMS),$(eval $(call amhd_program_rules,$(t))))
$(foreach t,$(AMHD_CHECKS),$(eval $(call amhd_check_rules,$(t))))

AMHD_OBJECTS := $(foreach t,$(AMHD_TARGETS),$($(t).objs))
AMHD_LIBRARY_FILES := $(foreach t,$(AMHD_LIBRARIES),$($(t).file))
AMHD_PROGRAM_FILES := $(foreach t,$(AMHD_PROGRAMS),$($(t).file))
AMHD_CHECK_SOURCES := $(foreach t,$(AMHD_CHECKS),$($(t).tus))

all: $(AMHD_LIBRARY_FILES) $(AMHD_PROGRAM_FILES) $(AMHD_OBJECTS)
libraries: $(AMHD_LIBRARY_FILES)

# The headers each object includes, as the compiler recorded them.
-include $(AMHD_OBJECTS:.o=.d)

# ---------------------------------------------------------------------------
# The configuration stamp.  Written at every run of make and replaced only
# when it differs; every object depends on it, so that a change of the
# compiler, of a flag or of a variant rebuilds everything and two variants
# are never mixed in one build tree.
# ---------------------------------------------------------------------------
$(AMHD_CONFIG_STAMP): FORCE
	@mkdir -p $(@D)
	@{ printf '%s\n' 'compiler command: $(AMHD_CXX)'; \
	   printf 'compiler: '; $(AMHD_CXX) --version 2>&1 | sed -n 1p; \
	   printf '%s\n' 'build type: $(AMHD_BUILD_TYPE)' 'solar: $(AMHD_SOLAR)' 'sanitize: $(AMHD_SANITIZE)' 'mpi: $(AMHD_MPI)' \
	     'flags, main: $(AMHD_FLAGS.main) $(AMHD_STD)' \
	     'flags, reference: $(AMHD_FLAGS.reference) $(AMHD_STD)' \
	     'flags, cylindrical: $(AMHD_FLAGS.cylindrical) $(AMHD_DEFS.cylindrical) $(AMHD_STD)' \
	     'link flags: $(AMHD_LINK_FLAGS)' 'link libraries: $(AMHD_LDLIBS)' \
	     'archiver: $(AMHD_AR), $(AMHD_RANLIB)' 'library: $(AMHD_SRC)'; \
	 } > $@.new
	@cmp -s $@.new $@ || cp $@.new $@

# ---------------------------------------------------------------------------
# Identity of the sources (proposal C1 and C5; DECISIONS.md item 31, reading w)
# ---------------------------------------------------------------------------
# $(call amhd_tree_digest,<directory>,<commands that list files>,<output file>)
# The digest of a set of files: the SHA-256 of the text made of one line
#   "<SHA-256 of the file><two blanks><path>\n"
# per file, with the path relative to <directory> and the lines in ascending
# bytewise path order.  It writes <output>.files (the paths), <output>.listing
# (that text) and <output> (64 lowercase hex), and replaces <output> only when
# the digest changed.  A file that cannot be hashed stops the build.
define amhd_tree_digest
@mkdir -p $(dir $(3))
@set -e; cd '$(1)'; \
{ $(2); } | sed 's|^\./||' | LC_ALL=C sort > '$(3).files'; \
test -s '$(3).files' || { echo "amhd: no file to hash below $(1)" >&2; exit 1; }; \
tr '\n' '\0' < '$(3).files' | xargs -0 $(AMHD_SHA256) > '$(3).listing'; \
$(AMHD_SHA256) < '$(3).listing' | cut -c1-64 > '$(3).new'; \
cmp -s '$(3).new' '$(3)' || cp '$(3).new' '$(3)'
endef

# Every file of the library that is not Markdown: documentation is not code;
# every other file counts, tests and build files included.
$(AMHD_SOURCE_DIGEST): FORCE
	$(call amhd_tree_digest,$(AMHD_SRC),find . -type f ! -name '*.md',$@)

# The sources of the planar reference package, as its CMakeLists.txt selected
# them: every CMakeLists.txt below reference/, the headers below include/ and
# src/, the sources below src/ and apps/.  Since the CMake files were removed
# (DECISIONS.md item 59) the search for CMakeLists.txt finds nothing; the rule
# is kept as it was, and the digest differs from that of a build before the
# removal.
$(AMHD_REFERENCE_DIGEST): FORCE
	$(call amhd_tree_digest,$(AMHD_SRC)/reference,find . -type f -name CMakeLists.txt; find include -type f -name '*.hpp'; find src -type f -name '*.hpp'; find src -type f -name '*.cpp'; find apps -type f -name '*.cpp',$@)

# The sources of the cylindrical reference, as its CMakeLists.txt selected
# them; since DECISIONS.md item 59 the search for CMakeLists.txt finds nothing.
$(AMHD_CYLINDRICAL_DIGEST): FORCE
	$(call amhd_tree_digest,$(AMHD_SRC)/reference/cylindrical,find . -type f -name CMakeLists.txt; find include -type f -name '*.hpp'; find src -type f -name '*.cpp'; find apps -type f -name '*.cpp',$@)

# The commit of the checkout that contains the library, 12 hex digits, or
# "unknown" when git or the checkout is not available.
$(AMHD_GIT_REVISION): FORCE
	@mkdir -p $(@D)
	@revision=$$($(AMHD_GIT) -C '$(AMHD_SRC)' rev-parse --short=12 HEAD 2>/dev/null) || revision=; \
	test -n "$$revision" || revision=unknown; \
	printf '%s\n' "$$revision" > $@.new
	@cmp -s $@.new $@ || cp $@.new $@

# The header <build>/generated/amps_mhd/source_identity.hpp with four
# constants of namespace AMPS::MHD:
#   kSourceTreeDigest  the digest of every file of the library that is not
#                      Markdown (rule of AMHD_SOURCE_DIGEST above)
#   kSourceFileCount   number of files in that list
#   kSourceRevision    the commit of the checkout (git rev-parse HEAD),
#                      followed by "+dirty" when git reports any difference
#                      below the library root, an untracked file included;
#                      "unknown" when git or the checkout is not available
#   kCompilerIdentity  the first line of the compiler's --version, the
#                      language standard, the build type and the flags of
#                      the library
# Written at every build and replaced only when its content changes, so that
# the identity is never older than the sources and a build whose sources did
# not change recompiles nothing because of it.
$(AMHD_IDENTITY_HEADER): $(AMHD_SOURCE_DIGEST) FORCE
	@mkdir -p $(@D)
	@set -e; \
	digest=$$(cat '$(AMHD_SOURCE_DIGEST)'); \
	count=$$(wc -l < '$(AMHD_SOURCE_DIGEST).files' | tr -d ' '); \
	revision=unknown; \
	if head=$$($(AMHD_GIT) -C '$(AMHD_SRC)' rev-parse HEAD 2>/dev/null) \
	   && printf '%s\n' "$$head" | grep -Eq '^[0-9a-f]+$$'; then \
	  revision=$$head; \
	  if changes=$$($(AMHD_GIT) -C '$(AMHD_SRC)' status --porcelain -- . 2>/dev/null) \
	     && test -z "$$changes"; then :; else revision="$$revision+dirty"; fi; \
	fi; \
	compiler=$$($(AMHD_CXX) --version 2>/dev/null | sed -n 1p); \
	text=$$(printf '%s' "$$compiler, C++17, build type $(AMHD_BUILD_TYPE), flags: $(AMHD_FLAGS.main)" \
	        | sed 's/\\/\\\\/g; s/"/\\"/g'); \
	{ printf '// Generated at every build by the makefile of the axisymmetric MHD library; do not edit.\n'; \
	  printf '// The meaning of each constant is described at the rule that writes this file.\n'; \
	  printf '\043pragma once\n\nnamespace AMPS::MHD {\n\n'; \
	  printf 'inline constexpr char kSourceTreeDigest[] = "%s";\n' "$$digest"; \
	  printf 'inline constexpr int kSourceFileCount = %s;\n' "$$count"; \
	  printf 'inline constexpr char kSourceRevision[] = "%s";\n' "$$revision"; \
	  printf 'inline constexpr char kCompilerIdentity[] = "%s";\n' "$$text"; \
	  printf '\n}  // namespace AMPS::MHD\n'; \
	} > '$(AMHD_ID)/source_identity.hpp.new'; \
	cmp -s '$(AMHD_ID)/source_identity.hpp.new' $@ || cp '$(AMHD_ID)/source_identity.hpp.new' $@

# ---------------------------------------------------------------------------
# Diagnostics and housekeeping
# ---------------------------------------------------------------------------
define AMHD_NEWLINE


endef

# One line per target, fields separated by "|".
define amhd_print
@printf '%s\n' "$(1)|kind=$($(1).kind)|dir=$($(1).dir)|flags=$($(1).flags)|defs=$($(1).alldefs)|inc=$($(1).inc)|src=$($(1).src)|libs=$($(1).links)|pthread=$($(1).pthread)|linkflags=$(AMHD_LINK_FLAGS)"
endef
print-build: $(AMHD_REFERENCE_DIGEST) $(AMHD_CYLINDRICAL_DIGEST) $(AMHD_GIT_REVISION)
	$(foreach t,$(AMHD_TARGETS),$(call amhd_print,$(t))$(AMHD_NEWLINE))

# Only the files this makefile creates, each by its name; no directory is
# removed and nothing is removed by a pattern.
AMHD_IDENTITY_FILES := $(AMHD_CONFIG_STAMP) $(AMHD_CONFIG_STAMP).new $(AMHD_GIT_REVISION) $(AMHD_GIT_REVISION).new \
  $(foreach f,$(AMHD_SOURCE_DIGEST) $(AMHD_REFERENCE_DIGEST) $(AMHD_CYLINDRICAL_DIGEST),$(f) $(f).new $(f).files $(f).listing) \
  $(AMHD_ID)/source_identity.hpp.new $(AMHD_IDENTITY_HEADER)
clean:
	@if test -d '$(AMHD_B)'; then cd '$(AMHD_B)' && rm -f $(patsubst $(AMHD_B)/%,%,$(AMHD_OBJECTS)); fi
	@if test -d '$(AMHD_B)'; then cd '$(AMHD_B)' && rm -f $(patsubst $(AMHD_B)/%,%,$(AMHD_OBJECTS:.o=.d)); fi
	@if test -d '$(AMHD_B)'; then cd '$(AMHD_B)' && rm -f $(patsubst $(AMHD_B)/%,%,$(AMHD_LIBRARY_FILES) $(AMHD_PROGRAM_FILES) $(AMHD_CHECK_SOURCES) $(AMHD_IDENTITY_FILES)); fi

endif
