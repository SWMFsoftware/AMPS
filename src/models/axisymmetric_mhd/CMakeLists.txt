# AMPS axisymmetric ideal-MHD library -- opt-in standalone build.
#
# Scope (owner decision 01, part 1, granted 2026-12-18): the PLANAR pack only
# -- independent oracles (reference/), the minimal core types, the planar
# fluid update, the §9.2/§9.3 pistons, the §10 frozen benchmark and the §7
# planar degeneracy exercise.  Serial, offline, build-tree only.
#
# This file is NOT part of the default AMPS build: the AMPS Makefile compiles
# only explicitly listed source directories, and nothing here is installed or
# exported.  Configure it explicitly, e.g.
#   cmake -S src/models/axisymmetric_mhd -B <build> -DCMAKE_BUILD_TYPE=Release \
#         -DAMHD_SOLAR=ON -DAMHD_MPI=OFF -DBUILD_TESTING=ON
#
# Note for maintainers: ampsConfig.pl copies src/* into the AMPS build tree
# and rewrites two placeholder tokens (dollar-PREFIX-colon and dollar-ERRORLOG)
# in every copied file.  No file of this library may contain those tokens;
# the test `general.no_amps_placeholders` enforces it.
cmake_minimum_required(VERSION 3.16)
project(amps_axisymmetric_mhd LANGUAGES CXX)

# Default to Release only when this is the top-level project (never override
# a parent project's choice).
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR AND NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(AMHD_SOLAR "Enable the solar problem packs (the verification wind and cap of part 2, stage B)" ON)
option(AMHD_MPI "Distributed execution (not authorized: rows 14 / P8)" OFF)
option(AMHD_SANITIZE "Build with address and undefined-behaviour sanitizers" OFF)
option(BUILD_TESTING "Build the verification tests" ON)

if(AMHD_MPI)
  message(FATAL_ERROR "AMHD_MPI=ON is not authorized: decision row 14 requires serial "
                      "qualification first and a separate owner decision (package P8).")
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Floating point: binary64, no fast-math, no FMA contraction (A2: reproducible
# arithmetic independent of the target's FMA availability).
set(AMHD_WARNINGS -Wall -Wextra -Werror -pedantic)
set(AMHD_FP -fno-fast-math -ffp-contract=off)
if(AMHD_SANITIZE)
  set(AMHD_SAN -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all)
else()
  set(AMHD_SAN)
endif()

function(amhd_target_options tgt)
  target_compile_options(${tgt} PRIVATE ${AMHD_WARNINGS} ${AMHD_FP} ${AMHD_SAN})
  if(AMHD_SANITIZE)
    target_link_options(${tgt} PRIVATE ${AMHD_SAN})
  endif()
endfunction()

# ---------------------------------------------------------------------------
# Source identity of the build (proposal C1 and C5; DECISIONS.md item 31,
# reading w).  The script runs at every build and writes the header
# <build>/generated/amps_mhd/source_identity.hpp: the digest of every file of
# the library that is not Markdown, the commit of the checkout and the
# compiler with its flags.  A target that includes the header depends on the
# custom target and adds AMHD_GENERATED_DIR to its include directories.
# ---------------------------------------------------------------------------
set(AMHD_GENERATED_DIR ${CMAKE_BINARY_DIR}/generated)
find_program(AMHD_GIT NAMES git)
if(NOT AMHD_GIT)
  set(AMHD_GIT "")
endif()
string(TOUPPER "${CMAKE_BUILD_TYPE}" _amhd_build_type)
string(REPLACE ";" " " _amhd_own_flags "${AMHD_WARNINGS};${AMHD_FP};${AMHD_SAN}")
set(_amhd_compiler_text "${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}, C++17, build type ${CMAKE_BUILD_TYPE}, flags: ${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${_amhd_build_type}} ${_amhd_own_flags}")
string(REGEX REPLACE " +" " " _amhd_compiler_text "${_amhd_compiler_text}")
add_custom_target(amhd_source_identity
                  COMMAND ${CMAKE_COMMAND} -DAMHD_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
                          -DAMHD_OUTPUT=${AMHD_GENERATED_DIR}/amps_mhd/source_identity.hpp
                          "-DAMHD_COMPILER=${_amhd_compiler_text}" -DAMHD_GIT=${AMHD_GIT}
                          -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/AmhdSourceIdentity.cmake
                  BYPRODUCTS ${AMHD_GENERATED_DIR}/amps_mhd/source_identity.hpp
                  COMMENT "Source identity of the build" VERBATIM)

# ---------------------------------------------------------------------------
# Libraries (proposal §3.2 targets; part-1 subset)
# ---------------------------------------------------------------------------
# amhd_types: header-only SI types, status/result and the face-kernel API.
add_library(amhd_types INTERFACE)
target_include_directories(amhd_types INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(amhd_types INTERFACE cxx_std_17)

# amhd_common: strict configuration parser, SHA-256, result rows and the byte
# format of a meridian restart (it uses the solver's plain record types only;
# no solver code is linked).
add_library(amhd_common STATIC src/config.cpp src/sha256.cpp src/result_row.cpp
            src/meridian_restart.cpp)
target_link_libraries(amhd_common PUBLIC amhd_types)
amhd_target_options(amhd_common)

# amhd_solver: the face-solver interface and registry (face_solver.hpp), the
# built-in solvers (src/solvers/: "hll", "hlld"), the SolveFace front end and
# the planar finite-volume column.  A new built-in solver is one more source
# file in src/solvers/ plus one line in BuiltinFaceSolvers().
add_library(amhd_solver STATIC src/riemann.cpp src/face_solver.cpp src/solvers/hll.cpp
            src/solvers/hlld.cpp src/flux_correction.cpp src/corrections/shock_layer.cpp
            src/planar_column.cpp src/meridian_mesh.cpp src/meridian_induction.cpp
            src/meridian_solver.cpp src/meridian_audit.cpp)
target_include_directories(amhd_solver PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(amhd_solver PUBLIC amhd_types)
amhd_target_options(amhd_solver)

# amhd_problems: the planar pack and, for part 2 stage A, the non-solar
# meridian packs axial_wave and magnetic_ring (explicit allowlists).
add_library(amhd_problems STATIC problems/planar/planar.cpp problems/meridian/meridian.cpp)
target_include_directories(amhd_problems PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/problems/planar/include
                                                ${CMAKE_CURRENT_SOURCE_DIR}/problems/meridian/include)
target_link_libraries(amhd_problems PUBLIC amhd_solver)
amhd_target_options(amhd_problems)

# amhd_problems_solar: the solar packs `wind` and `cap` of part 2, stage B
# (proposal sections 8 and 9.4; DECISIONS.md items 20 and 30).  A separate
# library that exists only with AMHD_SOLAR=ON, so that a build without it
# contains no solar data at all and the generic library never depends on it.
if(AMHD_SOLAR)
  add_library(amhd_problems_solar STATIC problems/solar/solar.cpp)
  target_include_directories(amhd_problems_solar PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/problems/solar/include)
  target_link_libraries(amhd_problems_solar PUBLIC amhd_solver)
  amhd_target_options(amhd_problems_solar)
  # amhd_solar_deck: the deck of the versioned profile solar-cap-1 (Appendix
  # B1): its key schema and its resolution into mesh, problem and options.  A
  # library of its own because it needs the configuration parser of
  # amhd_common, which the pack itself does not.
  add_library(amhd_solar_deck STATIC problems/solar/solar_deck.cpp)
  target_link_libraries(amhd_solar_deck PUBLIC amhd_problems_solar amhd_common)
  amhd_target_options(amhd_solar_deck)
endif()

# amhd_analysis: read-only scoring operators.
# ideal_jump and meridian_tracker (part 2, stage B) are generic: jump relations
# in the frame of a normal, and tracking of compression layers, the shock
# front and the material boundary in cell data on a meridian mesh.
add_library(amhd_analysis STATIC analysis/planar_metrics.cpp analysis/characteristics.cpp
            analysis/ideal_jump.cpp analysis/meridian_tracker.cpp analysis/region_map.cpp
            analysis/cap_metrics.cpp)
target_include_directories(amhd_analysis PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/analysis/include)
target_link_libraries(amhd_analysis PUBLIC amhd_problems)
amhd_target_options(amhd_analysis)

# Independent references (separate code; never includes solver headers).
# Testing is enabled first so that the reference package's own unit tests
# (label "reference", the cheap ones also "general") are registered here.
if(BUILD_TESTING)
  enable_testing()
endif()
add_subdirectory(reference)
# Independent cylindrical (R, z) calculation of the magnetic-ring problem
# (proposal section 12 item 2 and B2; part 2, stage A).  It judges the
# two-dimensional solver and therefore includes and links nothing of it; it
# shares only the reference package's error type.  Added from here, not from
# reference/CMakeLists.txt, so that the source digest of the part-1 reference
# package is unchanged.  Its own tests carry the labels `reference` and
# `reference-ladder`.
add_subdirectory(reference/cylindrical)
# Independent geometry and quadrature oracle of the ring mesh (proposal
# section 11, row "Ring geometry"; part 2, stage A): every measure by
# extended-precision quadrature of its defining integral.  Same independence
# rule and the same reason for adding it from here.  Its own tests carry the
# label `reference`.
add_subdirectory(reference/geometry)
# Independent references of part 2, stage B (DECISIONS.md item 30, references
# R1 to R4; term 2 of item 20: built and qualified before the solver they
# judge).  The same independence rule: they include and link nothing of the
# solver and share only the reference package's error type and its planar
# jump roots.  They hold the data of the solar verification problems, so they
# exist only with AMHD_SOLAR=ON.  Their own tests carry the label `reference`
# (the production ladder of R1: `reference-ladder`).
#   radial        R1  one-dimensional spherical reference of the pulse response
#   solar         R2  closed forms of the cap driver and its boundary integrals
#                 R4  closed forms of the wind, the static control and the pulse
#   manufactured  R3  manufactured shock and contact surfaces for the tracker
if(AMHD_SOLAR)
  add_subdirectory(reference/radial)
  add_subdirectory(reference/solar)
  add_subdirectory(reference/manufactured)
endif()

# Portable plasma archive (proposal Appendix C; part 2, stage A): the format
# codec, the read-only reader, the transactional writer and amhd-inspect.
# The reader does not depend on the writer or on the solver; the archive's own
# tests prove it (label `archive`).
add_subdirectory(archive)

# ---------------------------------------------------------------------------
# Applications
# ---------------------------------------------------------------------------
# amhd_meridian_output: run output of the meridian solver that is carried in
# sealed bundles of the archive layer -- the restart payload `amhd-restart-1`
# (Appendix C5; part 2, stage A).  Glue only: it links the byte format of the
# restart record, the transactional writer and the read-only reader, and no
# solver code.
add_library(amhd_meridian_output STATIC src/meridian_output.cpp)
target_link_libraries(amhd_meridian_output PUBLIC amhd_common amhd_writer amhd_reader)
amhd_target_options(amhd_meridian_output)

# amhd_meridian_series: the series archive `amhd-series-1` written from a
# running meridian solver (Appendix C2; part 2, stage B): fields, caches,
# region map, ledger table and surface tables.  It joins the solver, the
# tracker of the analysis library and the transactional writer; it names no
# problem pack.
add_library(amhd_meridian_series STATIC src/meridian_series.cpp)
target_link_libraries(amhd_meridian_series PUBLIC amhd_solver amhd_analysis amhd_writer)
amhd_target_options(amhd_meridian_series)

# amhd-run: the planar path (apps/run.cpp), the spherical-meridian path of
# stage A (apps/run_meridian.cpp) and, only with AMHD_SOLAR=ON, the cap path
# of stage B (apps/run_solar.cpp).  A build without the solar packs compiles
# no solar code into the program, which then refuses `solar-cap-1` as not
# enabled.
add_executable(amhd-run apps/run.cpp apps/run_meridian.cpp)
target_link_libraries(amhd-run PRIVATE amhd_problems amhd_common amhd_meridian_output)
target_compile_definitions(amhd-run PRIVATE AMHD_SOLAR_ENABLED=$<BOOL:${AMHD_SOLAR}>)
if(AMHD_SOLAR)
  target_sources(amhd-run PRIVATE apps/run_solar.cpp)
  target_link_libraries(amhd-run PRIVATE amhd_solar_deck amhd_meridian_series)
  # The cap path records the source identity of the build in its archives.
  add_dependencies(amhd-run amhd_source_identity)
  target_include_directories(amhd-run PRIVATE ${AMHD_GENERATED_DIR})
endif()
amhd_target_options(amhd-run)

add_executable(amhd-receipt apps/receipt.cpp)
target_link_libraries(amhd-receipt PRIVATE amhd_common)
amhd_target_options(amhd-receipt)

# ---------------------------------------------------------------------------
# Tests: four CTest groups with a mandatory receipt per group (E2).
# ---------------------------------------------------------------------------
if(BUILD_TESTING)
  include(cmake/AmhdTests.cmake)
endif()
