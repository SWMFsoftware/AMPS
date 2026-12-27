# Independent geometry and quadrature oracle for the axisymmetric
# (spherical-meridian) finite-volume MHD library (proposal v3, Sections 5, 6,
# 11 "Ring geometry" / "Flux and CT", 12 and Appendices A2, C4).
#
# Usable standalone:
#   cmake -S src/axisymmetric_mhd/reference/geometry -B <dir>
#   cmake --build <dir>
#   cd <dir> && ctest -L '^reference$' --output-on-failure
# or from a parent project via add_subdirectory(geometry).
#
# Independence rule: nothing here includes or links the solver under test.
# The only file used from outside this directory is the error type of the
# reference package (../include/amps_mhd_reference/error.hpp, ../src/error.cpp).
#
# Targets:
#   amhd_reference_geometry               STATIC library (PUBLIC include dir include/)
#   amhd_reference_geometry_header_check  OBJECT target: every public header compiles alone
# Tests (when BUILD_TESTING is on): amhd_reference.geometry.*, label
# "reference", a few seconds each.

cmake_minimum_required(VERSION 3.16)
project(amhd_reference_geometry VERSION 1.0.0 LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(AMHD_REFERENCE_GEOMETRY_TOP_LEVEL ON)
else()
  set(AMHD_REFERENCE_GEOMETRY_TOP_LEVEL OFF)
endif()

if(AMHD_REFERENCE_GEOMETRY_TOP_LEVEL)
  if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  endif()
  # Same switch as the parent library: instrument every target with the
  # address and undefined-behaviour sanitizers.
  option(AMHD_SANITIZE "Build the geometry oracle with -fsanitize=address,undefined" OFF)
endif()

# IEEE semantics are required: the compensated sums and the pole-accurate
# trigonometry are destroyed by value-changing optimisations (error.hpp also
# refuses __FAST_MATH__ at compile time).
foreach(_flags_var CMAKE_CXX_FLAGS CMAKE_CXX_FLAGS_RELEASE CMAKE_CXX_FLAGS_DEBUG
                   CMAKE_CXX_FLAGS_RELWITHDEBINFO CMAKE_CXX_FLAGS_MINSIZEREL)
  if("${${_flags_var}}" MATCHES "fast-math|Ofast")
    message(FATAL_ERROR "amhd_reference_geometry: ${_flags_var} contains -ffast-math/-Ofast; "
                        "the oracle requires IEEE floating-point semantics")
  endif()
endforeach()

# Warnings are errors.  The optimisation level is the build type's (-O3 for
# the default Release) unless the reference package that includes this
# directory fixes one for all its targets (AMHD_REFERENCE_OPT_FLAG).
set(_amhd_geom_warnings -Wall -Wextra -Werror -pedantic)

function(amhd_reference_geometry_setup_target tgt)
  set_target_properties(${tgt} PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON
                                          CXX_EXTENSIONS OFF)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${tgt} PRIVATE ${AMHD_REFERENCE_OPT_FLAG} ${_amhd_geom_warnings}
                                          -fno-fast-math -ffp-contract=off)
    if(AMHD_SANITIZE)
      set(_san -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all)
      target_compile_options(${tgt} PRIVATE ${_san})
      target_link_options(${tgt} PRIVATE ${_san})
    endif()
  endif()
endfunction()

set(_amhd_geom_public_headers ring_quadrature ring_measures ring_integrals ring_fields)

add_library(amhd_reference_geometry STATIC
  src/quadrature.cpp
  src/ring_measures.cpp
  src/ring_integrals.cpp
  src/ring_fields.cpp)
target_include_directories(amhd_reference_geometry
  PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_compile_features(amhd_reference_geometry PUBLIC cxx_std_17)

# Error type of the reference package.  Inside the package (target
# amhd_reference already defined by the parent) link it; standalone, compile
# the one source file and expose the one include directory directly.
if(TARGET amhd_reference)
  target_link_libraries(amhd_reference_geometry PUBLIC amhd_reference)
  message(STATUS "amhd_reference_geometry: using ReferenceError from target amhd_reference")
else()
  target_sources(amhd_reference_geometry PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src/error.cpp)
  target_include_directories(amhd_reference_geometry
    PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/../include)
  message(STATUS "amhd_reference_geometry: compiling ../src/error.cpp (no amhd_reference target)")
endif()
amhd_reference_geometry_setup_target(amhd_reference_geometry)

# Every public header must compile in isolation (one generated TU each).
set(_amhd_geom_header_tus "")
foreach(_h ${_amhd_geom_public_headers})
  set(_tu ${CMAKE_CURRENT_BINARY_DIR}/header_check/${_h}.cpp)
  file(WRITE ${_tu}.in "#include \"amps_mhd_reference/${_h}.hpp\"\n")
  configure_file(${_tu}.in ${_tu} COPYONLY)
  list(APPEND _amhd_geom_header_tus ${_tu})
endforeach()
add_library(amhd_reference_geometry_header_check OBJECT ${_amhd_geom_header_tus})
target_include_directories(amhd_reference_geometry_header_check PRIVATE
  $<TARGET_PROPERTY:amhd_reference_geometry,INTERFACE_INCLUDE_DIRECTORIES>)
amhd_reference_geometry_setup_target(amhd_reference_geometry_header_check)

# ---------------------------------------------------------------------------
# Tests: plain executables, one printed line per check and a summary line,
# exit status 0 (all checks passed) or 1.
# ---------------------------------------------------------------------------
if(AMHD_REFERENCE_GEOMETRY_TOP_LEVEL)
  include(CTest)
endif()
if(NOT DEFINED BUILD_TESTING OR BUILD_TESTING)
  foreach(_t quadrature_engine ring_measures ring_sums ring_integrals flux_function
             torsional_wave)
    add_executable(amhd_reference_geometry_test_${_t} tests/test_${_t}.cpp)
    target_link_libraries(amhd_reference_geometry_test_${_t} PRIVATE amhd_reference_geometry)
    target_include_directories(amhd_reference_geometry_test_${_t}
      PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    amhd_reference_geometry_setup_target(amhd_reference_geometry_test_${_t})
    add_test(NAME amhd_reference.geometry.${_t} COMMAND amhd_reference_geometry_test_${_t})
    set_tests_properties(amhd_reference.geometry.${_t} PROPERTIES LABELS "reference" TIMEOUT 120)
  endforeach()
endif()
