# Independent radial reference code "R1" for the axisymmetric MHD library:
# spherically symmetric gas dynamics with gravity and heating, integrated in
# primitive variables with fourth-order differences and classical
# Runge-Kutta, and the response of two equilibria to a pressure pulse.
#
# Usable standalone:
#   cmake -S src/axisymmetric_mhd/reference/radial -B <dir>
#   cmake --build <dir>
#   cd <dir> && ctest -L '^reference$' --output-on-failure
#   cd <dir> && ctest -L '^reference-ladder$' --output-on-failure
# or from a parent project via add_subdirectory(radial).
#
# Independence rule: nothing here includes or links the solver under test.
# The only file used from outside this directory is the error type of the
# reference package (../include/amps_mhd_reference/error.hpp, ../src/error.cpp).
#
# Targets:
#   amhd_reference_radial               STATIC library (PUBLIC include dir include/)
#   amhd_reference_radial_header_check  OBJECT target: every public header compiles alone
#   amhd-radial-pulse                   program that writes one response file
# Tests (when BUILD_TESTING is on): amhd_reference.radial.*; label "reference"
# for the quick ones, "reference-ladder" for the production runs, which write
# their files to AMHD_REFERENCE_RADIAL_RUNS_DIR (default <build>/radial_runs).

cmake_minimum_required(VERSION 3.16)
project(amhd_reference_radial VERSION 1.0.0 LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(AMHD_REFERENCE_RADIAL_TOP_LEVEL ON)
else()
  set(AMHD_REFERENCE_RADIAL_TOP_LEVEL OFF)
endif()

if(AMHD_REFERENCE_RADIAL_TOP_LEVEL)
  if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  endif()
  # Same switch as the parent library: instrument every target with the
  # address and undefined-behaviour sanitizers.
  option(AMHD_SANITIZE "Build the radial reference with -fsanitize=address,undefined" OFF)
endif()

# IEEE semantics are required: the response is a small difference of two runs
# and the closed-form qualification resolves 1e-9 of the background (error.hpp
# also refuses __FAST_MATH__ at compile time).
foreach(_flags_var CMAKE_CXX_FLAGS CMAKE_CXX_FLAGS_RELEASE CMAKE_CXX_FLAGS_DEBUG
                   CMAKE_CXX_FLAGS_RELWITHDEBINFO CMAKE_CXX_FLAGS_MINSIZEREL)
  if("${${_flags_var}}" MATCHES "fast-math|Ofast")
    message(FATAL_ERROR "amhd_reference_radial: ${_flags_var} contains -ffast-math/-Ofast; "
                        "the reference requires IEEE floating-point semantics")
  endif()
endforeach()

# Warnings are errors.  The optimisation level is the build type's (-O3 for
# the default Release) unless the reference package that includes this
# directory fixes one for all its targets (AMHD_REFERENCE_OPT_FLAG).
set(_amhd_radial_warnings -Wall -Wextra -Werror -pedantic)

function(amhd_reference_radial_setup_target tgt)
  set_target_properties(${tgt} PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON
                                          CXX_EXTENSIONS OFF)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${tgt} PRIVATE ${AMHD_REFERENCE_OPT_FLAG} ${_amhd_radial_warnings}
                                          -fno-fast-math -ffp-contract=off)
    if(AMHD_SANITIZE)
      set(_san -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all)
      target_compile_options(${tgt} PRIVATE ${_san})
      target_link_options(${tgt} PRIVATE ${_san})
    endif()
  endif()
endfunction()

set(_amhd_radial_public_headers model solver response response_file)

add_library(amhd_reference_radial STATIC
  src/model.cpp
  src/solver.cpp
  src/response.cpp
  src/response_file.cpp)
target_include_directories(amhd_reference_radial
  PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_compile_features(amhd_reference_radial PUBLIC cxx_std_17)

# Error type of the reference package.  Inside the package (target
# amhd_reference already defined by the parent) link it; standalone, compile
# the one source file and expose the one include directory directly.
if(TARGET amhd_reference)
  target_link_libraries(amhd_reference_radial PUBLIC amhd_reference)
  message(STATUS "amhd_reference_radial: using ReferenceError from target amhd_reference")
else()
  target_sources(amhd_reference_radial PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src/error.cpp)
  target_include_directories(amhd_reference_radial
    PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/../include)
  message(STATUS "amhd_reference_radial: compiling ../src/error.cpp (no amhd_reference target)")
endif()
amhd_reference_radial_setup_target(amhd_reference_radial)

# Every public header must compile in isolation (one generated TU each).
set(_amhd_radial_header_tus "")
foreach(_h ${_amhd_radial_public_headers})
  set(_tu ${CMAKE_CURRENT_BINARY_DIR}/header_check/${_h}.cpp)
  file(WRITE ${_tu}.in "#include \"amps_mhd_reference_radial/${_h}.hpp\"\n")
  configure_file(${_tu}.in ${_tu} COPYONLY)
  list(APPEND _amhd_radial_header_tus ${_tu})
endforeach()
add_library(amhd_reference_radial_header_check OBJECT ${_amhd_radial_header_tus})
target_include_directories(amhd_reference_radial_header_check PRIVATE
  $<TARGET_PROPERTY:amhd_reference_radial,INTERFACE_INCLUDE_DIRECTORIES>)
amhd_reference_radial_setup_target(amhd_reference_radial_header_check)

# The program: amhd-radial-pulse --equilibrium wind|static --points N --output FILE
add_executable(amhd-radial-pulse apps/amhd_radial_pulse.cpp)
target_link_libraries(amhd-radial-pulse PRIVATE amhd_reference_radial)
amhd_reference_radial_setup_target(amhd-radial-pulse)

# ---------------------------------------------------------------------------
# Tests: plain executables, one printed line per check and a summary line,
# exit status 0 (all checks passed) or 1.
# ---------------------------------------------------------------------------
if(AMHD_REFERENCE_RADIAL_TOP_LEVEL)
  include(CTest)
endif()
if(NOT DEFINED BUILD_TESTING OR BUILD_TESTING)
  # Directory of the production files and of qualification.txt.
  set(AMHD_REFERENCE_RADIAL_RUNS_DIR "${CMAKE_BINARY_DIR}/radial_runs" CACHE PATH
      "Directory that receives the production responses of the radial reference")
  # Scratch files of the quick tests (file round trip, program).
  set(_amhd_radial_scratch ${CMAKE_CURRENT_BINARY_DIR}/radial_test_scratch)
  file(MAKE_DIRECTORY ${_amhd_radial_scratch})

  foreach(_t model differences equilibrium_drift closed_form convergence evaluator
             response_file program pulse_diagnostics production_ladder)
    add_executable(amhd_reference_radial_test_${_t} tests/test_${_t}.cpp)
    target_link_libraries(amhd_reference_radial_test_${_t} PRIVATE amhd_reference_radial)
    target_include_directories(amhd_reference_radial_test_${_t}
      PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    amhd_reference_radial_setup_target(amhd_reference_radial_test_${_t})
  endforeach()

  # Quick tests: each well under two minutes on one loaded core.
  foreach(_t model differences equilibrium_drift closed_form convergence evaluator
             pulse_diagnostics)
    add_test(NAME amhd_reference.radial.${_t} COMMAND amhd_reference_radial_test_${_t})
  endforeach()
  add_test(NAME amhd_reference.radial.response_file
           COMMAND amhd_reference_radial_test_response_file ${_amhd_radial_scratch})
  add_test(NAME amhd_reference.radial.program
           COMMAND amhd_reference_radial_test_program $<TARGET_FILE:amhd-radial-pulse>
                   ${_amhd_radial_scratch})
  foreach(_t model differences equilibrium_drift closed_form convergence evaluator
             response_file program pulse_diagnostics)
    set_tests_properties(amhd_reference.radial.${_t} PROPERTIES LABELS "reference" TIMEOUT 900)
  endforeach()

  # Production runs: the four response files and qualification.txt.
  add_test(NAME amhd_reference.radial.production_ladder
           COMMAND amhd_reference_radial_test_production_ladder ${AMHD_REFERENCE_RADIAL_RUNS_DIR})
  set_tests_properties(amhd_reference.radial.production_ladder PROPERTIES
                       LABELS "reference-ladder" TIMEOUT 3600)
endif()
