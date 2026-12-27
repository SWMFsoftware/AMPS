# Independent reference solutions ("oracles") for the planar pack of the
# axisymmetric ideal-MHD library (proposal v3, Sections 9.2-9.3, 10, 10A, E1).
#
# Usable standalone:
#   cmake -S src/axisymmetric_mhd/reference -B <dir> && cmake --build <dir>
#   ctest --test-dir <dir> -L reference          (CMake >= 3.20 for --test-dir;
#                                                 otherwise: cd <dir> && ctest -L reference)
# or from a parent project via add_subdirectory(reference).
#
# Independence rule: nothing here includes or links the solver under test.
# Targets:
#   amhd_reference                 STATIC library (PUBLIC include dir include/)
#   amhd-lagrangian-piston         Lagrangian piston reference program
#   amhd-reference-check-piston    analytic self-verification of its output
#   amhd_reference_header_check    OBJECT target: every public header compiles alone
# Tests (when BUILD_TESTING is on): label "reference" (each < ~2 min unloaded)
# and label "reference-ladder" (finer resolution levels, minutes to hours).
# CTest -L takes a regular expression: select exactly with -L '^reference$'.

cmake_minimum_required(VERSION 3.16)
project(amhd_reference VERSION 1.0.0 LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(AMHD_REFERENCE_TOP_LEVEL ON)
else()
  set(AMHD_REFERENCE_TOP_LEVEL OFF)
endif()

if(AMHD_REFERENCE_TOP_LEVEL AND NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# IEEE semantics are required (see include/amps_mhd_reference/error.hpp, which
# also refuses __FAST_MATH__ at compile time).
foreach(_flags_var CMAKE_CXX_FLAGS CMAKE_CXX_FLAGS_RELEASE CMAKE_CXX_FLAGS_DEBUG
                   CMAKE_CXX_FLAGS_RELWITHDEBINFO CMAKE_CXX_FLAGS_MINSIZEREL)
  if("${${_flags_var}}" MATCHES "fast-math|Ofast")
    message(FATAL_ERROR "amhd_reference: ${_flags_var} contains -ffast-math/-Ofast; "
                        "the reference requires IEEE floating-point semantics")
  endif()
endforeach()

# The brief fixes -std=c++17 -O2 -Wall -Wextra -Werror -pedantic.  The
# optimisation flag is appended after the build-type flags, so it wins.
set(AMHD_REFERENCE_OPT_FLAG "-O2" CACHE STRING "Optimisation flag of the reference targets")
set(_amhd_ref_warnings -Wall -Wextra -Werror -pedantic)

# Floating point as in the parent library: no fast-math, no FMA contraction.
# Under a parent's AMHD_SANITIZE=ON the reference is instrumented as well.
function(amhd_reference_setup_target tgt)
  set_target_properties(${tgt} PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON
                                          CXX_EXTENSIONS OFF)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${tgt} PRIVATE ${AMHD_REFERENCE_OPT_FLAG} ${_amhd_ref_warnings}
                                          -fno-fast-math -ffp-contract=off)
    if(AMHD_SANITIZE)
      set(_san -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all)
      target_compile_options(${tgt} PRIVATE ${_san})
      target_link_options(${tgt} PRIVATE ${_san})
    endif()
  endif()
endfunction()

set(_amhd_ref_public_headers error units planar_jump gas_riemann lagrangian_piston)
set(_amhd_ref_lib_sources
    src/error.cpp
    src/planar_jump.cpp
    src/leading_front.cpp
    src/gas_riemann.cpp
    src/lagrangian_piston.cpp
    src/lagrangian_piston_io.cpp)

add_library(amhd_reference STATIC ${_amhd_ref_lib_sources})
target_include_directories(amhd_reference
  PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_compile_features(amhd_reference PUBLIC cxx_std_17)
amhd_reference_setup_target(amhd_reference)

# Every public header must compile in isolation (one generated TU each).
set(_amhd_ref_header_tus "")
foreach(_h ${_amhd_ref_public_headers})
  set(_tu ${CMAKE_CURRENT_BINARY_DIR}/header_check/${_h}.cpp)
  file(WRITE ${_tu}.in "#include \"amps_mhd_reference/${_h}.hpp\"\n")
  configure_file(${_tu}.in ${_tu} COPYONLY)
  list(APPEND _amhd_ref_header_tus ${_tu})
endforeach()
add_library(amhd_reference_header_check OBJECT ${_amhd_ref_header_tus})
target_include_directories(amhd_reference_header_check PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
amhd_reference_setup_target(amhd_reference_header_check)

# Build identity: SHA-256 over the reference sources (path + content digest),
# recomputed whenever a source changes, and the enclosing git HEAD.
file(GLOB_RECURSE _amhd_ref_digest_inputs LIST_DIRECTORIES false
     ${CMAKE_CURRENT_SOURCE_DIR}/CMakeLists.txt
     ${CMAKE_CURRENT_SOURCE_DIR}/include/*.hpp
     ${CMAKE_CURRENT_SOURCE_DIR}/src/*.hpp
     ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp
     ${CMAKE_CURRENT_SOURCE_DIR}/apps/*.cpp)
list(SORT _amhd_ref_digest_inputs)
set(_amhd_ref_digest_text "")
foreach(_f ${_amhd_ref_digest_inputs})
  file(SHA256 ${_f} _fh)
  file(RELATIVE_PATH _rel ${CMAKE_CURRENT_SOURCE_DIR} ${_f})
  string(APPEND _amhd_ref_digest_text "${_fh}  ${_rel}\n")
endforeach()
string(SHA256 AMHD_REFERENCE_SOURCE_DIGEST "${_amhd_ref_digest_text}")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${_amhd_ref_digest_inputs})
set(AMHD_REFERENCE_GIT_REVISION "unknown")
find_package(Git QUIET)
if(GIT_FOUND)
  execute_process(COMMAND ${GIT_EXECUTABLE} rev-parse --short=12 HEAD
                  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                  OUTPUT_VARIABLE _rev OUTPUT_STRIP_TRAILING_WHITESPACE
                  RESULT_VARIABLE _rev_status ERROR_QUIET)
  if(_rev_status EQUAL 0 AND _rev)
    set(AMHD_REFERENCE_GIT_REVISION "${_rev}")
  endif()
endif()
message(STATUS "amhd_reference: source digest ${AMHD_REFERENCE_SOURCE_DIGEST}, git HEAD ${AMHD_REFERENCE_GIT_REVISION}")

add_executable(amhd-lagrangian-piston apps/amhd_lagrangian_piston.cpp)
target_link_libraries(amhd-lagrangian-piston PRIVATE amhd_reference)
target_compile_definitions(amhd-lagrangian-piston PRIVATE
  AMHD_REFERENCE_SOURCE_DIGEST="${AMHD_REFERENCE_SOURCE_DIGEST}"
  AMHD_REFERENCE_GIT_REVISION="${AMHD_REFERENCE_GIT_REVISION}")
amhd_reference_setup_target(amhd-lagrangian-piston)

add_executable(amhd-reference-check-piston apps/amhd_reference_check_piston.cpp)
target_link_libraries(amhd-reference-check-piston PRIVATE amhd_reference)
amhd_reference_setup_target(amhd-reference-check-piston)

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
if(AMHD_REFERENCE_TOP_LEVEL)
  include(CTest)
endif()
if(NOT DEFINED BUILD_TESTING OR BUILD_TESTING)
  foreach(_t planar_jump leading_front gas_riemann)
    add_executable(amhd_reference_test_${_t} tests/test_${_t}.cpp)
    target_link_libraries(amhd_reference_test_${_t} PRIVATE amhd_reference)
    target_include_directories(amhd_reference_test_${_t} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    amhd_reference_setup_target(amhd_reference_test_${_t})
    add_test(NAME amhd_reference.${_t} COMMAND amhd_reference_test_${_t})
    # (The parent project's 'general' group runs these same executables
    # through amhd-receipt --wrap so that each writes a receipt row.)
    set_tests_properties(amhd_reference.${_t} PROPERTIES LABELS "reference" TIMEOUT 120)
  endforeach()

  # Lagrangian piston runs write into the build tree (test artifacts; the
  # explicit --overwrite lets a re-run of ctest replace them).  Each run test
  # is a fixture for its analytic/self-consistency check.
  set(_amhd_ref_runs ${CMAKE_CURRENT_BINARY_DIR}/reference_runs)
  file(MAKE_DIRECTORY ${_amhd_ref_runs})

  # name  label  mode  intervals  dt_factor  ramp_s  timeout_s
  function(amhd_reference_piston_test name label mode intervals dtf ramp timeout)
    set(_file ${_amhd_ref_runs}/${name}.txt)
    add_test(NAME amhd_reference.${name}.run
             COMMAND amhd-lagrangian-piston --intervals-per-2e9 ${intervals}
                     --dt-factor ${dtf} --ramp-s ${ramp} --output ${_file} --overwrite)
    set_tests_properties(amhd_reference.${name}.run PROPERTIES
                         LABELS "${label}" TIMEOUT ${timeout}
                         FIXTURES_SETUP amhd_reference_${name})
    if(mode STREQUAL "ramp")
      set(_extra --expect-wall-position-m 2.24e8)
    else()
      set(_extra "")
    endif()
    add_test(NAME amhd_reference.${name}.check
             COMMAND amhd-reference-check-piston --input ${_file} --mode ${mode} ${_extra})
    set_tests_properties(amhd_reference.${name}.check PROPERTIES
                         LABELS "${label}" TIMEOUT 120
                         FIXTURES_REQUIRED amhd_reference_${name})
  endfunction()

  # Negative tests of the program contract (cheap: 2560 intervals per 2e9 m).
  # (a) A domain too short for the 180 s disturbance must be refused with
  #     CAUSAL_BUFFER_CONSUMED (exit 2, no output) -- never silently truncated.
  add_test(NAME amhd_reference.piston_refuses_short_domain
           COMMAND amhd-lagrangian-piston --ramp-s 0 --intervals-per-2e9 2560
                   --domain-m 2e8 --output ${_amhd_ref_runs}/short_domain.txt --overwrite)
  set_tests_properties(amhd_reference.piston_refuses_short_domain PROPERTIES
                       LABELS "reference" TIMEOUT 120
                       PASS_REGULAR_EXPRESSION "CAUSAL_BUFFER_CONSUMED")
  # (b) An existing result must not be overwritten without --overwrite.
  add_test(NAME amhd_reference.piston_coarse_result
           COMMAND amhd-lagrangian-piston --ramp-s 40 --intervals-per-2e9 2560
                   --output ${_amhd_ref_runs}/coarse_2560.txt --overwrite)
  set_tests_properties(amhd_reference.piston_coarse_result PROPERTIES
                       LABELS "reference" TIMEOUT 120
                       FIXTURES_SETUP amhd_reference_coarse_2560)
  add_test(NAME amhd_reference.piston_refuses_overwrite
           COMMAND amhd-lagrangian-piston --ramp-s 40 --intervals-per-2e9 2560
                   --output ${_amhd_ref_runs}/coarse_2560.txt)
  set_tests_properties(amhd_reference.piston_refuses_overwrite PROPERTIES
                       LABELS "reference" TIMEOUT 120
                       FIXTURES_REQUIRED amhd_reference_coarse_2560
                       PASS_REGULAR_EXPRESSION "refusing to overwrite")

  # Self-verification (Section 9.3 item 1) at the coarsest proposal level.
  amhd_reference_piston_test(piston_sudden_25600 reference sudden 25600 1 0 900)
  amhd_reference_piston_test(piston_ramp_25600 reference ramp 25600 1 40 900)
  # Reference-uncertainty ladder (Section 9.3 item 2): spatial levels and the
  # separately halved time step.  Minutes each; opt-in via -L reference-ladder.
  # (The parent project's planar-release group runs its own non-overwriting
  # ladder fixture, cmake/RunLagrangianReference.cmake, so these stand-alone
  # copies are kept out of its four verification groups.)
  amhd_reference_piston_test(piston_ramp_51200 reference-ladder ramp 51200 1 40 7200)
  amhd_reference_piston_test(piston_ramp_102400 reference-ladder ramp 102400 1 40 14400)
  amhd_reference_piston_test(piston_ramp_25600_dt05 reference-ladder ramp 25600 0.5 40 3600)
  amhd_reference_piston_test(piston_ramp_102400_dt05 reference-ladder ramp 102400 0.5 40 28800)
  amhd_reference_piston_test(piston_sudden_102400 reference-ladder sudden 102400 1 0 14400)
endif()
