# Independent cylindrical (R, z) finite-volume ideal-MHD reference for the
# magnetic-ring-1 verification problem of the axisymmetric MHD library
# (proposal v3, Section 12 item 2 and Appendix B2).
#
# Usable standalone:
#   cmake -S src/axisymmetric_mhd/reference/cylindrical -B <dir> -DCMAKE_BUILD_TYPE=Release
#   cmake --build <dir> --parallel 2
#   cd <dir> && ctest -L '^reference$' --output-on-failure
# or from the parent reference package via add_subdirectory(cylindrical).
#
# Independence rule: nothing here includes or links the solver under test.
# The only file used from outside this directory is the shared reference
# error type (../include/amps_mhd_reference/error.hpp, ../src/error.cpp).
#
# Targets:
#   amhd_reference_cylindrical        STATIC library (PUBLIC include dir include/)
#   amhd-cylindrical-ring             the reference program
#   amhd-cylindrical-ring-compare     refinement / domain differences of result files
# Tests (when BUILD_TESTING is on): label "reference" (each < ~2 min unloaded
# in a Release build) and "reference-ladder" (the full production ladder).
# CTest -L takes a regular expression: select exactly with -L '^reference$'.

cmake_minimum_required(VERSION 3.16)
project(amhd_reference_cylindrical VERSION 1.0.0 LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(AMHD_CYLINDRICAL_TOP_LEVEL ON)
else()
  set(AMHD_CYLINDRICAL_TOP_LEVEL OFF)
endif()

if(AMHD_CYLINDRICAL_TOP_LEVEL AND NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# IEEE semantics are required (error.hpp also refuses __FAST_MATH__).
foreach(_flags_var CMAKE_CXX_FLAGS CMAKE_CXX_FLAGS_RELEASE CMAKE_CXX_FLAGS_DEBUG
                   CMAKE_CXX_FLAGS_RELWITHDEBINFO CMAKE_CXX_FLAGS_MINSIZEREL)
  if("${${_flags_var}}" MATCHES "fast-math|Ofast")
    message(FATAL_ERROR "amhd_reference_cylindrical: ${_flags_var} contains "
                        "-ffast-math/-Ofast; the reference requires IEEE semantics")
  endif()
endforeach()

# Optimisation: -O3 as required by the brief; a Debug build uses -O1 so that
# the bounds-checked, sanitised tests finish in reasonable time.  The flag is
# appended after the build-type flags, so it wins.
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
  set(_amhd_cyl_default_opt "-O1")
  set(_amhd_cyl_debug ON)
else()
  set(_amhd_cyl_default_opt "-O3")
  set(_amhd_cyl_debug OFF)
endif()
set(AMHD_CYLINDRICAL_OPT_FLAG "${_amhd_cyl_default_opt}" CACHE STRING
    "Optimisation flag of the cylindrical reference targets")
option(AMHD_CYLINDRICAL_SANITIZE
       "Build the cylindrical reference with -fsanitize=address,undefined" OFF)
# Reduced problem sizes for the tests (same checks, coarser meshes; the
# convergence-order gates that need fine meshes are reported as not run).
option(AMHD_CYLINDRICAL_QUICK_TESTS
       "Run the cylindrical reference tests in their reduced --quick form"
       ${_amhd_cyl_debug})

set(_amhd_cyl_warnings -Wall -Wextra -Werror -pedantic)

function(amhd_cylindrical_setup_target tgt)
  set_target_properties(${tgt} PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON
                                          CXX_EXTENSIONS OFF)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${tgt} PRIVATE ${AMHD_CYLINDRICAL_OPT_FLAG} ${_amhd_cyl_warnings}
                                          -fno-fast-math -ffp-contract=off)
    # The parent's AMHD_SANITIZE instruments the reference as well.
    if(AMHD_CYLINDRICAL_SANITIZE OR AMHD_SANITIZE)
      set(_san -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all)
      target_compile_options(${tgt} PRIVATE ${_san})
      target_link_options(${tgt} PRIVATE ${_san})
    endif()
  endif()
  # Range-checked array access in Debug builds (grid.hpp).
  target_compile_definitions(${tgt} PRIVATE $<$<CONFIG:Debug>:AMHD_CYLINDRICAL_BOUNDS_CHECK>)
endfunction()

set(_amhd_cyl_sources
    src/grid.cpp
    src/analytic_fields.cpp
    src/solver.cpp
    src/ring_problem.cpp
    src/ring_io.cpp
    src/linear_ring.cpp)

# Shared reference error type: link the parent library when this directory is
# part of it, otherwise compile the one source file directly.
set(_amhd_cyl_parent ${CMAKE_CURRENT_SOURCE_DIR}/..)
if(TARGET amhd_reference)
  add_library(amhd_reference_cylindrical STATIC ${_amhd_cyl_sources})
  target_link_libraries(amhd_reference_cylindrical PUBLIC amhd_reference)
else()
  add_library(amhd_reference_cylindrical STATIC ${_amhd_cyl_sources}
              ${_amhd_cyl_parent}/src/error.cpp)
  target_include_directories(amhd_reference_cylindrical PUBLIC ${_amhd_cyl_parent}/include)
endif()
target_include_directories(amhd_reference_cylindrical PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(amhd_reference_cylindrical PUBLIC cxx_std_17)
amhd_cylindrical_setup_target(amhd_reference_cylindrical)

# Build identity: SHA-256 over the sources of this directory (path + content
# digest), recomputed whenever a source changes, and the enclosing git HEAD
# (read only).
file(GLOB_RECURSE _amhd_cyl_digest_inputs LIST_DIRECTORIES false
     ${CMAKE_CURRENT_SOURCE_DIR}/CMakeLists.txt
     ${CMAKE_CURRENT_SOURCE_DIR}/include/*.hpp
     ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp
     ${CMAKE_CURRENT_SOURCE_DIR}/apps/*.cpp)
list(SORT _amhd_cyl_digest_inputs)
set(_amhd_cyl_digest_text "")
foreach(_f ${_amhd_cyl_digest_inputs})
  file(SHA256 ${_f} _fh)
  file(RELATIVE_PATH _rel ${CMAKE_CURRENT_SOURCE_DIR} ${_f})
  string(APPEND _amhd_cyl_digest_text "${_fh}  ${_rel}\n")
endforeach()
string(SHA256 AMHD_CYLINDRICAL_SOURCE_DIGEST "${_amhd_cyl_digest_text}")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${_amhd_cyl_digest_inputs})
set(AMHD_CYLINDRICAL_GIT_REVISION "unknown")
find_package(Git QUIET)
if(GIT_FOUND)
  execute_process(COMMAND ${GIT_EXECUTABLE} rev-parse --short=12 HEAD
                  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                  OUTPUT_VARIABLE _rev OUTPUT_STRIP_TRAILING_WHITESPACE
                  RESULT_VARIABLE _rev_status ERROR_QUIET)
  if(_rev_status EQUAL 0 AND _rev)
    set(AMHD_CYLINDRICAL_GIT_REVISION "${_rev}")
  endif()
endif()
message(STATUS "amhd_reference_cylindrical: source digest ${AMHD_CYLINDRICAL_SOURCE_DIGEST}, "
               "git HEAD ${AMHD_CYLINDRICAL_GIT_REVISION}")

add_executable(amhd-cylindrical-ring apps/amhd_cylindrical_ring.cpp)
target_link_libraries(amhd-cylindrical-ring PRIVATE amhd_reference_cylindrical)
target_compile_definitions(amhd-cylindrical-ring PRIVATE
  AMHD_CYLINDRICAL_SOURCE_DIGEST="${AMHD_CYLINDRICAL_SOURCE_DIGEST}"
  AMHD_CYLINDRICAL_GIT_REVISION="${AMHD_CYLINDRICAL_GIT_REVISION}")
amhd_cylindrical_setup_target(amhd-cylindrical-ring)

add_executable(amhd-cylindrical-ring-compare apps/amhd_cylindrical_ring_compare.cpp)
target_link_libraries(amhd-cylindrical-ring-compare PRIVATE amhd_reference_cylindrical)
amhd_cylindrical_setup_target(amhd-cylindrical-ring-compare)

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
if(AMHD_CYLINDRICAL_TOP_LEVEL)
  include(CTest)
endif()
if(NOT DEFINED BUILD_TESTING OR BUILD_TESTING)
  if(AMHD_CYLINDRICAL_QUICK_TESTS)
    set(_amhd_cyl_quick --quick)
  else()
    set(_amhd_cyl_quick "")
  endif()
  # Self-verification programs: one line per check, final summary, exit 0/1.
  #   operators     stencils, quadrature, Bessel functions, analytic fields
  #   background    (a) uniform state preserved to round-off
  #   conservation  (b) div B, (c) budgets with boundary receipts
  #   homologous    (d) exact nonlinear solution with a magnetic field
  #   bessel_mode   (d) linear fast and slow eigenmodes, order of convergence
  #   linear_ring   (d) small-amplitude ring against the Hankel-Fourier solution
  #   ring          (e) self-convergence, (f) symmetry, amplitude scaling,
  #                 flank quadrature, domain and time-step independence
  foreach(_t operators background conservation homologous bessel_mode linear_ring ring)
    add_executable(amhd_reference_cylindrical_test_${_t} tests/test_${_t}.cpp)
    target_link_libraries(amhd_reference_cylindrical_test_${_t}
                          PRIVATE amhd_reference_cylindrical)
    target_include_directories(amhd_reference_cylindrical_test_${_t}
                               PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    amhd_cylindrical_setup_target(amhd_reference_cylindrical_test_${_t})
    add_test(NAME amhd_reference_cylindrical.${_t}
             COMMAND amhd_reference_cylindrical_test_${_t} ${_amhd_cyl_quick})
    set_tests_properties(amhd_reference_cylindrical.${_t} PROPERTIES
                         LABELS "reference" TIMEOUT 1800)
  endforeach()

  # Program contract: exit codes 0 (success), 1 (usage or configuration error,
  # nothing written), 2 (run failure), 3 (output written, self-check or gate
  # failed).  tests/expect_exit.cmake checks the exit code AND the message.
  # Results go to the build tree (test artifacts; the explicit --overwrite
  # lets a re-run of ctest replace them).
  set(_amhd_cyl_runs ${CMAKE_CURRENT_BINARY_DIR}/cylindrical_runs)
  file(MAKE_DIRECTORY ${_amhd_cyl_runs})
  set(_amhd_cyl_ring $<TARGET_FILE:amhd-cylindrical-ring>)
  set(_amhd_cyl_compare $<TARGET_FILE:amhd-cylindrical-ring-compare>)
  function(amhd_cylindrical_cli_test name code regex)
    string(REPLACE ";" "|" _line "${ARGN}")
    add_test(NAME amhd_reference_cylindrical.${name}
             COMMAND ${CMAKE_COMMAND} "-DCOMMAND_LINE=${_line}" -DEXPECT_EXIT=${code}
                     "-DEXPECT_REGEX=${regex}"
                     -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/expect_exit.cmake)
    set_tests_properties(amhd_reference_cylindrical.${name} PROPERTIES
                         LABELS "reference" TIMEOUT 1800)
  endfunction()
  # (1) usage errors return 1 and write nothing.
  amhd_cylindrical_cli_test(cli_requires_output 1 "--output is required"
                            ${_amhd_cyl_ring} --cells-per-r0 64)
  amhd_cylindrical_cli_test(cli_rejects_unknown_option 1 "unknown option"
                            ${_amhd_cyl_ring} --no-such-option)
  # (2) a mesh whose cell edges do not coincide with the bin edges is refused.
  amhd_cylindrical_cli_test(cli_refuses_misaligned_mesh 1 "not a whole number of cells"
                            ${_amhd_cyl_ring} --cells-per-r0 100
                            --output ${_amhd_cyl_runs}/misaligned.txt --overwrite)
  # (3) a coarse run, (4) the refusal to overwrite it, (5) a second resolution
  #     and (6) the comparison program on the pair.
  amhd_cylindrical_cli_test(cli_run_64 0 "self-checks: OK"
                            ${_amhd_cyl_ring} --cells-per-r0 64
                            --output ${_amhd_cyl_runs}/ring_64.txt --overwrite)
  set_tests_properties(amhd_reference_cylindrical.cli_run_64 PROPERTIES
                       FIXTURES_SETUP amhd_cyl_ring_64)
  amhd_cylindrical_cli_test(cli_refuses_overwrite 1 "refusing to overwrite"
                            ${_amhd_cyl_ring} --cells-per-r0 64
                            --output ${_amhd_cyl_runs}/ring_64.txt)
  set_tests_properties(amhd_reference_cylindrical.cli_refuses_overwrite PROPERTIES
                       FIXTURES_REQUIRED amhd_cyl_ring_64)
  amhd_cylindrical_cli_test(cli_run_128 0 "self-checks: OK"
                            ${_amhd_cyl_ring} --cells-per-r0 128
                            --output ${_amhd_cyl_runs}/ring_128.txt --overwrite)
  set_tests_properties(amhd_reference_cylindrical.cli_run_128 PROPERTIES
                       FIXTURES_SETUP amhd_cyl_ring_128)
  # (7) a domain so small that the pulse reaches its boundary: the file is
  #     written, the boundary self-check fails, exit code 3.
  amhd_cylindrical_cli_test(cli_small_domain_fails_self_check 3 "boundary_max_rel_perturbation"
                            ${_amhd_cyl_ring} --cells-per-r0 64
                            --r-min 1.0875 --r-max 1.7125 --z-min 0.1875 --z-max 0.8125
                            --output ${_amhd_cyl_runs}/ring_64_too_small.txt --overwrite)
  # 64 against 128 cells per r0 differ by a few 1e-3 of the norms: the default
  # 1 % gate passes; an impossible 1e-6 gate must fail with exit code 3.
  amhd_cylindrical_cli_test(cli_compare 0 "gates: PASS"
                            ${_amhd_cyl_compare} ${_amhd_cyl_runs}/ring_64.txt
                            ${_amhd_cyl_runs}/ring_128.txt)
  amhd_cylindrical_cli_test(cli_compare_gate_trips 3 "gates: FAIL"
                            ${_amhd_cyl_compare} ${_amhd_cyl_runs}/ring_64.txt
                            ${_amhd_cyl_runs}/ring_128.txt --max-refinement 1e-6)
  amhd_cylindrical_cli_test(cli_compare_missing_file 2 "cannot open"
                            ${_amhd_cyl_compare} ${_amhd_cyl_runs}/ring_64.txt
                            ${_amhd_cyl_runs}/no_such_file.txt)
  foreach(_t cli_compare cli_compare_gate_trips cli_compare_missing_file)
    set_tests_properties(amhd_reference_cylindrical.${_t} PROPERTIES
                         FIXTURES_REQUIRED "amhd_cyl_ring_64;amhd_cyl_ring_128")
  endforeach()

  # Production ladder (minutes; opt-in via -L reference-ladder): three
  # resolutions on the default domain, one on a larger domain, the refinement
  # and domain gates of proposal Section 12 item 3 and Appendix B2, and the
  # 512 cells per r0 comparison with the linear spectral solution.
  if(NOT AMHD_CYLINDRICAL_QUICK_TESTS)
    function(amhd_cylindrical_ladder_run name cells)
      add_test(NAME amhd_reference_cylindrical.ladder_${name}
               COMMAND ${_amhd_cyl_ring} --cells-per-r0 ${cells} ${ARGN}
                       --output ${_amhd_cyl_runs}/ladder_${name}.txt --overwrite)
      set_tests_properties(amhd_reference_cylindrical.ladder_${name} PROPERTIES
                           LABELS "reference-ladder" TIMEOUT 3600
                           FIXTURES_SETUP amhd_cyl_ladder)
    endfunction()
    amhd_cylindrical_ladder_run(256 256)
    amhd_cylindrical_ladder_run(512 512)
    amhd_cylindrical_ladder_run(1024 1024)
    amhd_cylindrical_ladder_run(512_large 512 --r-min 0.65 --r-max 2.15 --z-min -0.25 --z-max 1.25)
    add_test(NAME amhd_reference_cylindrical.ladder_refinement_gate
             COMMAND ${_amhd_cyl_compare} ${_amhd_cyl_runs}/ladder_256.txt
                     ${_amhd_cyl_runs}/ladder_512.txt ${_amhd_cyl_runs}/ladder_1024.txt)
    add_test(NAME amhd_reference_cylindrical.ladder_domain_gate
             COMMAND ${_amhd_cyl_compare} ${_amhd_cyl_runs}/ladder_512.txt
                     ${_amhd_cyl_runs}/ladder_512_large.txt)
    foreach(_t ladder_refinement_gate ladder_domain_gate)
      set_tests_properties(amhd_reference_cylindrical.${_t} PROPERTIES
                           LABELS "reference-ladder" TIMEOUT 120
                           FIXTURES_REQUIRED amhd_cyl_ladder)
    endforeach()
    add_test(NAME amhd_reference_cylindrical.ladder_linear_ring_512
             COMMAND amhd_reference_cylindrical_test_linear_ring --fine)
    set_tests_properties(amhd_reference_cylindrical.ladder_linear_ring_512 PROPERTIES
                         LABELS "reference-ladder" TIMEOUT 3600)
  endif()
endif()
