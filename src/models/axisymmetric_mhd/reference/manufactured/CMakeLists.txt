# Reference package R3: MANUFACTURED flow field with an analytic shock front
# and an analytic material contact, with exact answers for everything a shock
# tracker measures.  The field is manufactured: it is NOT a solution of the
# equations of motion.
#
# Usable standalone:
#   cmake -S src/axisymmetric_mhd/reference/manufactured -B <dir>
#   cmake --build <dir>
#   cd <dir> && ctest -L '^reference$' --output-on-failure
# or from a parent project via add_subdirectory(manufactured).
#
# Independence rule: nothing here includes or links the solver under test or a
# shock tracker.  The only files used from outside this directory are the
# error type and the planar jump roots of the reference package
# (../include/amps_mhd_reference/{error,planar_jump}.hpp, ../src/error.cpp,
# ../src/planar_jump.cpp).
#
# Targets:
#   amhd_reference_manufactured               STATIC library (PUBLIC include dir include/)
#   amhd_reference_manufactured_header_check  OBJECT target: every public header compiles alone
# Tests (when BUILD_TESTING is on): amhd_reference.manufactured.*, label
# "reference".

cmake_minimum_required(VERSION 3.16)
project(amhd_reference_manufactured VERSION 1.0.0 LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(AMHD_REFERENCE_MANUFACTURED_TOP_LEVEL ON)
else()
  set(AMHD_REFERENCE_MANUFACTURED_TOP_LEVEL OFF)
endif()

if(AMHD_REFERENCE_MANUFACTURED_TOP_LEVEL)
  if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  endif()
  # Same switch as the parent library: instrument every target with the
  # address and undefined-behaviour sanitizers.
  option(AMHD_SANITIZE "Build the manufactured reference with -fsanitize=address,undefined" OFF)
endif()

# IEEE semantics are required: the root brackets of the jump solver and the
# exact zeros of the field are destroyed by value-changing optimisations
# (error.hpp also refuses __FAST_MATH__ at compile time).
foreach(_flags_var CMAKE_CXX_FLAGS CMAKE_CXX_FLAGS_RELEASE CMAKE_CXX_FLAGS_DEBUG
                   CMAKE_CXX_FLAGS_RELWITHDEBINFO CMAKE_CXX_FLAGS_MINSIZEREL)
  if("${${_flags_var}}" MATCHES "fast-math|Ofast")
    message(FATAL_ERROR "amhd_reference_manufactured: ${_flags_var} contains -ffast-math/-Ofast; "
                        "the reference requires IEEE floating-point semantics")
  endif()
endforeach()

# Warnings are errors.  The optimisation level is the build type's (-O3 for
# the default Release) unless the reference package that includes this
# directory fixes one for all its targets (AMHD_REFERENCE_OPT_FLAG).
set(_amhd_manu_warnings -Wall -Wextra -Werror -pedantic)

function(amhd_reference_manufactured_setup_target tgt)
  set_target_properties(${tgt} PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON
                                          CXX_EXTENSIONS OFF)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${tgt} PRIVATE ${AMHD_REFERENCE_OPT_FLAG} ${_amhd_manu_warnings}
                                          -fno-fast-math -ffp-contract=off)
    if(AMHD_SANITIZE)
      set(_san -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all)
      target_compile_options(${tgt} PRIVATE ${_san})
      target_link_options(${tgt} PRIVATE ${_san})
    endif()
  endif()
endfunction()

set(_amhd_manu_public_headers parameters surfaces field cell_means)

add_library(amhd_reference_manufactured STATIC
  src/parameters.cpp
  src/surfaces.cpp
  src/field.cpp
  src/cell_means.cpp)
target_include_directories(amhd_reference_manufactured
  PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_compile_features(amhd_reference_manufactured PUBLIC cxx_std_17)

# Error type and planar jump roots of the reference package.  Inside the
# package (target amhd_reference already defined by the parent) link it;
# standalone, compile the two source files and expose the one include
# directory directly.  planar_jump.cpp needs nothing but error.cpp.
if(TARGET amhd_reference)
  target_link_libraries(amhd_reference_manufactured PUBLIC amhd_reference)
  message(STATUS "amhd_reference_manufactured: using the jump roots of target amhd_reference")
else()
  target_sources(amhd_reference_manufactured PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/../src/error.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/../src/planar_jump.cpp)
  target_include_directories(amhd_reference_manufactured
    PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/../include)
  message(STATUS "amhd_reference_manufactured: compiling ../src/error.cpp and "
                 "../src/planar_jump.cpp (no amhd_reference target)")
endif()
amhd_reference_manufactured_setup_target(amhd_reference_manufactured)

# Every public header must compile in isolation (one generated TU each).
set(_amhd_manu_header_tus "")
foreach(_h ${_amhd_manu_public_headers})
  set(_tu ${CMAKE_CURRENT_BINARY_DIR}/header_check/${_h}.cpp)
  file(WRITE ${_tu}.in "#include \"amps_mhd_reference_manufactured/${_h}.hpp\"\n")
  configure_file(${_tu}.in ${_tu} COPYONLY)
  list(APPEND _amhd_manu_header_tus ${_tu})
endforeach()
add_library(amhd_reference_manufactured_header_check OBJECT ${_amhd_manu_header_tus})
target_include_directories(amhd_reference_manufactured_header_check PRIVATE
  $<TARGET_PROPERTY:amhd_reference_manufactured,INTERFACE_INCLUDE_DIRECTORIES>)
amhd_reference_manufactured_setup_target(amhd_reference_manufactured_header_check)

# ---------------------------------------------------------------------------
# Tests: plain executables, one printed line per check and a summary line,
# exit status 0 (all checks passed) or 1.
# ---------------------------------------------------------------------------
if(AMHD_REFERENCE_MANUFACTURED_TOP_LEVEL)
  include(CTest)
endif()
if(NOT DEFINED BUILD_TESTING OR BUILD_TESTING)
  # Measured on one core: the longest test (quadrature) takes 52 s in a
  # Release build and 303 s in a Debug build with sanitizers.
  if(AMHD_SANITIZE)
    set(_amhd_manu_timeout_s 1800)
  else()
    set(_amhd_manu_timeout_s 300)
  endif()
  foreach(_t jump geometry field quadrature variants cuts)
    add_executable(amhd_reference_manufactured_test_${_t} tests/test_${_t}.cpp)
    target_link_libraries(amhd_reference_manufactured_test_${_t}
      PRIVATE amhd_reference_manufactured)
    target_include_directories(amhd_reference_manufactured_test_${_t}
      PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    amhd_reference_manufactured_setup_target(amhd_reference_manufactured_test_${_t})
    add_test(NAME amhd_reference.manufactured.${_t}
             COMMAND amhd_reference_manufactured_test_${_t})
    set_tests_properties(amhd_reference.manufactured.${_t}
      PROPERTIES LABELS "reference" TIMEOUT ${_amhd_manu_timeout_s})
  endforeach()
endif()
