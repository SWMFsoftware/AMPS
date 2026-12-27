# Independent solar reference package ("R2 and R4") for the axisymmetric
# (spherical-meridian) finite-volume MHD library: closed-form integrals of a
# model solar wind, of a static atmosphere, of a heating law, of the
# gravitational potential and of a boundary driver, each verified against an
# independent adaptive quadrature (see README.md).
#
# Usable standalone:
#   cmake -S src/axisymmetric_mhd/reference/solar -B <dir>
#   cmake --build <dir>
#   cd <dir> && ctest -L '^reference$' --output-on-failure
# or from a parent project via add_subdirectory(solar).
#
# Independence rule: nothing here includes or links the solver under test or
# the geometry oracle.  The only file used from outside this directory is the
# error type of the reference package (../include/amps_mhd_reference/error.hpp,
# ../src/error.cpp).
#
# Targets:
#   amhd_reference_solar               STATIC library (PUBLIC include dir include/)
#   amhd_reference_solar_header_check  OBJECT target: every public header compiles alone
# Tests (when BUILD_TESTING is on): amhd_reference.solar.*, label "reference",
# a few seconds each.

cmake_minimum_required(VERSION 3.16)
project(amhd_reference_solar VERSION 1.0.0 LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(AMHD_REFERENCE_SOLAR_TOP_LEVEL ON)
else()
  set(AMHD_REFERENCE_SOLAR_TOP_LEVEL OFF)
endif()

if(AMHD_REFERENCE_SOLAR_TOP_LEVEL)
  if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  endif()
  # Same switch as the parent library: instrument every target with the
  # address and undefined-behaviour sanitizers.
  option(AMHD_SANITIZE "Build the solar reference with -fsanitize=address,undefined" OFF)
endif()

# IEEE semantics are required: the cancellation-free forms and the guarded
# closed forms are destroyed by value-changing optimisations (error.hpp also
# refuses __FAST_MATH__ at compile time).
foreach(_flags_var CMAKE_CXX_FLAGS CMAKE_CXX_FLAGS_RELEASE CMAKE_CXX_FLAGS_DEBUG
                   CMAKE_CXX_FLAGS_RELWITHDEBINFO CMAKE_CXX_FLAGS_MINSIZEREL)
  if("${${_flags_var}}" MATCHES "fast-math|Ofast")
    message(FATAL_ERROR "amhd_reference_solar: ${_flags_var} contains -ffast-math/-Ofast; "
                        "the reference requires IEEE floating-point semantics")
  endif()
endforeach()

# Warnings are errors.  The optimisation level is the build type's (-O3 for
# the default Release) unless the reference package that includes this
# directory fixes one for all its targets (AMHD_REFERENCE_OPT_FLAG).
set(_amhd_solar_warnings -Wall -Wextra -Werror -pedantic)

function(amhd_reference_solar_setup_target tgt)
  set_target_properties(${tgt} PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON
                                          CXX_EXTENSIONS OFF)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${tgt} PRIVATE ${AMHD_REFERENCE_OPT_FLAG} ${_amhd_solar_warnings}
                                          -fno-fast-math -ffp-contract=off)
    if(AMHD_SANITIZE)
      set(_san -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all)
      target_compile_options(${tgt} PRIVATE ${_san})
      target_link_options(${tgt} PRIVATE ${_san})
    endif()
  endif()
endfunction()

set(_amhd_solar_public_headers wind_profiles cap_driver)

add_library(amhd_reference_solar STATIC
  src/solar_core.cpp
  src/wind_profiles.cpp
  src/cap_driver.cpp)
target_include_directories(amhd_reference_solar
  PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_compile_features(amhd_reference_solar PUBLIC cxx_std_17)

# Error type of the reference package.  Inside the package (target
# amhd_reference already defined by the parent) link it; standalone, compile
# the one source file and expose the one include directory directly.
if(TARGET amhd_reference)
  target_link_libraries(amhd_reference_solar PUBLIC amhd_reference)
  message(STATUS "amhd_reference_solar: using ReferenceError from target amhd_reference")
else()
  target_sources(amhd_reference_solar PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src/error.cpp)
  target_include_directories(amhd_reference_solar
    PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/../include)
  message(STATUS "amhd_reference_solar: compiling ../src/error.cpp (no amhd_reference target)")
endif()
amhd_reference_solar_setup_target(amhd_reference_solar)

# Every public header must compile in isolation (one generated TU each).
set(_amhd_solar_header_tus "")
foreach(_h ${_amhd_solar_public_headers})
  set(_tu ${CMAKE_CURRENT_BINARY_DIR}/header_check/${_h}.cpp)
  file(WRITE ${_tu}.in "#include \"amps_mhd_reference_solar/${_h}.hpp\"\n")
  configure_file(${_tu}.in ${_tu} COPYONLY)
  list(APPEND _amhd_solar_header_tus ${_tu})
endforeach()
add_library(amhd_reference_solar_header_check OBJECT ${_amhd_solar_header_tus})
target_include_directories(amhd_reference_solar_header_check PRIVATE
  $<TARGET_PROPERTY:amhd_reference_solar,INTERFACE_INCLUDE_DIRECTORIES>)
amhd_reference_solar_setup_target(amhd_reference_solar_header_check)

# ---------------------------------------------------------------------------
# Tests: plain executables, one printed line per check and a summary line,
# exit status 0 (all checks passed) or 1.
# ---------------------------------------------------------------------------
if(AMHD_REFERENCE_SOLAR_TOP_LEVEL)
  include(CTest)
endif()
if(NOT DEFINED BUILD_TESTING OR BUILD_TESTING)
  foreach(_t quadrature constants_profiles wind_cells static_cells pulse cap_window
             cap_fluxes)
    add_executable(amhd_reference_solar_test_${_t} tests/test_${_t}.cpp)
    target_link_libraries(amhd_reference_solar_test_${_t} PRIVATE amhd_reference_solar)
    target_include_directories(amhd_reference_solar_test_${_t}
      PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    amhd_reference_solar_setup_target(amhd_reference_solar_test_${_t})
    add_test(NAME amhd_reference.solar.${_t} COMMAND amhd_reference_solar_test_${_t})
    set_tests_properties(amhd_reference.solar.${_t} PROPERTIES LABELS "reference" TIMEOUT 120)
  endforeach()
endif()
