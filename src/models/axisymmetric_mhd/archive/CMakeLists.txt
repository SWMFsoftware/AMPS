# Portable archive layer of the AMPS axisymmetric ideal-MHD library
# (proposal v3, Appendix C1-C3, C5; package P3 "Archive").
#
# Usable standalone:
#   cmake -S src/models/axisymmetric_mhd/archive -B <build> -DCMAKE_BUILD_TYPE=Release
#   cmake --build <build> --parallel 4
#   cd <build> && ctest -L archive --output-on-failure      (CMake 3.16: no --test-dir)
# or from the parent project with add_subdirectory(archive); the parent's
# amhd_target_options function and amhd_types target are reused when present.
#
# Targets (proposal 3.2; linker dependencies are the arrows of 3.1):
#   amhd_archive_codec   STATIC  schema/codec + the library's SHA-256.  Pure
#                                functions of bytes; no file access.
#   amhd_reader          STATIC  read-only reader  -> amhd_archive_codec only
#   amhd_writer          STATIC  transactional writer -> amhd_archive_codec only
#   amhd-inspect         program -> amhd_reader only (apps/inspect.cpp and the
#                                ledger replay apps/replay_ledger.cpp)
#   amhd_archive_header_check    OBJECT: each public header compiles alone
#   amhd-archive-make-fixture and amhd-test-archive-*   test programs
# Reader and writer share only the codec and status.hpp.  Nothing here links
# the solver, the problem packs, the configuration parser or MPI.
#
# Options:
#   AMHD_SANITIZE=ON             address + undefined-behaviour sanitizers
#   BUILD_TESTING=ON             build the test programs
#   AMHD_ARCHIVE_CTEST=ON        register the tests with CTest (label "archive")
cmake_minimum_required(VERSION 3.16)
project(amhd_archive LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(AMHD_ARCHIVE_TOP_LEVEL ON)
else()
  set(AMHD_ARCHIVE_TOP_LEVEL OFF)
endif()

if(AMHD_ARCHIVE_TOP_LEVEL)
  if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  endif()
  option(AMHD_SANITIZE "Build with address and undefined-behaviour sanitizers" OFF)
  option(BUILD_TESTING "Build the verification tests" ON)
  set(CMAKE_CXX_STANDARD 17)
  set(CMAKE_CXX_STANDARD_REQUIRED ON)
  set(CMAKE_CXX_EXTENSIONS OFF)
  if(BUILD_TESTING)
    enable_testing()
  endif()
endif()
option(AMHD_ARCHIVE_CTEST "Register the archive tests with CTest (label archive)" ON)

# The library root (status.hpp, sha256.hpp, src/sha256.cpp).
get_filename_component(AMHD_ARCHIVE_LIBRARY_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/.." ABSOLUTE)

# Compiler options: the parent's function when it exists, otherwise the same
# flags (warnings as errors, IEEE arithmetic without contraction).
if(NOT COMMAND amhd_target_options)
  set(AMHD_ARCHIVE_WARNINGS -Wall -Wextra -Werror -pedantic)
  set(AMHD_ARCHIVE_FP -fno-fast-math -ffp-contract=off)
  if(AMHD_SANITIZE)
    set(AMHD_ARCHIVE_SAN -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all)
  else()
    set(AMHD_ARCHIVE_SAN)
  endif()
  function(amhd_target_options tgt)
    target_compile_options(${tgt} PRIVATE ${AMHD_ARCHIVE_WARNINGS} ${AMHD_ARCHIVE_FP} ${AMHD_ARCHIVE_SAN})
    if(AMHD_SANITIZE)
      target_link_options(${tgt} PRIVATE ${AMHD_ARCHIVE_SAN})
    endif()
  endfunction()
endif()

# status.hpp and sha256.hpp: the parent's interface target when it exists.
if(NOT TARGET amhd_types)
  add_library(amhd_types INTERFACE)
  target_include_directories(amhd_types INTERFACE ${AMHD_ARCHIVE_LIBRARY_ROOT}/include)
  target_compile_features(amhd_types INTERFACE cxx_std_17)
endif()

# The reader's cache is guarded by a mutex.
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

# ---------------------------------------------------------------------------
# Libraries
# ---------------------------------------------------------------------------
# The SHA-256 source is compiled into the codec itself so that reader and
# writer never need amhd_common (which also holds the configuration parser).
add_library(amhd_archive_codec STATIC src/codec.cpp ${AMHD_ARCHIVE_LIBRARY_ROOT}/src/sha256.cpp)
target_include_directories(amhd_archive_codec PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(amhd_archive_codec PUBLIC amhd_types)
amhd_target_options(amhd_archive_codec)

add_library(amhd_reader STATIC src/reader.cpp)
target_link_libraries(amhd_reader PUBLIC amhd_archive_codec Threads::Threads)
amhd_target_options(amhd_reader)

add_library(amhd_writer STATIC src/writer.cpp)
target_link_libraries(amhd_writer PUBLIC amhd_archive_codec)
amhd_target_options(amhd_writer)

# std::filesystem lives in a separate library before GCC 9 (tests only).
set(AMHD_ARCHIVE_FS_LIBRARY)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
  set(AMHD_ARCHIVE_FS_LIBRARY stdc++fs)
endif()

# ---------------------------------------------------------------------------
# amhd-inspect: links the reader only
# ---------------------------------------------------------------------------
add_executable(amhd-inspect apps/inspect.cpp apps/replay_ledger.cpp)
target_link_libraries(amhd-inspect PRIVATE amhd_reader)
amhd_target_options(amhd-inspect)

# ---------------------------------------------------------------------------
# Every public header compiles in isolation (proposal 3.2)
# ---------------------------------------------------------------------------
set(_amhd_archive_header_sources)
foreach(_header schema reader writer)
  set(_tu ${CMAKE_CURRENT_BINARY_DIR}/header_check/${_header}.cpp)
  file(WRITE ${_tu} "#include \"amps_mhd/${_header}.hpp\"\nint amhd_archive_header_check_${_header}() { return 0; }\n")
  list(APPEND _amhd_archive_header_sources ${_tu})
endforeach()
add_library(amhd_archive_header_check OBJECT ${_amhd_archive_header_sources})
target_include_directories(amhd_archive_header_check PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(amhd_archive_header_check PRIVATE amhd_types)
amhd_target_options(amhd_archive_header_check)

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
if(BUILD_TESTING)
  # Writes the deterministic keyed fixture series (writer side of the
  # reader-only and inspection tests).
  add_executable(amhd-archive-make-fixture tests/make_fixture.cpp)
  target_link_libraries(amhd-archive-make-fixture PRIVATE amhd_writer)
  amhd_target_options(amhd-archive-make-fixture)

  # SHA-256 known answers and the codec rules: codec only.
  foreach(_t sha256 codec)
    add_executable(amhd-test-archive-${_t} tests/test_${_t}.cpp)
    target_link_libraries(amhd-test-archive-${_t} PRIVATE amhd_archive_codec ${AMHD_ARCHIVE_FS_LIBRARY})
    amhd_target_options(amhd-test-archive-${_t})
  endforeach()

  # Round trip, negative, coverage and transaction tests: reader and writer.
  foreach(_t roundtrip negative coverage transaction)
    add_executable(amhd-test-archive-${_t} tests/test_${_t}.cpp)
    target_link_libraries(amhd-test-archive-${_t} PRIVATE amhd_reader amhd_writer ${AMHD_ARCHIVE_FS_LIBRARY})
    amhd_target_options(amhd-test-archive-${_t})
  endforeach()

  # Link-level dependency rule (proposal 3.1): this program links ONLY the
  # reader.  It obtains its archive by running amhd-archive-make-fixture as a
  # separate process.
  add_executable(amhd-test-archive-reader-only tests/test_reader_only.cpp)
  target_link_libraries(amhd-test-archive-reader-only PRIVATE amhd_reader ${AMHD_ARCHIVE_FS_LIBRARY})
  amhd_target_options(amhd-test-archive-reader-only)

  # amhd-inspect driven as a program (exit codes, report, archive untouched).
  add_executable(amhd-test-archive-inspect tests/test_inspect.cpp)
  target_link_libraries(amhd-test-archive-inspect PRIVATE amhd_reader amhd_writer ${AMHD_ARCHIVE_FS_LIBRARY})
  amhd_target_options(amhd-test-archive-inspect)

  # amhd-inspect --replay-ledger driven as a program: the ledger replay on
  # series whose ledger closes by construction, and on defective ones.
  add_executable(amhd-test-archive-replay-ledger tests/test_replay_ledger.cpp)
  target_link_libraries(amhd-test-archive-replay-ledger PRIVATE amhd_reader amhd_writer ${AMHD_ARCHIVE_FS_LIBRARY})
  amhd_target_options(amhd-test-archive-replay-ledger)

  if(AMHD_ARCHIVE_CTEST)
    set(_scratch ${CMAKE_CURRENT_BINARY_DIR}/scratch)
    function(amhd_archive_test name)
      add_test(NAME archive.${name} COMMAND ${ARGN})
      set_tests_properties(archive.${name} PROPERTIES LABELS archive TIMEOUT 600)
    endfunction()
    amhd_archive_test(sha256 amhd-test-archive-sha256)
    amhd_archive_test(codec amhd-test-archive-codec)
    amhd_archive_test(roundtrip amhd-test-archive-roundtrip --scratch ${_scratch}/roundtrip)
    amhd_archive_test(negative amhd-test-archive-negative --scratch ${_scratch}/negative)
    amhd_archive_test(coverage amhd-test-archive-coverage --scratch ${_scratch}/coverage)
    amhd_archive_test(transaction amhd-test-archive-transaction --scratch ${_scratch}/transaction)
    amhd_archive_test(reader_only amhd-test-archive-reader-only --scratch ${_scratch}/reader_only
                      --fixture-tool $<TARGET_FILE:amhd-archive-make-fixture>)
    amhd_archive_test(inspect amhd-test-archive-inspect --scratch ${_scratch}/inspect
                      --inspect $<TARGET_FILE:amhd-inspect>)
    amhd_archive_test(replay_ledger amhd-test-archive-replay-ledger --scratch ${_scratch}/replay_ledger
                      --inspect $<TARGET_FILE:amhd-inspect>)
    # Symbol-level dependency rule: no writer symbol and no file-modifying
    # call in the codec, the reader, amhd-inspect and the reader-only test.
    amhd_archive_test(reader_independence
                      ${CMAKE_COMMAND} -DNM=${CMAKE_NM}
                      -DCODEC_LIB=$<TARGET_FILE:amhd_archive_codec>
                      -DREADER_LIB=$<TARGET_FILE:amhd_reader>
                      -DWRITER_LIB=$<TARGET_FILE:amhd_writer>
                      -DINSPECT=$<TARGET_FILE:amhd-inspect>
                      -DREADER_ONLY=$<TARGET_FILE:amhd-test-archive-reader-only>
                      -DWRITER_USER=$<TARGET_FILE:amhd-archive-make-fixture>
                      -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/CheckReaderIndependence.cmake)
    # No AMPS placeholder token, no trailing whitespace, UTF-8 text.
    amhd_archive_test(source_hygiene
                      ${CMAKE_COMMAND} -DROOT=${CMAKE_CURRENT_SOURCE_DIR}
                      -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/CheckSources.cmake)
  endif()
endif()
