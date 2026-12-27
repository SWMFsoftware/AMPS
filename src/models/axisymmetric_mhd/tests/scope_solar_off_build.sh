#!/bin/sh
# tests/scope_solar_off_build.sh -- the build without the solar packs that the
# row scope.solar_disabled judges (part 2, stage B; DECISIONS.md item 30, row
# "Build without the solar pack", and item 31, reading v; proposal B4).
#
# Configures a second build tree of this library with -DAMHD_SOLAR=OFF and
# otherwise the compiler and build type of the calling tree, builds the
# program amhd-run there, and records what that tree contains:
#   <build-dir>.targets.txt   the build targets of the tree (cmake --build
#                             <build-dir> --target help)
#   <build-dir>.tests.txt     its CTest tests (ctest -N, run inside the tree)
# The test program tests/test_solar_scope.cpp runs <build-dir>/amhd-run and
# reads the two lists.  Nothing is judged here.
#
# usage: scope_solar_off_build.sh <cmake> <ctest> <source-dir> <build-dir>
#                                 <build-type> <c++-compiler>
# Exit status: 0 when the program and both lists exist; otherwise the status
# of the step that failed (its log is <build-dir>.configure.log or
# <build-dir>.build.log).
set -u
cmake_bin=$1; ctest_bin=$2; source_dir=$3; build_dir=$4; build_type=$5; compiler=$6
rm -f "$build_dir.targets.txt" "$build_dir.tests.txt"
"$cmake_bin" -S "$source_dir" -B "$build_dir" -DAMHD_SOLAR=OFF -DAMHD_MPI=OFF -DBUILD_TESTING=ON \
    -DCMAKE_BUILD_TYPE="$build_type" -DCMAKE_CXX_COMPILER="$compiler" > "$build_dir.configure.log" 2>&1 || {
  status=$?; echo "solar-disabled configure failed, see $build_dir.configure.log" >&2; exit $status; }
"$cmake_bin" --build "$build_dir" --target amhd-run --parallel 2 > "$build_dir.build.log" 2>&1 || {
  status=$?; echo "solar-disabled build failed, see $build_dir.build.log" >&2; exit $status; }
"$cmake_bin" --build "$build_dir" --target help > "$build_dir.targets.txt" 2>&1 || {
  status=$?; echo "cannot list the targets of the solar-disabled tree" >&2; exit $status; }
# Listed from inside the tree: the option --test-dir exists only from CMake
# 3.20 on, and an older ctest ignores it and lists the calling directory.
(cd "$build_dir" && "$ctest_bin" -N) > "$build_dir.tests.txt" 2>&1 || {
  status=$?; echo "cannot list the tests of the solar-disabled tree" >&2; exit $status; }
test -x "$build_dir/amhd-run" && test -s "$build_dir.targets.txt" && test -s "$build_dir.tests.txt"
