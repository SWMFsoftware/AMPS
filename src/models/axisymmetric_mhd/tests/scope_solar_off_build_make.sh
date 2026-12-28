#!/bin/sh
# tests/scope_solar_off_build_make.sh -- the build without the solar packs
# that the row scope.solar_disabled judges, made with the library's makefile
# (part 2, stage B; DECISIONS.md item 30, row "Build without the solar pack",
# and item 31, reading v; proposal B4).
#
# This is the make form of tests/scope_solar_off_build.sh, which did the same
# with CMake and CTest.  That script was removed with the CMake build
# (DECISIONS.md item 59) and can be read in commit a048540; this one is what
# the test table (tests/test_table.txt) names (DECISIONS.md item 52).  The
# steps are those of the former script:
#
#   Builds a second tree of this library without the solar part
#   (AMHD_SOLAR=0) and otherwise with the compiler and build type of the
#   calling tree, builds the program amhd-run there, and records what that
#   tree contains:
#     <build-dir>.targets.txt   the build targets of the tree
#     <build-dir>.tests.txt     its tests
#   The test program tests/test_solar_scope.cpp runs <build-dir>/amhd-run
#   and reads the two lists.  Nothing is judged here.
#
# Where the two lists come from, and their form
#   The targets are the makefile's own list for the second tree (its goal
#   print-build, one line per target).  The tests are the list of the runner
#   for the second tree: the runner reads the record of that tree, which says
#   that it has no solar part, and the test table.  Both lists are therefore
#   what make would build and what the runner would run there.
#   tests/test_solar_scope.cpp reads the forms that CMake and CTest print, so
#   the lists are written in those forms: "... <target>" for a target, as
#   `cmake --build <dir> --target help` prints it, and "  Test #<n>: <test>"
#   for a test, as `ctest -N` prints it (the runner's option --list).
#   <build-dir>.print-build.txt keeps the makefile's list as it was printed.
#
# usage: scope_solar_off_build_make.sh <make> <runner> <source-dir>
#                                      <build-dir> <build-type> <c++-compiler>
#   <make>          the make program (GNU make 3.81 or newer)
#   <runner>        the runner of the tests (the executable `amps` of the
#                   AMPS test application test/axisymmetric-mhd)
#   <source-dir>    the library, which holds the file `makefile`
#   <build-dir>     the second build tree; it must lie outside the library
#   <build-type>    Release or Debug, as in the calling tree
#   <c++-compiler>  the compiler command of the calling tree
#
# Exit status: 0 when the program and both lists exist; 2 for a wrong call;
# otherwise the status of the step that failed (the log of the build is
# <build-dir>.build.log).
set -u
if [ $# -ne 6 ]; then
  echo "usage: scope_solar_off_build_make.sh <make> <runner> <source-dir> <build-dir> <build-type> <c++-compiler>" >&2
  exit 2
fi
make_bin=$1; runner=$2; source_dir=$3; build_dir=$4; build_type=$5; compiler=$6
rm -f "$build_dir.targets.txt" "$build_dir.tests.txt" "$build_dir.print-build.txt"

# One call of the library's makefile for the second tree.  MAKEFLAGS and
# MFLAGS are emptied, so that options of an outer make (a job server, -n, -k)
# do not reach it.  Every switch that decides what is built is given, so that
# a variable of the same name in the environment cannot change it.  As in the
# former CMake form, the second tree is built without sanitizers.
second_tree() {
  MAKEFLAGS= MFLAGS= "$make_bin" -f "$source_dir/makefile" AMHD_BUILD="$build_dir" \
      AMHD_SOLAR=0 AMHD_MPI=0 AMHD_SANITIZE=0 AMHD_BUILD_TYPE="$build_type" AMHD_CXX="$compiler" "$@"
}

second_tree -j 2 amhd-run > "$build_dir.build.log" 2>&1 || {
  status=$?; echo "solar-disabled build failed, see $build_dir.build.log" >&2; exit $status; }
# The list is written to a file first: the status of a command in front of a
# pipe would be lost.
second_tree print-build > "$build_dir.print-build.txt" 2>> "$build_dir.build.log" || {
  status=$?; echo "cannot list the targets of the solar-disabled tree" >&2; exit $status; }
# A target line is "<name>|kind=...|..."; other lines are not targets.
sed -n -e '/|kind=/{' -e 's/|.*//' -e 's/^/... /' -e 'p' -e '}' "$build_dir.print-build.txt" > "$build_dir.targets.txt" || {
  status=$?; echo "cannot write the target list of the solar-disabled tree" >&2; exit $status; }
"$runner" --build "$build_dir" --source "$source_dir" --list > "$build_dir.tests.txt" 2>&1 || {
  status=$?; echo "cannot list the tests of the solar-disabled tree" >&2; exit $status; }
test -x "$build_dir/amhd-run" && test -s "$build_dir.targets.txt" && test -s "$build_dir.tests.txt"
