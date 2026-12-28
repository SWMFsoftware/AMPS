#!/bin/sh
# tests/ring_solar_off_digest_make.sh -- the solar-disabled build of the ring
# test, made with the library's makefile (row ring.solar_disabled_build;
# proposal Section 12, magnetic ring: "Require a solar-disabled build";
# DECISIONS.md item 21).
#
# This is the make form of tests/ring_solar_off_digest.sh, which did the same
# with CMake for CTest.  That script was removed with the CMake build
# (DECISIONS.md item 59) and can be read in commit a048540; this one is what
# the test table (tests/test_table.txt) names (DECISIONS.md item 52).  The
# steps are those of the former script:
#
#   Builds a second tree of this library without the solar part
#   (AMHD_SOLAR=0) and otherwise with the compiler and build type of the
#   calling tree, builds only the long-run test program there, and lets that
#   program write the digest of its 128 x 256 magnetic-ring result together
#   with its solar setting.  The ring test of the calling tree compares its
#   own digest with that file.
#
# usage: ring_solar_off_digest_make.sh <make> <source-dir> <build-dir>
#                                      <digest-file> <build-type> <c++-compiler>
#   <make>          the make program (GNU make 3.81 or newer)
#   <source-dir>    the library, which holds the file `makefile`
#   <build-dir>     the second build tree; it must lie outside the library
#   <digest-file>   the file the test program writes
#   <build-type>    Release or Debug, as in the calling tree
#   <c++-compiler>  the compiler command of the calling tree
#
# As in the former CMake form, the second tree is built without sanitizers
# whatever the calling tree uses: the row compares solver results, and those
# do not depend on the sanitizers.
#
# Exit status: 0 when the digest file was written; 2 for a wrong call;
# otherwise the status of the step that failed (the log of the build is
# <build-dir>.build.log).
set -u
if [ $# -ne 6 ]; then
  echo "usage: ring_solar_off_digest_make.sh <make> <source-dir> <build-dir> <digest-file> <build-type> <c++-compiler>" >&2
  exit 2
fi
make_bin=$1; source_dir=$2; build_dir=$3; digest_file=$4; build_type=$5; compiler=$6
rm -f "$digest_file"
# MAKEFLAGS and MFLAGS are emptied for this call, so that options of an outer
# make (a job server, -n, -k) do not reach the second build.  Every switch of
# the makefile that decides what is built is given here, so that a variable
# of the same name in the environment cannot change it.
MAKEFLAGS= MFLAGS= "$make_bin" -f "$source_dir/makefile" AMHD_BUILD="$build_dir" \
    AMHD_SOLAR=0 AMHD_MPI=0 AMHD_SANITIZE=0 AMHD_BUILD_TYPE="$build_type" AMHD_CXX="$compiler" \
    -j 2 amhd-test-meridian-runs > "$build_dir.build.log" 2>&1 || {
  status=$?; echo "solar-disabled build failed, see $build_dir.build.log" >&2; exit $status; }
"$build_dir/amhd-test-meridian-runs" --digest-only "$digest_file" || {
  status=$?; echo "solar-disabled ring run failed" >&2; exit $status; }
test -s "$digest_file"
