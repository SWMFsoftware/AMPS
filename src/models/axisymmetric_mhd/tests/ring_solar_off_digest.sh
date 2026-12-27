#!/bin/sh
# tests/ring_solar_off_digest.sh -- the solar-disabled build of the ring test
# (row ring.solar_disabled_build; proposal Section 12, magnetic ring: "Require
# a solar-disabled build"; DECISIONS.md item 21).
#
# Configures a second build tree of this library with -DAMHD_SOLAR=OFF and
# otherwise the compiler and build type of the calling tree, builds only the
# long-run test program there, and lets that program write the digest of its
# 128 x 256 magnetic-ring result together with its solar setting.  The ring
# test of the calling tree compares its own digest with that file.
#
# usage: ring_solar_off_digest.sh <cmake> <source-dir> <build-dir> <digest-file>
#                                 <build-type> <c++-compiler>
# Exit status: 0 when the digest file was written; otherwise the status of the
# step that failed (its log is <build-dir>.configure.log or <build-dir>.build.log).
set -u
cmake_bin=$1; source_dir=$2; build_dir=$3; digest_file=$4; build_type=$5; compiler=$6
rm -f "$digest_file"
"$cmake_bin" -S "$source_dir" -B "$build_dir" -DAMHD_SOLAR=OFF -DAMHD_MPI=OFF -DBUILD_TESTING=ON \
    -DCMAKE_BUILD_TYPE="$build_type" -DCMAKE_CXX_COMPILER="$compiler" > "$build_dir.configure.log" 2>&1 || {
  status=$?; echo "solar-disabled configure failed, see $build_dir.configure.log" >&2; exit $status; }
"$cmake_bin" --build "$build_dir" --target amhd-test-meridian-runs --parallel 2 > "$build_dir.build.log" 2>&1 || {
  status=$?; echo "solar-disabled build failed, see $build_dir.build.log" >&2; exit $status; }
"$build_dir/amhd-test-meridian-runs" --digest-only "$digest_file" || {
  status=$?; echo "solar-disabled ring run failed" >&2; exit $status; }
test -s "$digest_file"
