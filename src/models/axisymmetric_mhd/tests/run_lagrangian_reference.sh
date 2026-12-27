#!/bin/sh
# tests/run_lagrangian_reference.sh -- run one level of the independent
# Lagrangian piston reference (proposal section 9.3 items 1-2) for the
# ramped piston.
#
# This is a POSIX shell port of cmake/RunLagrangianReference.cmake, for use
# where CMake is not available: the test table of the make build
# (tests/test_table.txt) names it for the four tests
# planar-release.lagrangian_reference_<level>_dt<tag> (DECISIONS.md item 52).
# The CMake script stays in place and is still the one that CTest runs for
# them (registered in cmake/AmhdTests.cmake).  The steps are the same, in the
# same order.
#
# Usage:
#   sh run_lagrangian_reference.sh <exe> <out_dir> <level> <dt_factor>
#
#   <exe>        the amhd-lagrangian-piston program
#   <out_dir>    output directory; created if missing
#   <level>      mass intervals per 2e9 m (--intervals-per-2e9)
#   <dt_factor>  time-step factor (--dt-factor)
#
# Steps:
#   1. Create <out_dir> (with parents).
#   2. The output is <out_dir>/ramp_<level>_dt<dt_factor>.txt (<out> below).
#   3. Take one time stamp, local time, format YYYYmmddTHHMMSS.
#   4. An existing <out> is never overwritten: it is renamed to
#      <out>.previous-<stamp>.
#   5. An existing <out>.partial (left by an interrupted run) is kept for
#      diagnosis: it is renamed to <out>.interrupted-<stamp>.  Otherwise the
#      program would refuse to write its output.
#   6. Run
#        <exe> --intervals-per-2e9 <level> --dt-factor <dt_factor>
#              --ramp-s 40 --t-end 180 --output <out>.partial
#      with this script's standard input, output and error.
#   7. If the program succeeded, rename <out>.partial to <out> and print
#      "reference written to <out>" on standard output.
#
# Exit status:
#   0  the reference was written to <out>.
#   1  a step failed: the directory could not be created, a rename failed,
#      or the program returned a non-zero status, which is printed as
#      "reference run failed with status <rc>" on standard error.  After a
#      failed run no <out> is created; whatever the program left in
#      <out>.partial stays there for diagnosis.
#   2  wrong number of arguments (a usage message is printed).
#
# Known differences from the CMake script:
#   * When the program is killed by a signal or cannot be started, CMake's
#     execute_process reports a text (for example "Segmentation fault" or
#     "No such file or directory") as the status; this port reports the
#     shell's number (128 + signal number, 127 not found, 126 not
#     executable).
#   * CMake passes <level> and <dt_factor> unquoted, so a value holding a
#     semicolon would be split into several arguments there; this port
#     always passes each as one argument.
#   * CMake exits with 1 for a missing argument; this port exits with 2.

set -u

if [ $# -ne 4 ]; then
  echo "usage: sh run_lagrangian_reference.sh <exe> <out_dir> <level> <dt_factor>" >&2
  exit 2
fi
exe=$1
out_dir=$2
level=$3
dt_factor=$4

mkdir -p -- "$out_dir" || {
  echo "run_lagrangian_reference: cannot create directory '$out_dir'" >&2
  exit 1
}
out="$out_dir/ramp_${level}_dt${dt_factor}.txt"

# One stamp for both renames, local time, as CMake's string(TIMESTAMP)
# without UTC.
stamp=$(date +%Y%m%dT%H%M%S)

# test -e, like CMake's if(EXISTS), follows symbolic links: a broken link is
# treated as absent.  mv on one file system is a rename, as file(RENAME).
if [ -e "$out" ]; then
  mv -- "$out" "$out.previous-$stamp" || {
    echo "run_lagrangian_reference: cannot rename '$out'" >&2
    exit 1
  }
fi
if [ -e "$out.partial" ]; then
  mv -- "$out.partial" "$out.interrupted-$stamp" || {
    echo "run_lagrangian_reference: cannot rename '$out.partial'" >&2
    exit 1
  }
fi

"$exe" --intervals-per-2e9 "$level" --dt-factor "$dt_factor" \
       --ramp-s 40 --t-end 180 --output "$out.partial"
rc=$?
if [ "$rc" -ne 0 ]; then
  echo "reference run failed with status $rc" >&2
  exit 1
fi

mv -- "$out.partial" "$out" || {
  echo "run_lagrangian_reference: cannot rename '$out.partial' to '$out'" >&2
  exit 1
}
echo "reference written to $out"
