#!/bin/sh
# tests/check_placeholders.sh -- fail if any library file contains one of the
# two placeholder tokens that ampsConfig.pl rewrites in every file it copies
# from src/ into the AMPS build tree.
#
# This is a POSIX shell port of cmake/CheckPlaceholders.cmake, for use where
# CMake is not available: the test table of the make build
# (tests/test_table.txt) names it for the test general.no_amps_placeholders
# (DECISIONS.md item 52).  The CMake script stays in place and is still the
# one that CTest runs for that test.
#
# The two tokens are: a dollar sign directly followed by the word PREFIX and
# a colon; a dollar sign directly followed by the word ERRORLOG.  They are
# assembled from pieces at run time, so that this file does not contain them
# (it lies inside the tree it scans).
#
# Usage:
#   sh check_placeholders.sh <root>
#
# Every regular file below <root> (found with find -type f, hidden files
# included) is searched for both tokens as fixed byte strings.
#
# Exit status and output:
#   0  no file holds a token; prints
#        PASS: <n> files free of AMPS placeholder tokens
#      on standard output, <n> being the number of regular files examined.
#   1  at least one token was found; prints one line
#        placeholder token found in <file>
#      per file and token, then "FAIL: AMPS placeholder tokens present",
#      all on standard error.
#   2  the check was not performed or not completed: wrong number of
#      arguments, <root> missing or not a directory, find failed, or a file
#      could not be read.  The reason is printed on standard error.  A read
#      error takes precedence over a token found in another file.
#
# Known differences from the CMake script (stated, not hidden):
#   * File list.  CMake's file(GLOB_RECURSE ... LIST_DIRECTORIES false)
#     returns every entry that is not a directory, so it also counts
#     symbolic links to files and broken symbolic links; and because the
#     CMake script sets no cmake_minimum_required, policy CMP0009 is unset
#     and the glob descends into symbolic links to directories.  This port
#     uses find -type f, which lists regular files only and does not follow
#     symbolic links below <root>.  On a tree without symbolic links or
#     special files both give the same files and the same count.
#   * NUL bytes.  CMake's file(READ) stops at the first NUL byte, so the
#     CMake script does not see a token that follows a NUL byte in a file.
#     grep searches the whole file, so this port does report such a token.
#   * Missing <root>.  The CMake script only fails when ROOT is not set; a
#     ROOT that does not exist gives an empty glob and "PASS: 0 files".
#     This port refuses a missing or non-directory <root> with status 2.
#   * Exit status.  CMake exits with 1 for every error; this port uses 2 for
#     a check that was not performed, as described above.
#   * File names that contain a line feed are not supported (the file list
#     is read line by line).

set -u

# Byte-wise matching, independent of the user's locale; and keep options
# from the environment out of grep.
LC_ALL=C
export LC_ALL
unset GREP_OPTIONS

if [ $# -ne 1 ]; then
  echo "usage: sh check_placeholders.sh <root>" >&2
  exit 2
fi
root=$1
if [ ! -d "$root" ]; then
  echo "check_placeholders: '$root' is not a directory; the check was NOT performed" >&2
  exit 2
fi

# A root that begins with "-" would be taken as an option by find.
case $root in
  -*) root=./$root ;;
esac

# The two tokens, assembled from pieces (see the head of this file).
dollar='$'
tok_a="${dollar}PRE""FIX:"
tok_b="${dollar}ERROR""LOG"

# List the regular files.  find -H follows <root> itself if it is a symbolic
# link to a directory (as CMake's glob does) but no link below it.  The list
# is sorted bytewise, as CMake sorts its glob result, so that messages come
# in the same order.  find's status is checked before sorting.
list=$(find -H "$root" -type f) || {
  echo "check_placeholders: find failed below '$root'; the check was NOT completed" >&2
  exit 2
}
list=$(printf '%s\n' "$list" | sort)
if [ -z "$list" ]; then
  n=0
else
  n=$(( $(printf '%s\n' "$list" | wc -l) ))
fi

# Search each file for each token.  The loop runs in a subshell (it is part
# of a pipeline), so it reports through its output and its exit status:
# 0 nothing found, 1 a token found, 2 a file could not be read.
# grep -F -q exits with 0 on a match, 1 without one, 2 on a read error.
found=$(printf '%s\n' "$list" | {
  st=0
  while IFS= read -r f; do
    [ -n "$f" ] || continue
    for tok in "$tok_a" "$tok_b"; do
      grep -F -q -e "$tok" -- "$f"
      case $? in
        0)
          printf 'placeholder token found in %s\n' "$f"
          [ "$st" -eq 2 ] || st=1
          ;;
        1)
          ;;
        *)
          printf 'could not read %s\n' "$f"
          st=2
          break
          ;;
      esac
    done
  done
  exit "$st"
})
rc=$?

case $rc in
  0)
    echo "PASS: $n files free of AMPS placeholder tokens"
    exit 0
    ;;
  1)
    printf '%s\n' "$found" >&2
    echo "FAIL: AMPS placeholder tokens present" >&2
    exit 1
    ;;
  *)
    [ -z "$found" ] || printf '%s\n' "$found" >&2
    echo "check_placeholders: some files could not be read; the check was NOT completed" >&2
    exit 2
    ;;
esac
