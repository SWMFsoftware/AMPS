#!/bin/sh
# archive/tests/check_sources.sh -- source hygiene of the archive
# sub-project.
#
# This is a POSIX shell port of archive/cmake/CheckSources.cmake, for use
# where CMake is not available: the test table of the make build
# (tests/test_table.txt) names it for the test archive.source_hygiene
# (DECISIONS.md item 52).  The CMake script stays in place and is still the
# one that CTest runs for that test.  The checks, their order and their
# problem texts are the same.
#
# Usage:
#   sh check_sources.sh <root>
#
# Every regular file below <root> must
#   * not contain either of the two placeholder tokens that the AMPS build
#     rewrites (a dollar sign directly followed by the word PREFIX and a
#     colon; a dollar sign directly followed by the word ERRORLOG);
#   * have no trailing blanks or tabs at a line end, no carriage return and
#     no NUL byte, and end with a line feed (an empty file has no final line
#     feed);
#   * be well-formed UTF-8 (RFC 3629: no overlong forms, no surrogates,
#     nothing above U+10FFFF, no truncated sequence, no stray continuation
#     byte).
# The tokens are assembled from pieces at run time, so that this file does
# not contain them (it lies inside the tree it scans).
#
# Order of work, as in the CMake script:
#   1. <root> must be a directory.
#   2. Self-test: twelve samples, one per kind of defect, must each be
#      caught, and one valid UTF-8 sample (section sign, euro sign, U+1F600)
#      must be clean.
#   3. At least 20 regular files must be found below <root>.
#   4. Every file is checked.  The problems of a file are, in this order:
#        placeholder token 1 (dollar PREFIX colon)
#        placeholder token 2 (dollar ERRORLOG)
#        NUL byte
#        carriage return
#        trailing whitespace
#        no final line feed
#        bytes <xx xx ...> are not well-formed UTF-8
#      The last names the first maximal run of non-ASCII bytes (in hex) that
#      is not well-formed; later runs are not reported.
#
# Exit status and output:
#   0  all files are clean; prints
#        CheckSources: PASS (<n> files: no placeholder token, no trailing
#        whitespace, UTF-8)
#      (one line) on standard output.
#   1  problems were found; prints "CheckSources: FAIL" and then one line
#        <relative path>: <problem>; <problem>; ...
#      (indented by two blanks) per bad file, on standard error.
#   2  the check was not performed or not completed: wrong number of
#      arguments or <root> not a directory ("the check was NOT performed"),
#      a self-test sample not caught, fewer than 20 files found, find
#      failed, or a file could not be read.  The reason is printed on
#      standard error.  A read error takes precedence over problems found in
#      other files.
#
# How the checks are made: the tokens are searched with grep -F in the file
# as it is; all other checks read the bytes as a hex dump (od -An -v -tx1),
# as the CMake script reads them with file(READ ... HEX), and run them in one
# awk program.  The self-test passes its samples to the same functions: the
# sample texts through grep, the sample hex strings straight into awk.
#
# Known differences from the CMake script (stated, not hidden):
#   * File list.  CMake's file(GLOB_RECURSE ... LIST_DIRECTORIES false)
#     (here with policy CMP0009 set to NEW by cmake_minimum_required 3.16)
#     returns every entry that is not a directory, without descending into
#     symbolic links: symbolic links to files, to directories and broken
#     links are all listed as files.  This port uses find -type f, which
#     lists regular files only.  On a tree without symbolic links or special
#     files both give the same files and the same count.
#   * NUL bytes.  CMake's file(READ) stops at the first NUL byte, so the
#     CMake script does not report a placeholder token that follows a NUL
#     byte.  This port does.  (Such a file fails in both, for the NUL byte.)
#   * Layout of the failure report.  The CMake script joins the problems of
#     a file as a CMake list and then turns every list separator into a new
#     line, so the second and later problems of a file appear on lines of
#     their own, without the file name.  This port keeps one line per file
#     and separates the problems with "; ".
#   * Exit status.  CMake exits with 1 for every error; this port uses 2 for
#     a check that was not performed or not completed, as described above.
#   * File names that contain a line feed are not supported (the file list
#     is read line by line).

set -u

# Byte-wise work, independent of the user's locale; and keep options from
# the environment out of grep.
LC_ALL=C
export LC_ALL
unset GREP_OPTIONS

if [ $# -ne 1 ]; then
  echo "CheckSources: usage: sh check_sources.sh <directory>; the check was NOT performed" >&2
  exit 2
fi
root=$1
if [ ! -d "$root" ]; then
  echo "CheckSources: '$root' is not a directory; the check was NOT performed" >&2
  exit 2
fi

# Remove trailing slashes (but keep "/"), so that the relative paths below
# come out right; a root that begins with "-" would be taken as an option by
# find.
while :; do
  case $root in
    /) break ;;
    */) root=${root%/} ;;
    *) break ;;
  esac
done
case $root in
  -*) root=./$root ;;
esac

# The two tokens, assembled from pieces (see the head of this file).
dollar='$'
tok_a="${dollar}PRE""FIX:"
tok_b="${dollar}ERROR""LOG"

# The byte checks.  Input: hex bytes, in groups of any even length separated
# by white space (od output, or a compact string such as 61200a as in the
# CMake self-test).  The variables t1 and t2 are 1 when the caller found
# token 1 or token 2.  Output: the problems joined by "; ", or nothing when
# the input is clean.  Exit status 2 on input that is not hex.
#
# UTF-8 is decoded with a small state machine: need is the number of
# continuation bytes still expected, lo..hi the allowed range of the next
# one (narrowed after e0, ed, f0 and f4 so that overlong forms, surrogates
# and values above U+10FFFF are refused).  Every ASCII byte ends a run of
# non-ASCII bytes; a run that ends while a sequence is incomplete, or that
# holds a byte outside the allowed ranges, is not well-formed.  This is the
# same rule as the regular expression of the CMake script, which every run
# of non-ASCII bytes must match.
byte_checks='
function endrun() {
  if (need > 0) runbad = 1
  if (run != "" && runbad && utf8 == "")
    utf8 = "bytes" run " are not well-formed UTF-8"
  run = ""; runbad = 0; need = 0; lo = 128; hi = 191
}
function take(h,    b) {
  b = val[h]
  if (b == 0) nul = 1
  if (b == 13) cr = 1
  if (b == 10 && (last == 32 || last == 9)) ws = 1
  last = b
  if (utf8 != "") return
  if (b < 128) { endrun(); return }
  run = run " " h
  if (runbad) return
  if (need > 0) {
    if (b >= lo && b <= hi) { need--; lo = 128; hi = 191 }
    else runbad = 1
    return
  }
  if (b >= 194 && b <= 223) need = 1
  else if (b == 224) { need = 2; lo = 160 }
  else if ((b >= 225 && b <= 236) || b == 238 || b == 239) need = 2
  else if (b == 237) { need = 2; hi = 159 }
  else if (b == 240) { need = 3; lo = 144 }
  else if (b >= 241 && b <= 243) need = 3
  else if (b == 244) { need = 3; hi = 143 }
  else runbad = 1
}
function add(list, item) {
  return (list == "") ? item : (list "; " item)
}
BEGIN {
  digits = "0123456789abcdef"
  for (i = 0; i < 16; i++)
    for (j = 0; j < 16; j++)
      val[substr(digits, i + 1, 1) substr(digits, j + 1, 1)] = 16 * i + j
  last = -1
  nul = 0; cr = 0; ws = 0
  need = 0; lo = 128; hi = 191
  run = ""; runbad = 0; utf8 = ""
  badinput = 0
}
{
  for (f = 1; f <= NF; f++) {
    n = length($f)
    for (k = 1; k <= n; k += 2) {
      h = substr($f, k, 2)
      if (!(h in val)) { badinput = 1; exit 2 }
      take(h)
    }
  }
}
END {
  if (badinput) {
    print "CheckSources: input of the byte checks is not hex" | "cat 1>&2"
    exit 2
  }
  endrun()
  p = ""
  if (t1 == 1) p = add(p, "placeholder token 1 (dollar PREFIX colon)")
  if (t2 == 1) p = add(p, "placeholder token 2 (dollar ERRORLOG)")
  if (nul) p = add(p, "NUL byte")
  if (cr) p = add(p, "carriage return")
  if (ws || last == 32 || last == 9) p = add(p, "trailing whitespace")
  if (last != 10) p = add(p, "no final line feed")
  if (utf8 != "") p = add(p, utf8)
  if (p != "") print p
}
'

# byte_problems T1 T2 -- run the byte checks on the hex text on standard
# input; T1 and T2 are the token flags (1 found, 0 not found).
byte_problems() {
  awk -v t1="$1" -v t2="$2" "$byte_checks"
}

# text_has_token TOKEN TEXT -- print 1 if TEXT holds TOKEN, else 0.
text_has_token() {
  if printf '%s\n' "$2" | grep -F -q -e "$1"; then echo 1; else echo 0; fi
}

# expect_problem NAME TEXT HEX NEEDLE -- self-test: the problems of a sample
# (tokens searched in TEXT, bytes taken from HEX) must contain NEEDLE.
expect_problem() {
  st_t1=$(text_has_token "$tok_a" "$2")
  st_t2=$(text_has_token "$tok_b" "$2")
  st_p=$(printf '%s\n' "$3" | byte_problems "$st_t1" "$st_t2")
  case $st_p in
    *"$4"*) ;;
    *)
      echo "CheckSources: self-test '$1' failed: got '$st_p', expected '$4'" >&2
      exit 2
      ;;
  esac
}

# --- self-test: each kind of defect must be caught --------------------------
# The same samples as the CMake script.  As there, the text (searched for the
# tokens) and the hex string (given to the byte checks) of a sample are
# independent of each other.
expect_problem token1 "x $tok_a y" 780a "placeholder token 1"
expect_problem token2 "x $tok_b y" 780a "placeholder token 2"
expect_problem trailing_blank "" 61200a "trailing whitespace"
expect_problem trailing_tab "" 61090a620a "trailing whitespace"
expect_problem carriage_return "" 610d0a "carriage return"
expect_problem no_final_lf "" 6162 "no final line feed"
expect_problem nul "" 61000a "NUL byte"
expect_problem overlong "" c0af0a "not well-formed UTF-8"
expect_problem surrogate "" eda0800a "not well-formed UTF-8"
expect_problem truncated_sequence "" e2820a "not well-formed UTF-8"
expect_problem stray_continuation "" 61800a "not well-formed UTF-8"
expect_problem above_max "" f49080800a "not well-formed UTF-8"
# Section sign, euro sign, U+1F600: must be clean.
clean=$(printf '%s\n' c2a720e282ac20f09f98800a | byte_problems \
          "$(text_has_token "$tok_a" plain)" "$(text_has_token "$tok_b" plain)")
if [ -n "$clean" ]; then
  echo "CheckSources: self-test 'valid UTF-8' failed: got '$clean'" >&2
  exit 2
fi

# --- the files ----------------------------------------------------------------
# find -H follows <root> itself if it is a symbolic link to a directory (as
# CMake's glob does) but no link below it.  The list is sorted bytewise, as
# CMake sorts its glob result, so that the report comes in the same order.
# find's status is checked before sorting.
list=$(find -H "$root" -type f) || {
  echo "CheckSources: find failed below $root; the check was NOT completed" >&2
  exit 2
}
list=$(printf '%s\n' "$list" | sort)
if [ -z "$list" ]; then
  count=0
else
  count=$(( $(printf '%s\n' "$list" | wc -l) ))
fi
if [ "$count" -lt 20 ]; then
  echo "CheckSources: only $count files found below $root; the check did not see the sources" >&2
  exit 2
fi

# Check each file.  The loop runs in a subshell (it is part of a pipeline),
# so it reports through its output (the report lines) and its exit status:
# 0 all clean, 1 problems found, 2 a file could not be read or checked.
# grep -F -q exits with 0 on a match, 1 without one, 2 on a read error; the
# token flags are taken from it before od reads the bytes.
report=$(printf '%s\n' "$list" | {
  st=0
  while IFS= read -r f; do
    [ -n "$f" ] || continue
    rel=${f#"$root"}
    rel=${rel#/}
    t1=0
    t2=0
    grep -F -q -e "$tok_a" -- "$f"
    case $? in
      0) t1=1 ;;
      1) ;;
      *) printf '  %s: could not be read\n' "$rel"; st=2; continue ;;
    esac
    grep -F -q -e "$tok_b" -- "$f"
    case $? in
      0) t2=1 ;;
      1) ;;
      *) printf '  %s: could not be read\n' "$rel"; st=2; continue ;;
    esac
    p=$(od -An -v -tx1 -- "$f" | byte_problems "$t1" "$t2") || {
      printf '  %s: could not be checked\n' "$rel"
      st=2
      continue
    }
    if [ -n "$p" ]; then
      printf '  %s: %s\n' "$rel" "$p"
      [ "$st" -eq 2 ] || st=1
    fi
  done
  exit "$st"
})
rc=$?

case $rc in
  0)
    echo "CheckSources: PASS ($count files: no placeholder token, no trailing whitespace, UTF-8)"
    exit 0
    ;;
  1)
    {
      echo "CheckSources: FAIL"
      printf '%s\n' "$report"
    } >&2
    exit 1
    ;;
  *)
    {
      echo "CheckSources: FAIL"
      printf '%s\n' "$report"
      echo "CheckSources: some files could not be read; the check was NOT completed"
    } >&2
    exit 2
    ;;
esac
