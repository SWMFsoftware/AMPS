#!/bin/sh
# archive/tests/check_reader_independence.sh -- symbol-level proof of the
# dependency rule of proposal 3.1: "The reader never links solver or writer."
#
# This is a POSIX shell port of archive/cmake/CheckReaderIndependence.cmake,
# for use where CMake is not at hand: the test table of the make build
# (tests/test_table.txt) names it for the test archive.reader_independence
# (DECISIONS.md item 52).  The CMake script stays and is the one that CTest
# runs (test reader_independence in archive/CMakeLists.txt).  Both
# run the same nm commands on the same files in the same order (the port runs
# a failing nm command once more, see below), apply the same checks in the
# same order and print the same messages, so the first failure reported is
# the same.
#
# Usage:
#   sh check_reader_independence.sh <nm> <codec_lib> <reader_lib> <writer_lib>
#                                   <inspect> <reader_only> <writer_user>
#
#   <nm>           the nm program of GNU binutils: the path of an existing
#                  file, e.g. /usr/bin/nm, or a name without a slash, e.g.
#                  nm, which is looked up in PATH             (CMake: -DNM=,
#                  always a path there, found by find_program)
#   <codec_lib>    libamhd_archive_codec.a                    (-DCODEC_LIB=)
#   <reader_lib>   libamhd_reader.a                           (-DREADER_LIB=)
#   <writer_lib>   libamhd_writer.a                           (-DWRITER_LIB=)
#   <inspect>      amhd-inspect                               (-DINSPECT=)
#   <reader_only>  amhd-test-archive-reader-only              (-DREADER_ONLY=)
#   <writer_user>  amhd-archive-make-fixture, a program that does link the
#                  writer                                     (-DWRITER_USER=)
#
#   The environment variable AWK names the awk program (default: awk).  POSIX
#   sh and POSIX awk are enough; the script was run with dash and mawk 1.3.4.
#
# Exit status and output:
#   0  every check and control passed: one line
#      "CheckReaderIndependence: PASS (...)" on standard output, the text of
#      the STATUS message of the CMake script without the leading "-- ".
#   1  a check or a control failed, or nm failed on one of the files: one
#      line "CheckReaderIndependence: ..." on standard error, worded as the
#      FATAL_ERROR message of the CMake script for that case.
#   2  the symbol check was NOT performed: wrong number of arguments, an
#      empty argument, nm not found, a named file that does not exist, a path
#      that contains a single quote, or awk ended without a verdict.  One line
#      on standard error says so.  (The CMake script exits 1 in its own
#      versions of the first four cases; CMake has only one failure status.)
#
# Checks (any violation is a failure):
#   1. the writer library defines external symbols at all, among them the
#      writer classes (control: the nm output is being parsed);
#   2. none of the writer's strongly defined external symbols is defined or
#      referenced in the codec library, the reader library, amhd-inspect or
#      the reader-only test program;
#   3. none of the reader's strongly defined external symbols is referenced
#      by the writer library (reader and writer share only the codec);
#   4. the program that DOES link the writer contains writer symbols
#      (control: the method can see a linked writer);
#   5. the codec and reader libraries reference no function that modifies
#      the file system, and no file stream or std::filesystem symbol;
#      amhd-inspect references none except those it needs to create its
#      report (open, write).  Control: the writer library shows at least 3
#      of fsync, unlinkat, mkdirat, renameat, so the pattern does match.
#
# "Strongly defined external" means nm type T, D, B, R, G or S.  Weak
# symbols (inline functions and template instantiations of shared headers,
# types W, V, u) are legitimately present in several libraries.
#
# Limits of this check: whether an open() call asks for write access cannot
# be seen in a symbol table.  That the reader opens read-only is shown by
# the tests that compare the archive tree digest before and after reading.
#
# How the text handling of the CMake script is reproduced (the awk program
# below; its functions carry the names of the CMake functions):
#   amhd_nm_all     runs "nm <file>".  At the start of each line the address
#                   column and the blanks before the type letter are removed
#                   ("0000000000001040 T name" and "    U name" become
#                   "T name" and "U name"); then symbol versions ("@" or "@@"
#                   followed by letters, digits, "_" and ".") are removed
#                   anywhere.  Other lines (archive member headers, blank
#                   lines) are kept; they are harmless, since they neither
#                   end in " <name>" nor read "U <name>".
#   amhd_nm_strong  runs "nm --defined-only -g <file>" and collects the names
#                   of the lines "<address> <T|D|B|R|G|S> <name>", in nm
#                   order, duplicates kept.
#   amhd_require_absent
#                   a name is present in a file when some line of its
#                   processed nm text ends with a blank followed by exactly
#                   that name (CMake: string(FIND) of " <name>\n").  The count
#                   and the first name reported follow the order of the
#                   strong-symbol list, i.e. the nm order of its library.
#   amhd_require_no_mutators
#                   a function counts when a whole line reads "U <function>"
#                   (CMake: "\nU <function>\n"); a mangled-name fragment
#                   counts anywhere in the text.  Findings are joined with
#                   ";", as CMake prints a list.
# Two details of CMake 3.16 are reproduced although they matter only for
# lines in which a symbol name contains a blank, which nm does not print:
# string(REGEX REPLACE) lets "^" match again right after each replacement,
# and the strong-symbol pattern is not anchored at the start of a line.  Not
# reproduced: CMake list handling would split a name containing ";" (and
# treats "[" and "]" specially), and if() would take a list of findings that
# consists of a single name such as N, NO, OFF, 0, IGNORE or *-NOTFOUND as
# empty.  Neither can happen with the C++-mangled (_Z...) names this library
# defines.
#
# Messages of nm on standard error are discarded when nm succeeds, as the
# CMake script discards them.  When nm fails, it is run a second time with
# standard error captured, so that the message carries the same text as the
# CMake one ("nm failed on <file>: <standard error of nm>").  If nm cannot
# be started at all (the path exists but is not executable), that text is
# the complaint of sh, where the CMake message has none.
#
# No temporary files are written: awk reads the output of nm through pipes
# and keeps what it needs in memory.
set -u
# In the C locale the character ranges of the awk patterns ([0-9a-fA-F],
# [A-Za-z]) are byte ranges, as in the CMake regular expressions.
LC_ALL=C
export LC_ALL

# Reports that the symbol check could not be performed and exits 2.
not_performed() {
  printf '%s\n' "CheckReaderIndependence: $1; the symbol check was NOT performed" >&2
  exit 2
}

usage='sh check_reader_independence.sh <nm> <codec_lib> <reader_lib> <writer_lib> <inspect> <reader_only> <writer_user>'
if [ "$#" -ne 7 ]; then
  not_performed "7 arguments are required, $# given (usage: $usage)"
fi
NM=$1
CODEC_LIB=$2
READER_LIB=$3
WRITER_LIB=$4
INSPECT=$5
READER_ONLY=$6
WRITER_USER=$7

# The input checks of the CMake script, in its order: no empty argument,
# then nm, then the six files.  The names are fixed words, so eval only
# copies a variable.
n=0
for var in NM CODEC_LIB READER_LIB WRITER_LIB INSPECT READER_ONLY WRITER_USER; do
  n=$((n + 1))
  eval "value=\$$var"
  if [ -z "$value" ]; then
    not_performed "argument $n ($var) is empty"
  fi
done
# A name without a slash is looked up in PATH, as the shell does when it
# starts a program.  (The CMake script is always given a path: its caller
# finds nm with find_program.)  What is checked and run below is the path
# found.
case $NM in
  */*) ;;
  *)
    found=$(command -v "$NM" 2>/dev/null) || found=
    case $found in
      /*) NM=$found ;;
      *) not_performed "nm not found: '$NM' is not a program in PATH" ;;
    esac
    ;;
esac
if [ ! -e "$NM" ]; then
  not_performed "nm not found at '$NM'"
fi
for var in CODEC_LIB READER_LIB WRITER_LIB INSPECT READER_ONLY WRITER_USER; do
  eval "value=\$$var"
  if [ ! -e "$value" ]; then
    not_performed "$var='$value' does not exist"
  fi
done
# awk starts nm through sh -c with every path inside single quotes; a path
# that itself contains a single quote cannot be passed that way.
for var in NM CODEC_LIB READER_LIB WRITER_LIB INSPECT READER_ONLY WRITER_USER; do
  eval "value=\$$var"
  case $value in
    *"'"*) not_performed "$var='$value' contains a single quote, which this script cannot pass to nm" ;;
  esac
done

# The awk program prints the verdict as one line on standard output and
# exits 0 (PASS) or 1 (failed check, failed control, or nm failure).  The
# paths come in through the environment, which, unlike awk -v, does not
# interpret backslashes.
program='
# Prints a failure message and ends the program with status 1.
function fail(msg) {
    print "CheckReaderIndependence: " msg
    exit 1
}

# Puts s inside single quotes for sh -c (the shell part has refused paths
# that contain a single quote; \047 is the single quote).
function q(s) {
    return "\047" s "\047"
}

# Called after nm ended with a non-zero status (or could not be started).
# The CMake script appends the standard error of nm to its message; nm is
# run once more with standard error captured (standard output discarded)
# to obtain that text.  Its lines are joined with blanks into one line.
# When nm says nothing, the line ends with the colon: CMake prints no
# trailing blank either.
function nm_failed(args, file,    cmd, line, err) {
    cmd = q(nm_prog) args q(file) " 2>&1 >/dev/null"
    err = ""
    while ((cmd | getline line) > 0)
        err = (err == "" ? line : err " " line)
    close(cmd)
    fail("nm failed on " file ":" (err == "" ? "" : " " err))
}

# amhd_nm_strong: stores the names of the strongly defined external symbols
# of file in strong[tag, 1..n], in nm order, duplicates kept; returns n.
# CMake: string(REGEX MATCHALL "[0-9a-fA-F]+ [TDBRGS] [^\n]+") over the nm
# output, then string(REGEX REPLACE "^[0-9a-fA-F]+ [TDBRGS] " "") on every
# match.  A match runs to the end of its line, so a line yields at most one
# match, and it starts at the leftmost position where the pattern fits (the
# pattern is not anchored).  The prefix is stripped again as long as it
# matches, because CMake 3.16 lets "^" match again after a replacement.
function amhd_nm_strong(file, tag,    cmd, line, rc, n, s) {
    cmd = q(nm_prog) " --defined-only -g " q(file) " 2>/dev/null"
    n = 0
    while ((rc = (cmd | getline line)) > 0) {
        if (match(line, /[0-9a-fA-F]+ [TDBRGS] ./)) {
            s = substr(line, RSTART)
            while (match(s, /^[0-9a-fA-F]+ [TDBRGS] /))
                s = substr(s, RLENGTH + 1)
            strong[tag, ++n] = s
        }
    }
    if (close(cmd) != 0 || rc < 0)
        nm_failed(" --defined-only -g ", file)
    return n
}

# amhd_nm_all: reads "nm file" and records under the key tag
#   line_of[tag, l]   for every processed line l, i.e. the CMake text
#                     contains "\n<l>\n";
#   present[tag, s]   for every s that follows a blank on some processed
#                     line, i.e. the CMake text contains " <s>\n";
#   has_frag[tag, k]  when the mangled-name fragment frag[k] occurs in some
#                     processed line (no fragment contains a line feed).
# Both CMake replacements act within single lines, so they are applied line
# by line, in the CMake order.
function amhd_nm_all(file, tag,    cmd, line, rc, head, s, p, k) {
    cmd = q(nm_prog) " " q(file) " 2>/dev/null"
    while ((rc = (cmd | getline line)) > 0) {
        # CMake: string(REGEX REPLACE "(^|\n)[0-9a-fA-F]* +([A-Za-z]) "
        # "\\1\\2 "), i.e. keep the type letter and the blank after it and
        # drop the address and blanks before it.  The match, if any, is at
        # the start of the line; the type letter is its last but one
        # character.  The loop repeats the replacement right after the
        # previous one, as CMake 3.16 does ("^" matches again there).
        if (match(line, /^[0-9a-fA-F]* +[A-Za-z] /)) {
            head = ""
            do {
                head = head substr(line, RLENGTH - 1, 2)
                line = substr(line, RLENGTH + 1)
            } while (match(line, /^[0-9a-fA-F]* +[A-Za-z] /))
            line = head line
        }
        # CMake: string(REGEX REPLACE "@+[A-Za-z0-9_.]+" ""), symbol
        # versions such as @@GLIBC_2.2.5.
        gsub(/@+[A-Za-z0-9_.]+/, "", line)
        line_of[tag, line] = 1
        s = line
        while ((p = index(s, " ")) > 0) {
            s = substr(s, p + 1)
            present[tag, s] = 1
        }
        for (k = 1; k <= nfrag; k++)
            if (index(line, frag[k]) > 0)
                has_frag[tag, k] = 1
    }
    if (close(cmd) != 0 || rc < 0)
        nm_failed(" ", file)
}

# amhd_require_absent: fails if any of the n strong symbols strong[src, i]
# is present in the nm text recorded under tag.  Every entry of the list is
# tested, duplicates included, in list order.
function amhd_require_absent(what, src, n, tag,    i, count, first) {
    count = 0
    for (i = 1; i <= n; i++) {
        if ((tag, strong[src, i]) in present) {
            if (count == 0)
                first = strong[src, i]
            count++
        }
    }
    if (count > 0)
        fail(what " contains " count " forbidden symbol(s), first: " first)
}

# amhd_require_no_mutators: fails if the nm text recorded under tag
# references a file-modifying function (a line "U <function>") or contains
# a file-stream or std::filesystem fragment, except those named in allowed
# (a ";"-separated list, as in the CMake call).  A function is exempt when
# it is an element of allowed (CMake: list(FIND)); a fragment is exempt when
# it occurs in the allowed text (CMake: MATCHES; the fragments contain no
# regular-expression operators, so this is a substring test).
function amhd_require_no_mutators(what, tag, allowed,    list, ok, n, i, k, found) {
    n = split(allowed, list, ";")
    for (i = 1; i <= n; i++)
        ok[list[i]] = 1
    found = ""
    for (i = 1; i <= nmut; i++)
        if (!(mut[i] in ok) && ((tag, "U " mut[i]) in line_of))
            found = found (found == "" ? "" : ";") mut[i]
    for (k = 1; k <= nfrag; k++)
        if (index(allowed, frag[k]) == 0 && ((tag, k) in has_frag))
            found = found (found == "" ? "" : ";") frag[k]
    if (found != "")
        fail(what " references file-modifying or file-stream symbols: " found)
}

BEGIN {
    nm_prog = ENVIRON["AMHD_CRI_NM"]
    codec_lib = ENVIRON["AMHD_CRI_CODEC_LIB"]
    reader_lib = ENVIRON["AMHD_CRI_READER_LIB"]
    writer_lib = ENVIRON["AMHD_CRI_WRITER_LIB"]
    inspect = ENVIRON["AMHD_CRI_INSPECT"]
    reader_only = ENVIRON["AMHD_CRI_READER_ONLY"]
    writer_user = ENVIRON["AMHD_CRI_WRITER_USER"]

    # Functions that modify the file system: the list _mutators of the
    # CMake script, verbatim and in its order (the order of the message).
    m = "write pwrite pwrite64 writev pwritev fwrite fputs fputc putc fprintf vfprintf"
    m = m " rename renameat renameat2 unlink unlinkat rmdir remove mkdir mkdirat"
    m = m " fsync fdatasync sync syncfs link linkat symlink symlinkat"
    m = m " truncate truncate64 ftruncate ftruncate64 creat creat64 mkstemp mkdtemp tmpfile"
    m = m " chmod fchmod fchmodat chown fchown lchown fchownat utime utimes utimensat futimens"
    m = m " fopen fopen64 freopen fdopen fallocate posix_fallocate mknod mknodat mkfifo mkfifoat"
    m = m " syscall system popen execv execve execvp fork vfork"
    nmut = split(m, mut, " ")
    # File streams and std::filesystem (mangled-name fragments).
    m = "St13basic_filebuf St14basic_ofstream St13basic_fstream St14basic_ifstream St10filesystem"
    nfrag = split(m, frag, " ")

    # --- 1. the writer symbols --------------------------------------------
    nwriter = amhd_nm_strong(writer_lib, "writer")
    if (nwriter < 10)
        fail("only " nwriter " strong symbols found in the writer library; the nm output is not being parsed")
    has_series = 0
    has_bundle = 0
    for (i = 1; i <= nwriter; i++) {
        if (index(strong["writer", i], "12SeriesWriter") > 0)
            has_series = 1
        if (index(strong["writer", i], "12BundleWriter") > 0)
            has_bundle = 1
    }
    if (!has_series || !has_bundle)
        fail("the writer library does not define SeriesWriter/BundleWriter symbols")

    # --- 2. no writer symbol in codec, reader, amhd-inspect, reader-only --
    # All four nm runs come before the first test, as in the CMake script,
    # so that an nm failure is reported before a violation.
    amhd_nm_all(codec_lib, "codec")
    amhd_nm_all(reader_lib, "reader")
    amhd_nm_all(inspect, "inspect")
    amhd_nm_all(reader_only, "reader_only")
    amhd_require_absent("the codec library (writer symbols)", "writer", nwriter, "codec")
    amhd_require_absent("the reader library (writer symbols)", "writer", nwriter, "reader")
    amhd_require_absent("amhd-inspect (writer symbols)", "writer", nwriter, "inspect")
    amhd_require_absent("the reader-only test program (writer symbols)", "writer", nwriter, "reader_only")

    # --- 3. the writer does not use the reader ----------------------------
    nreader = amhd_nm_strong(reader_lib, "reader")
    if (nreader < 10)
        fail("only " nreader " strong symbols found in the reader library")
    amhd_nm_all(writer_lib, "writer")
    amhd_require_absent("the writer library (reader symbols)", "reader", nreader, "writer")

    # --- 4. control: a program that links the writer shows writer symbols -
    amhd_nm_all(writer_user, "writer_user")
    seen = 0
    for (i = 1; i <= nwriter; i++)
        if (("writer_user", strong["writer", i]) in present)
            seen++
    if (seen < 5) {
        msg = "control failed: the writer-linked program shows only " seen " "
        fail(msg "writer symbols, so the absence found above proves nothing")
    }

    # --- 5. nothing that modifies the file system -------------------------
    amhd_require_no_mutators("the codec library", "codec", "")
    amhd_require_no_mutators("the reader library", "reader", "")
    # amhd-inspect creates its report (open + write), prints with printf or
    # fprintf and reads series.txt through an input file stream.
    m = "write;fprintf;vfprintf;fputs;fputc;putc;fwrite;St13basic_filebuf;St14basic_ifstream"
    amhd_require_no_mutators("amhd-inspect", "inspect", m)
    # Control for check 5: the writer renames, syncs and unlinks, so its nm
    # text must show such references, otherwise the pattern matches nothing.
    writer_mutators = 0
    n = split("fsync unlinkat mkdirat renameat", ctl, " ")
    for (i = 1; i <= n; i++)
        if (("writer", "U " ctl[i]) in line_of)
            writer_mutators++
    if (writer_mutators < 3) {
        msg = "control failed: the writer library shows only " writer_mutators " "
        fail(msg "of fsync/unlinkat/mkdirat/renameat, so check 5 proves nothing")
    }

    msg = "PASS (" nwriter " writer symbols absent from codec, reader, "
    msg = msg "amhd-inspect and the reader-only program; " nreader " reader symbols absent from the writer; "
    msg = msg seen " writer symbols visible in the writer-linked control; no file-modifying reference in "
    msg = msg "codec and reader)"
    print "CheckReaderIndependence: " msg
    exit 0
}
'

awk_cmd=${AWK:-awk}
result=$(
  AMHD_CRI_NM=$NM AMHD_CRI_CODEC_LIB=$CODEC_LIB AMHD_CRI_READER_LIB=$READER_LIB \
  AMHD_CRI_WRITER_LIB=$WRITER_LIB AMHD_CRI_INSPECT=$INSPECT \
  AMHD_CRI_READER_ONLY=$READER_ONLY AMHD_CRI_WRITER_USER=$WRITER_USER \
  "$awk_cmd" "$program" </dev/null
)
status=$?
# The verdict line goes to standard output on PASS and to standard error on
# a failure, as with the STATUS and FATAL_ERROR messages of CMake.
case $status in
  0) if [ -n "$result" ]; then printf '%s\n' "$result"; exit 0; fi ;;
  1) if [ -n "$result" ]; then printf '%s\n' "$result" >&2; exit 1; fi ;;
esac
not_performed "$awk_cmd ended with status $status without a verdict"
