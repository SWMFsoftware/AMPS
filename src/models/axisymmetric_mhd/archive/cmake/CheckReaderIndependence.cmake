# cmake/CheckReaderIndependence.cmake -- symbol-level proof of the dependency
# rule of proposal 3.1: "The reader never links solver or writer."
#
#   cmake -DNM=<nm> -DCODEC_LIB=<libamhd_archive_codec.a>
#         -DREADER_LIB=<libamhd_reader.a> -DWRITER_LIB=<libamhd_writer.a>
#         -DINSPECT=<amhd-inspect> -DREADER_ONLY=<amhd-test-archive-reader-only>
#         -DWRITER_USER=<amhd-archive-make-fixture>
#         -P CheckReaderIndependence.cmake
#
# Checks (any violation is a FATAL_ERROR, i.e. a failed test):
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
#      report (open, write).
#
# "Strongly defined external" means nm type T, D, B, R, G or S.  Weak
# symbols (inline functions and template instantiations of shared headers,
# types W, V, u) are legitimately present in several libraries.
#
# Limits of this check: whether an open() call asks for write access cannot
# be seen in a symbol table.  That the reader opens read-only is shown by
# the tests that compare the archive tree digest before and after reading.
cmake_minimum_required(VERSION 3.16)

foreach(_var NM CODEC_LIB READER_LIB WRITER_LIB INSPECT READER_ONLY WRITER_USER)
  if(NOT DEFINED ${_var} OR "${${_var}}" STREQUAL "")
    message(FATAL_ERROR "CheckReaderIndependence: -D${_var}=... is required; the symbol check was NOT performed")
  endif()
endforeach()
if(NOT EXISTS "${NM}")
  message(FATAL_ERROR "CheckReaderIndependence: nm not found at '${NM}'; the symbol check was NOT performed")
endif()
foreach(_var CODEC_LIB READER_LIB WRITER_LIB INSPECT READER_ONLY WRITER_USER)
  if(NOT EXISTS "${${_var}}")
    message(FATAL_ERROR "CheckReaderIndependence: ${_var}='${${_var}}' does not exist")
  endif()
endforeach()

# All symbols of a file as one text ("<type> <name>\n" per symbol, version
# suffixes such as @@GLIBC_2.2.5 removed), in `out_var`.
function(amhd_nm_all file out_var)
  execute_process(COMMAND "${NM}" "${file}" RESULT_VARIABLE _rc OUTPUT_VARIABLE _out ERROR_VARIABLE _err)
  if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "CheckReaderIndependence: nm failed on ${file}: ${_err}")
  endif()
  # Drop the address column and symbol versions; keep "<type> <name>".
  string(REGEX REPLACE "(^|\n)[0-9a-fA-F]* +([A-Za-z]) " "\\1\\2 " _out "${_out}")
  string(REGEX REPLACE "@+[A-Za-z0-9_.]+" "" _out "${_out}")
  set(${out_var} "\n${_out}\n" PARENT_SCOPE)
endfunction()

# Names of the strongly defined external symbols of a file, as a list.
function(amhd_nm_strong file out_var)
  execute_process(COMMAND "${NM}" --defined-only -g "${file}" RESULT_VARIABLE _rc OUTPUT_VARIABLE _out ERROR_VARIABLE _err)
  if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "CheckReaderIndependence: nm failed on ${file}: ${_err}")
  endif()
  string(REGEX MATCHALL "[0-9a-fA-F]+ [TDBRGS] [^\n]+" _lines "${_out}")
  set(_names)
  foreach(_line IN LISTS _lines)
    string(REGEX REPLACE "^[0-9a-fA-F]+ [TDBRGS] " "" _name "${_line}")
    list(APPEND _names "${_name}")
  endforeach()
  set(${out_var} "${_names}" PARENT_SCOPE)
endfunction()

# Fail if any name of `names` is defined or referenced in `text`.
function(amhd_require_absent what names text)
  set(_found)
  foreach(_name IN LISTS names)
    string(FIND "${text}" " ${_name}\n" _pos)
    if(NOT _pos EQUAL -1)
      list(APPEND _found "${_name}")
    endif()
  endforeach()
  if(_found)
    list(LENGTH _found _n)
    list(GET _found 0 _first)
    message(FATAL_ERROR "CheckReaderIndependence: ${what} contains ${_n} forbidden symbol(s), first: ${_first}")
  endif()
endfunction()

# --- 1. the writer's symbols --------------------------------------------------
amhd_nm_strong("${WRITER_LIB}" _writer_symbols)
list(LENGTH _writer_symbols _writer_count)
if(_writer_count LESS 10)
  message(FATAL_ERROR "CheckReaderIndependence: only ${_writer_count} strong symbols found in the writer library; "
                      "the nm output is not being parsed")
endif()
set(_has_series_writer OFF)
set(_has_bundle_writer OFF)
foreach(_name IN LISTS _writer_symbols)
  if(_name MATCHES "12SeriesWriter")
    set(_has_series_writer ON)
  endif()
  if(_name MATCHES "12BundleWriter")
    set(_has_bundle_writer ON)
  endif()
endforeach()
if(NOT _has_series_writer OR NOT _has_bundle_writer)
  message(FATAL_ERROR "CheckReaderIndependence: the writer library does not define SeriesWriter/BundleWriter symbols")
endif()

# --- 2. no writer symbol in codec, reader, amhd-inspect, reader-only test ------
amhd_nm_all("${CODEC_LIB}" _codec_text)
amhd_nm_all("${READER_LIB}" _reader_text)
amhd_nm_all("${INSPECT}" _inspect_text)
amhd_nm_all("${READER_ONLY}" _reader_only_text)
amhd_require_absent("the codec library (writer symbols)" "${_writer_symbols}" "${_codec_text}")
amhd_require_absent("the reader library (writer symbols)" "${_writer_symbols}" "${_reader_text}")
amhd_require_absent("amhd-inspect (writer symbols)" "${_writer_symbols}" "${_inspect_text}")
amhd_require_absent("the reader-only test program (writer symbols)" "${_writer_symbols}" "${_reader_only_text}")

# --- 3. the writer does not use the reader -----------------------------------
amhd_nm_strong("${READER_LIB}" _reader_symbols)
list(LENGTH _reader_symbols _reader_count)
if(_reader_count LESS 10)
  message(FATAL_ERROR "CheckReaderIndependence: only ${_reader_count} strong symbols found in the reader library")
endif()
amhd_nm_all("${WRITER_LIB}" _writer_text)
amhd_require_absent("the writer library (reader symbols)" "${_reader_symbols}" "${_writer_text}")

# --- 4. control: a program that links the writer shows writer symbols ------
amhd_nm_all("${WRITER_USER}" _writer_user_text)
set(_seen 0)
foreach(_name IN LISTS _writer_symbols)
  string(FIND "${_writer_user_text}" " ${_name}\n" _pos)
  if(NOT _pos EQUAL -1)
    math(EXPR _seen "${_seen} + 1")
  endif()
endforeach()
if(_seen LESS 5)
  message(FATAL_ERROR "CheckReaderIndependence: control failed: the writer-linked program shows only ${_seen} "
                      "writer symbols, so the absence found above proves nothing")
endif()

# --- 5. nothing that modifies the file system --------------------------------
set(_mutators
    write pwrite pwrite64 writev pwritev fwrite fputs fputc putc fprintf vfprintf
    rename renameat renameat2 unlink unlinkat rmdir remove mkdir mkdirat
    fsync fdatasync sync syncfs link linkat symlink symlinkat
    truncate truncate64 ftruncate ftruncate64 creat creat64 mkstemp mkdtemp tmpfile
    chmod fchmod fchmodat chown fchown lchown fchownat utime utimes utimensat futimens
    fopen fopen64 freopen fdopen fallocate posix_fallocate mknod mknodat mkfifo mkfifoat
    syscall system popen execv execve execvp fork vfork)
function(amhd_require_no_mutators what text allowed)
  set(_found)
  foreach(_fn IN LISTS _mutators)
    list(FIND allowed "${_fn}" _ok)
    if(_ok EQUAL -1)
      string(FIND "${text}" "\nU ${_fn}\n" _pos)
      if(NOT _pos EQUAL -1)
        list(APPEND _found "${_fn}")
      endif()
    endif()
  endforeach()
  # File streams and std::filesystem (mangled name fragments).
  foreach(_fragment "St13basic_filebuf" "St14basic_ofstream" "St13basic_fstream" "St14basic_ifstream" "St10filesystem")
    if(NOT "${allowed}" MATCHES "${_fragment}")
      string(FIND "${text}" "${_fragment}" _pos)
      if(NOT _pos EQUAL -1)
        list(APPEND _found "${_fragment}")
      endif()
    endif()
  endforeach()
  if(_found)
    message(FATAL_ERROR "CheckReaderIndependence: ${what} references file-modifying or file-stream symbols: ${_found}")
  endif()
endfunction()
amhd_require_no_mutators("the codec library" "${_codec_text}" "")
amhd_require_no_mutators("the reader library" "${_reader_text}" "")
# amhd-inspect creates its report (open + write), prints with printf/fprintf
# and reads series.txt through an input file stream; nothing else.
amhd_require_no_mutators("amhd-inspect" "${_inspect_text}"
                         "write;fprintf;vfprintf;fputs;fputc;putc;fwrite;St13basic_filebuf;St14basic_ifstream")

# Control for check 5: the writer library must show such references (it
# renames, syncs and unlinks), otherwise the pattern matches nothing.
set(_writer_mutators 0)
foreach(_fn fsync unlinkat mkdirat renameat)
  string(FIND "${_writer_text}" "\nU ${_fn}\n" _pos)
  if(NOT _pos EQUAL -1)
    math(EXPR _writer_mutators "${_writer_mutators} + 1")
  endif()
endforeach()
if(_writer_mutators LESS 3)
  message(FATAL_ERROR "CheckReaderIndependence: control failed: the writer library shows only ${_writer_mutators} "
                      "of fsync/unlinkat/mkdirat/renameat, so check 5 proves nothing")
endif()

message(STATUS "CheckReaderIndependence: PASS (${_writer_count} writer symbols absent from codec, reader, "
               "amhd-inspect and the reader-only program; ${_reader_count} reader symbols absent from the writer; "
               "${_seen} writer symbols visible in the writer-linked control; no file-modifying reference in "
               "codec and reader)")
