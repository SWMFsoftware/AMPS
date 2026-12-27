# cmake/CheckSources.cmake -- source hygiene of the archive sub-project.
#
#   cmake -DROOT=<archive source directory> -P CheckSources.cmake
#
# Every regular file below ROOT must
#   * not contain either of the two placeholder tokens that the AMPS build
#     rewrites (a dollar sign directly followed by the word PREFIX and a
#     colon; a dollar sign directly followed by the word ERRORLOG);
#   * have no trailing blanks or tabs at a line end, no carriage return and
#     no NUL byte, and end with a line feed;
#   * be well-formed UTF-8.
# The tokens are assembled from pieces so that this file does not contain
# them.  The script first checks itself on samples that must be caught.
cmake_minimum_required(VERSION 3.16)

if(NOT DEFINED ROOT OR NOT IS_DIRECTORY "${ROOT}")
  message(FATAL_ERROR "CheckSources: -DROOT=<directory> is required; the check was NOT performed")
endif()

set(_dollar "$")
string(CONCAT _token_prefix "${_dollar}" "PRE" "FIX" ":")
string(CONCAT _token_errorlog "${_dollar}" "ERROR" "LOG")

# A run of non-ASCII bytes written as " xx xx ..." is well-formed UTF-8
# (RFC 3629: no overlong forms, no surrogates, nothing above U+10FFFF).
set(_c "[89ab][0-9a-f]")
set(_utf8_run "^(( c[2-9a-f]| d[0-9a-f]) ${_c}|( e0 [ab][0-9a-f]| e[1-9a-ce-f] ${_c}| ed [89][0-9a-f]) ${_c}|( f0 [9ab][0-9a-f]| f[1-3] ${_c}| f4 8[0-9a-f]) ${_c} ${_c})+$")

# Returns the problems of `content`/`hex` (empty when clean).
function(amhd_source_problems content hex out_var)
  set(_problems)
  string(FIND "${content}" "${_token_prefix}" _pos)
  if(NOT _pos EQUAL -1)
    list(APPEND _problems "placeholder token 1 (dollar PREFIX colon)")
  endif()
  string(FIND "${content}" "${_token_errorlog}" _pos)
  if(NOT _pos EQUAL -1)
    list(APPEND _problems "placeholder token 2 (dollar ERRORLOG)")
  endif()
  # Bytes as " xx" groups.
  string(REGEX REPLACE "(..)" " \\1" _bytes "${hex}")
  if(_bytes MATCHES " 00")
    list(APPEND _problems "NUL byte")
  endif()
  if(_bytes MATCHES " 0d")
    list(APPEND _problems "carriage return")
  endif()
  if(_bytes MATCHES "( 20| 09) 0a" OR _bytes MATCHES "( 20| 09)$")
    list(APPEND _problems "trailing whitespace")
  endif()
  if(NOT _bytes MATCHES " 0a$")
    list(APPEND _problems "no final line feed")
  endif()
  # UTF-8: replace every ASCII byte by a separator, then validate each run.
  string(REGEX REPLACE " [0-7][0-9a-f]" "|" _runs "${_bytes}")
  string(REGEX REPLACE "[|]+" ";" _runs "${_runs}")
  foreach(_run IN LISTS _runs)
    if(NOT _run STREQUAL "" AND NOT _run MATCHES "${_utf8_run}")
      list(APPEND _problems "bytes${_run} are not well-formed UTF-8")
      break()
    endif()
  endforeach()
  set(${out_var} "${_problems}" PARENT_SCOPE)
endfunction()

# --- self-test: each kind of defect must be caught ----------------------------
function(amhd_expect_problem name content hex needle)
  amhd_source_problems("${content}" "${hex}" _p)
  if(NOT "${_p}" MATCHES "${needle}")
    message(FATAL_ERROR "CheckSources: self-test '${name}' failed: got '${_p}', expected '${needle}'")
  endif()
endfunction()
amhd_expect_problem(token1 "x ${_token_prefix} y\n" "780a" "placeholder token 1")
amhd_expect_problem(token2 "x ${_token_errorlog} y\n" "780a" "placeholder token 2")
amhd_expect_problem(trailing_blank "" "61200a" "trailing whitespace")
amhd_expect_problem(trailing_tab "" "61090a620a" "trailing whitespace")
amhd_expect_problem(carriage_return "" "610d0a" "carriage return")
amhd_expect_problem(no_final_lf "" "6162" "no final line feed")
amhd_expect_problem(nul "" "61000a" "NUL byte")
amhd_expect_problem(overlong "" "c0af0a" "not well-formed UTF-8")
amhd_expect_problem(surrogate "" "eda0800a" "not well-formed UTF-8")
amhd_expect_problem(truncated_sequence "" "e2820a" "not well-formed UTF-8")
amhd_expect_problem(stray_continuation "" "61800a" "not well-formed UTF-8")
amhd_expect_problem(above_max "" "f49080800a" "not well-formed UTF-8")
amhd_source_problems("plain\n" "c2a720e282ac20f09f98800a" _clean)  # section sign, euro sign, U+1F600
if(NOT "${_clean}" STREQUAL "")
  message(FATAL_ERROR "CheckSources: self-test 'valid UTF-8' failed: got '${_clean}'")
endif()

# --- the files ------------------------------------------------------------------
file(GLOB_RECURSE _files LIST_DIRECTORIES false "${ROOT}/*")
list(LENGTH _files _count)
if(_count LESS 20)
  message(FATAL_ERROR "CheckSources: only ${_count} files found below ${ROOT}; the check did not see the sources")
endif()
set(_bad)
foreach(_file IN LISTS _files)
  file(READ "${_file}" _content)
  file(READ "${_file}" _hex HEX)
  amhd_source_problems("${_content}" "${_hex}" _problems)
  if(_problems)
    file(RELATIVE_PATH _rel "${ROOT}" "${_file}")
    list(APPEND _bad "${_rel}: ${_problems}")
  endif()
endforeach()
if(_bad)
  string(REPLACE ";" "\n  " _text "${_bad}")
  message(FATAL_ERROR "CheckSources: FAIL\n  ${_text}")
endif()
message(STATUS "CheckSources: PASS (${_count} files: no placeholder token, no trailing whitespace, UTF-8)")
