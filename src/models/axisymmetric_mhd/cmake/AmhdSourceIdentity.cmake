# cmake/AmhdSourceIdentity.cmake -- the source identity of a build (part 2,
# stage B; DECISIONS.md item 31, reading w; proposal C1 "code revision, code
# tree digest" and C5 "Record source ... identities").
#
# Run in script mode at EVERY build (a custom target of the top-level
# CMakeLists.txt), so that the identity is never older than the sources:
#   cmake -DAMHD_SOURCE_DIR=<library root> -DAMHD_OUTPUT=<header to write>
#         -DAMHD_COMPILER=<compiler, version and flags>
#         [-DAMHD_GIT=<git program>] -P cmake/AmhdSourceIdentity.cmake
#
# It writes the header <AMHD_OUTPUT> with four constants of namespace
# AMPS::MHD:
#   kSourceTreeDigest  SHA-256 (64 lowercase hex) of the text made of one line
#                      "<SHA-256 of the file><two blanks><path>\n" for every
#                      file below the library root whose name does not end in
#                      ".md", with the path relative to the library root and
#                      the lines in ascending bytewise path order.  Markdown
#                      is left out because documentation is not code; every
#                      other file counts, tests and build files included.
#   kSourceFileCount   number of files in that list
#   kSourceRevision    the commit of the checkout that contains the library
#                      (git rev-parse HEAD), followed by "+dirty" when git
#                      reports any difference below the library root, an
#                      untracked file included; "unknown" when git or the
#                      checkout is not available.  An identifier token.
#   kCompilerIdentity  the text given as AMHD_COMPILER
# The header is rewritten only when its content changes, so a build whose
# sources did not change recompiles nothing because of it.
#
# Failure: a file that cannot be hashed stops the build (FATAL_ERROR).
if(NOT AMHD_SOURCE_DIR OR NOT AMHD_OUTPUT)
  message(FATAL_ERROR "AmhdSourceIdentity.cmake needs AMHD_SOURCE_DIR and AMHD_OUTPUT")
endif()

file(GLOB_RECURSE _files LIST_DIRECTORIES false RELATIVE "${AMHD_SOURCE_DIR}" "${AMHD_SOURCE_DIR}/*")
list(FILTER _files EXCLUDE REGEX "\\.md$")
list(SORT _files COMPARE STRING CASE SENSITIVE)
set(_listing "")
set(_count 0)
foreach(_file IN LISTS _files)
  file(SHA256 "${AMHD_SOURCE_DIR}/${_file}" _hash)
  string(APPEND _listing "${_hash}  ${_file}\n")
  math(EXPR _count "${_count} + 1")
endforeach()
if(_count EQUAL 0)
  message(FATAL_ERROR "AmhdSourceIdentity.cmake found no file below ${AMHD_SOURCE_DIR}")
endif()
string(SHA256 _digest "${_listing}")

set(_revision "unknown")
if(AMHD_GIT)
  execute_process(COMMAND "${AMHD_GIT}" -C "${AMHD_SOURCE_DIR}" rev-parse HEAD
                  RESULT_VARIABLE _status OUTPUT_VARIABLE _head ERROR_QUIET OUTPUT_STRIP_TRAILING_WHITESPACE)
  if(_status EQUAL 0 AND _head MATCHES "^[0-9a-f]+$")
    set(_revision "${_head}")
    execute_process(COMMAND "${AMHD_GIT}" -C "${AMHD_SOURCE_DIR}" status --porcelain -- .
                    RESULT_VARIABLE _status OUTPUT_VARIABLE _changes ERROR_QUIET)
    if(NOT _status EQUAL 0 OR NOT _changes STREQUAL "")
      string(APPEND _revision "+dirty")
    endif()
  endif()
endif()

# The compiler text becomes a C++ string literal.
string(REPLACE "\\" "\\\\" _compiler "${AMHD_COMPILER}")
string(REPLACE "\"" "\\\"" _compiler "${_compiler}")

set(_header "// Generated at every build by cmake/AmhdSourceIdentity.cmake; do not edit.
// The meaning of each constant is described in that file.
#pragma once

namespace AMPS::MHD {

inline constexpr char kSourceTreeDigest[] = \"${_digest}\";
inline constexpr int kSourceFileCount = ${_count};
inline constexpr char kSourceRevision[] = \"${_revision}\";
inline constexpr char kCompilerIdentity[] = \"${_compiler}\";

}  // namespace AMPS::MHD
")
set(_old "")
if(EXISTS "${AMHD_OUTPUT}")
  file(READ "${AMHD_OUTPUT}" _old)
endif()
if(NOT _old STREQUAL _header)
  file(WRITE "${AMHD_OUTPUT}" "${_header}")
endif()
