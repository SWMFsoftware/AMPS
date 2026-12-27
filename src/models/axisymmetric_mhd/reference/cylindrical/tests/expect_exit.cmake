# expect_exit.cmake -- run a program and require BOTH its exit code and a
# pattern in its combined output (CTest's PASS_REGULAR_EXPRESSION alone would
# ignore the exit code).
#
#   cmake -DCOMMAND_LINE="prog|arg|arg" -DEXPECT_EXIT=<code>
#         [-DEXPECT_REGEX=<regex>] -P expect_exit.cmake
#
# COMMAND_LINE uses '|' as separator because a CMake list cannot be passed
# through -D unchanged.
if(NOT DEFINED COMMAND_LINE OR NOT DEFINED EXPECT_EXIT)
  message(FATAL_ERROR "expect_exit.cmake: COMMAND_LINE and EXPECT_EXIT are required")
endif()
string(REPLACE "|" ";" _cmd "${COMMAND_LINE}")
execute_process(COMMAND ${_cmd} RESULT_VARIABLE _code OUTPUT_VARIABLE _out ERROR_VARIABLE _err)
message("${_out}${_err}")
if(NOT "${_code}" STREQUAL "${EXPECT_EXIT}")
  message(FATAL_ERROR "expect_exit.cmake: exit code ${_code}, expected ${EXPECT_EXIT}")
endif()
if(DEFINED EXPECT_REGEX)
  if(NOT "${_out}${_err}" MATCHES "${EXPECT_REGEX}")
    message(FATAL_ERROR "expect_exit.cmake: output does not match '${EXPECT_REGEX}'")
  endif()
endif()
message("expect_exit.cmake: exit code ${_code} as expected")
