# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
# This file is part of IP-Glasma; the license text is in LICENSE.
#
# cmake -DEXPECT=<exit code> -DCMD=<prog|arg|...> [-DSTDOUT=<file>] [-DMATCH=<regex>]
#       -P run_expect.cmake
# MATCH is searched in standard output and standard error together.
string(REPLACE "|" ";" cmd "${CMD}")
if(STDOUT)
  execute_process(COMMAND ${cmd} RESULT_VARIABLE rv OUTPUT_FILE ${STDOUT} ERROR_VARIABLE err)
else()
  execute_process(COMMAND ${cmd} RESULT_VARIABLE rv OUTPUT_VARIABLE out ERROR_VARIABLE err)
endif()
message("exit ${rv}; stderr: ${err}")
if(NOT "${rv}" STREQUAL "${EXPECT}")
  message(FATAL_ERROR "expected exit code ${EXPECT}, got ${rv}")
endif()
if(DEFINED MATCH AND NOT "${out}${err}" MATCHES "${MATCH}")
  message(FATAL_ERROR "output does not match '${MATCH}'")
endif()
