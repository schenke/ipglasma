# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
# This file is part of IP-Glasma; the license text is in LICENSE.
#
# cmake -DGEN=<generate_qs_table> -DBASH=<bash> -DDIR=<work dir> -P check_pair_rollback.cmake
# A forced replacement whose table write fails (file-size limit) must keep the
# previous table AND its .params, and leave no temporary or backup files. A
# successful forced replacement must replace both and leave nothing behind.
set(f ${DIR}/pair.dat)
file(REMOVE_RECURSE ${DIR})
file(MAKE_DIRECTORY ${DIR})
file(WRITE ${f} "ORIGINAL_TABLE\n")
file(WRITE ${f}.params "ORIGINAL_PARAMS\n")
# 20 kB limit: the ~1.4 kB parameter file can be staged, the ~40 kB table cannot
execute_process(COMMAND ${BASH} -c "trap '' XFSZ; ulimit -f 20; exec \"$0\" --set n_thickness=40 --force --output \"$1\""
                        ${GEN} ${f} RESULT_VARIABLE rv ERROR_VARIABLE err)
message("failed replacement: exit ${rv}; ${err}")
if(rv EQUAL 0)
  message(FATAL_ERROR "expected the write to fail under the file-size limit")
endif()
file(READ ${f} t)
file(READ ${f}.params pa)
if(NOT t STREQUAL "ORIGINAL_TABLE\n" OR NOT pa STREQUAL "ORIGINAL_PARAMS\n")
  message(FATAL_ERROR "previous pair not kept: table='${t}' params='${pa}'")
endif()
file(GLOB left ${DIR}/*)
list(LENGTH left n)
if(NOT n EQUAL 2)
  message(FATAL_ERROR "leftover files after the failed write: ${left}")
endif()
execute_process(COMMAND ${GEN} --set n_thickness=2 --set n_rapidity=3 --force --output ${f} RESULT_VARIABLE rv)
file(READ ${f} t)
file(READ ${f}.params pa)
file(GLOB left ${DIR}/*)
list(LENGTH left n)
if(NOT rv EQUAL 0 OR t MATCHES "ORIGINAL" OR NOT pa MATCHES "^# parameters of" OR NOT n EQUAL 2)
  message(FATAL_ERROR "successful forced replacement wrong: exit ${rv}, files ${left}")
endif()
message("previous pair kept on failure; replaced cleanly on success")
