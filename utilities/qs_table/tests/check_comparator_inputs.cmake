# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
# This file is part of IP-Glasma; the license text is in LICENSE.
#
# cmake -DCMP=<compare_qs_tables> -DDIR=<work dir> -P check_comparator_inputs.cmake
# compare_qs_tables must never replace an input table with its --csv output
# (independent audit 2026-11-25, R03): the CSV path equal to either input,
# a symbolic link or a hard link to it, is refused (exit 2) even with
# --force-csv; an existing CSV is replaced only with --force-csv.
file(REMOVE_RECURSE ${DIR})
file(MAKE_DIRECTORY ${DIR})
file(WRITE ${DIR}/ref.dat "0 1 2\n")
file(WRITE ${DIR}/cand.dat "0 1 2\n")
file(SHA256 ${DIR}/ref.dat h_ref)
file(SHA256 ${DIR}/cand.dat h_cand)
file(CREATE_LINK ${DIR}/ref.dat ${DIR}/sym_ref.dat SYMBOLIC)
file(CREATE_LINK ${DIR}/cand.dat ${DIR}/hard_cand.dat)
file(WRITE ${DIR}/old.csv "KEEP\n")

function(expect code)
  execute_process(COMMAND ${CMP} ${DIR}/ref.dat ${DIR}/cand.dat ${ARGN}
                  RESULT_VARIABLE rv OUTPUT_VARIABLE out ERROR_VARIABLE err)
  message("compare_qs_tables ${ARGN}: exit ${rv}; ${err}")
  if(NOT "${rv}" STREQUAL "${code}")
    message(FATAL_ERROR "expected exit ${code}, got ${rv}")
  endif()
endfunction()

expect(2 --csv ${DIR}/ref.dat)
expect(2 --csv ${DIR}/cand.dat)
expect(2 --csv ${DIR}/sym_ref.dat)
expect(2 --csv ${DIR}/hard_cand.dat)
expect(2 --csv ${DIR}/ref.dat --force-csv)
expect(2 --csv ${DIR}/sym_ref.dat --force-csv)
expect(2 --csv ${DIR}/old.csv)
file(READ ${DIR}/old.csv kept)
if(NOT kept STREQUAL "KEEP\n")
  message(FATAL_ERROR "existing CSV replaced without --force-csv")
endif()
file(SHA256 ${DIR}/ref.dat h_ref2)
file(SHA256 ${DIR}/cand.dat h_cand2)
if(NOT h_ref2 STREQUAL h_ref OR NOT h_cand2 STREQUAL h_cand)
  message(FATAL_ERROR "an input table was modified")
endif()
expect(0 --csv ${DIR}/new.csv)
expect(0 --csv ${DIR}/old.csv --force-csv)
file(READ ${DIR}/new.csv a)
file(READ ${DIR}/old.csv b)
if(NOT a MATCHES "^y,T,qs2_reference" OR NOT b MATCHES "^y,T,qs2_reference")
  message(FATAL_ERROR "CSV output missing or wrong")
endif()
message("inputs preserved in every case")
