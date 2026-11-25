# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
# This file is part of IP-Glasma; the license text is in LICENSE.
#
# cmake -DFILE=<path> -DSHA256=<expected> -P check_sha256.cmake
file(SHA256 ${FILE} actual)
if(NOT actual STREQUAL SHA256)
  message(FATAL_ERROR "${FILE}: SHA256 ${actual}, expected ${SHA256}. The reference table changed; "
                      "re-validate and update QS_TABLE_REFERENCE_SHA256.")
endif()
message("${FILE}: SHA256 OK")
