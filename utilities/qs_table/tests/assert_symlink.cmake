# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
# This file is part of IP-Glasma; the license text is in LICENSE.
#
# cmake -DPATH=<path> -P assert_symlink.cmake: fails unless PATH is a symlink.
if(NOT IS_SYMLINK "${PATH}")
  message(FATAL_ERROR "${PATH} is no longer a symlink")
endif()
message("${PATH} is still a symlink")
