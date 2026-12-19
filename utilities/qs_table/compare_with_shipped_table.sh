#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
# This file is part of IP-Glasma; the license text is in LICENSE.
#
# Builds the generator, regenerates the saturation-scale table and compares
# every entry with the table shipped with IP-Glasma.
#
#   utilities/qs_table/compare_with_shipped_table.sh [--with-2019]
#
# --with-2019 also compares the 200-point table of 2019
# (qs2Adj_vs_Tp_vs_Y_200.in), taken from the git history (commit 82c474e).
# Exit status 0 if every comparison passes (max |relative difference|
# <= 6e-4, median <= 1e-4), 1 otherwise.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "${here}/../.." && pwd)"
build="${here}/build"
work="$(mktemp -d)"
trap 'rm -rf "${work}"' EXIT

cmake -S "${here}" -B "${build}" -DCMAKE_BUILD_TYPE=Release > /dev/null
cmake --build "${build}" --target qs_table_generate_qs_table qs_table_compare_qs_tables > /dev/null

status=0
compare() {  # compare N_THICKNESS SHIPPED_TABLE
    echo "== ${1} thickness points vs $(basename "$2")"
    "${build}/generate_qs_table" --n-thickness "$1" --no-params-file \
        --output "${work}/qs2_$1.dat"
    "${build}/compare_qs_tables" "$2" "${work}/qs2_$1.dat" || status=1
}

compare 240 "${root}/qs2Adj_vs_Tp_vs_Y_240.in"
if [[ "${1:-}" == "--with-2019" ]]; then
    git -C "${root}" show 82c474e:qs2Adj_vs_Tp_vs_Y_200.in > "${work}/shipped_200.in"
    compare 200 "${work}/shipped_200.in"
fi
exit "${status}"
