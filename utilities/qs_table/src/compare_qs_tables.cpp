// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

// Compares every entry of two saturation-scale tables ("y T Q_s^2" lines).
// Fails (exit 1) unless the (y, T) columns agree in every row and the
// relative Q_s^2 differences are within the given limits. The optional CSV
// output never replaces an input table (independent audit 2026-11-25, R03):
// a --csv path that is either input, also through a symbolic or hard link,
// is refused, and an existing CSV file is replaced only with --force-csv.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "cli.h"

#if !defined(_WIN32)
#include <sys/stat.h>
#endif

namespace {
// True if `a` and `b` name the same existing file (same device and inode,
// following symbolic links), so that hard and symbolic links are detected.
// On Windows (untested) only identical path strings are detected.
bool same_file(const std::string& a, const std::string& b) {
#if !defined(_WIN32)
    struct stat sa, sb;
    if (stat(a.c_str(), &sa) != 0 || stat(b.c_str(), &sb) != 0) return false;
    return sa.st_dev == sb.st_dev && sa.st_ino == sb.st_ino;
#else
    return a == b;
#endif
}

struct Row {
    double y, t, qs2;
};

std::vector<Row> read_table(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read '" + path + "'");
    std::vector<Row> rows;
    std::string line;
    int number = 0;
    while (std::getline(in, line)) {
        ++number;
        std::istringstream ls(line);
        Row r {};
        std::string extra;
        if (!(ls >> r.y >> r.t >> r.qs2) || (ls >> extra))
            throw std::runtime_error(
                path + ":" + std::to_string(number)
                + ": expected three numbers");
        if (!std::isfinite(r.y) || !std::isfinite(r.t) || !std::isfinite(r.qs2)
            || !(r.qs2 > 0))
            throw std::runtime_error(
                path + ":" + std::to_string(number)
                + ": non-finite or non-positive value");
        rows.push_back(r);
    }
    if (rows.empty()) throw std::runtime_error("'" + path + "' is empty");
    return rows;
}

double parse_limit(const char* s) {
    char* end = nullptr;
    const double v = std::strtod(s, &end);
    if (end == s || *end != '\0' || !(v > 0))
        throw std::invalid_argument(std::string("bad limit '") + s + "'");
    return v;
}
}  // namespace

int main(int argc, char** argv) {
    std::string ref_path, new_path, csv_path;
    double max_limit = 6e-4, median_limit = 1e-4;
    bool force_csv = false;
    try {
        std::vector<std::string> positional;
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            if (a == "--max-rel" && i + 1 < argc)
                max_limit = parse_limit(argv[++i]);
            else if (a == "--median-rel" && i + 1 < argc)
                median_limit = parse_limit(argv[++i]);
            else if (a == "--csv" && i + 1 < argc)
                csv_path = argv[++i];
            else if (a == "--force-csv")
                force_csv = true;
            else if (!a.empty() && a[0] == '-')
                throw std::invalid_argument("unknown option '" + a + "'");
            else
                positional.push_back(a);
        }
        if (positional.size() != 2)
            throw std::invalid_argument("need REFERENCE and CANDIDATE");
        ref_path = positional[0];
        new_path = positional[1];
        if (!csv_path.empty()) {
            if (same_file(csv_path, ref_path) || same_file(csv_path, new_path)
                || csv_path == ref_path || csv_path == new_path)
                throw std::invalid_argument(
                    "refusing to write --csv '" + csv_path
                    + "': it is one of the input tables");
            if (!force_csv && qs::cli::path_exists(csv_path))
                throw std::invalid_argument(
                    "'" + csv_path
                    + "' exists; refusing to overwrite it (use --force-csv)");
        }
    } catch (const std::invalid_argument& e) {
        std::fprintf(
            stderr,
            "error: %s\nusage: compare_qs_tables REFERENCE CANDIDATE "
            "[--max-rel X] [--median-rel X] "
            "[--csv FILE [--force-csv]]\n  defaults: --max-rel 6e-4 "
            "--median-rel 1e-4\n",
            e.what());
        return 2;
    }
    try {
        const auto ref = read_table(ref_path), cand = read_table(new_path);
        if (ref.size() != cand.size())
            throw std::runtime_error(
                "row counts differ: " + std::to_string(ref.size()) + " vs "
                + std::to_string(cand.size()));
        std::vector<double> rel(ref.size());
        std::size_t worst = 0, identical = 0;
        for (std::size_t k = 0; k < ref.size(); ++k) {
            if (ref[k].y != cand[k].y || ref[k].t != cand[k].t)
                throw std::runtime_error(
                    "(y, T) differ at row " + std::to_string(k + 1));
            rel[k] = cand[k].qs2 / ref[k].qs2 - 1.0;
            if (cand[k].qs2 == ref[k].qs2) ++identical;
            if (std::abs(rel[k]) > std::abs(rel[worst])) worst = k;
        }
        std::vector<double> a(rel.size());
        std::transform(rel.begin(), rel.end(), a.begin(), [](double v) {
            return std::abs(v);
        });
        std::vector<double> sorted = a;
        std::sort(sorted.begin(), sorted.end());
        auto pct = [&](double q) {
            return sorted[std::min(
                sorted.size() - 1, std::size_t(q * (sorted.size() - 1) + 0.5))];
        };
        const double median = pct(0.5), max = sorted.back();
        auto count_above = [&](double lim) {
            return std::count_if(
                a.begin(), a.end(), [&](double v) { return v > lim; });
        };
        std::printf(
            "rows %zu; (y, T) identical in all rows; Q_s^2 identical as "
            "printed in %zu rows\n",
            ref.size(), identical);
        std::printf(
            "|relative difference|: median %.3e  p90 %.3e  p99 %.3e  max "
            "%.3e\n",
            median, pct(0.9), pct(0.99), max);
        std::printf(
            "worst row %zu: y = %g, T = %g, reference %g, candidate %g "
            "(%+.3e)\n",
            worst + 1, ref[worst].y, ref[worst].t, ref[worst].qs2,
            cand[worst].qs2, rel[worst]);
        std::printf(
            "rows above 1e-4: %ld, above 5e-4: %ld, above 1e-3: %ld\n",
            long(count_above(1e-4)), long(count_above(5e-4)),
            long(count_above(1e-3)));
        if (!csv_path.empty()) {
            std::string csv =
                "y,T,qs2_reference,qs2_candidate,relative_difference\n";
            char line[160];
            for (std::size_t k = 0; k < ref.size(); ++k) {
                std::snprintf(
                    line, sizeof line, "%g,%g,%.9g,%.9g,%.6e\n", ref[k].y,
                    ref[k].t, ref[k].qs2, cand[k].qs2, rel[k]);
                csv += line;
            }
            // staged write: a failure leaves any existing file untouched
            qs::cli::write_file_atomically(csv_path, csv, force_csv);
        }
        const bool ok = max <= max_limit && median <= median_limit;
        std::printf(
            "acceptance (max <= %.1e, median <= %.1e): %s\n", max_limit,
            median_limit, ok ? "PASS" : "FAIL");
        return ok ? 0 : 1;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
