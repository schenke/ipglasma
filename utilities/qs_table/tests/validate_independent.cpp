// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

// Comparisons with independent reference values (tests/data, from the
// independent audit of 25 November 2026) and other validation checks. Each
// mode tests one category, which the CTest names repeat:
//   xg-corpus FILE         gluon evolution + inverse Mellin transform
//   xg-conventions FILE    the same, with one convention changed at a time
//   corners FILE           the same, at all corners of the validated
//                          numerical ranges (2^5 combinations)
//   roots FILE             saturation-root determination, full default grid
//   sensitivity            physics-prescription sensitivity (rezaeian2013
//                          vs default), NOT an accuracy test
//   check-diagnostics FILE [N] consistency of generate_qs_table --diagnostics
// Exit status 0 if the check passes, 1 if not, 2 on a usage error.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "qs/physics.h"

namespace {
std::vector<std::vector<std::string>> read_rows(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read '" + path + "'");
    std::vector<std::vector<std::string>> rows;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ls(line);
        std::vector<std::string> f;
        std::string w;
        while (ls >> w) f.push_back(w);
        if (!f.empty()) rows.push_back(f);
    }
    if (rows.empty()) throw std::runtime_error("no data in '" + path + "'");
    return rows;
}

double num(const std::string& s) { return std::strtod(s.c_str(), nullptr); }

int report(const char* what, double worst, double limit) {
    const bool ok = worst <= limit;
    std::printf(
        "%s: max relative deviation %.3e (limit %.1e): %s\n", what, worst,
        limit, ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}

// max |xg / reference - 1| over the corpus rows with Q2 <= q2_max
double xg_deviation(
    const std::vector<std::vector<std::string>>& rows, const qs::Parameters& p,
    std::size_t* nodes = nullptr) {
    double worst = 0.0;
    for (const auto& r : rows) {
        const double x = num(r[0]), q2 = num(r[1]);
        if (q2 > p.q2_max) continue;
        const qs::GluonAtFixedX g(x, p);
        if (nodes) *nodes = std::max(*nodes, g.n_nodes());
        worst = std::max(worst, std::abs(g.at_q2(q2) / num(r.back()) - 1.0));
    }
    return worst;
}
}  // namespace

int main(int argc, char** argv) {
    using namespace qs;
    if (argc < 2) {
        std::fprintf(stderr, "usage: validate_independent MODE [FILE] [N]\n");
        return 2;
    }
    const std::string mode = argv[1];
    const std::string file = argc > 2 ? argv[2] : "";
    try {
        if (mode == "xg-corpus") {
            // cross-platform tolerance; observed 7.8e-15 (Linux x86_64)
            return report(
                "xg vs independent de Hoog inversion (default parameters)",
                xg_deviation(read_rows(file), Parameters {}), 1e-12);
        }
        if (mode == "xg-conventions") {
            double worst = 0.0;
            for (const auto& r : read_rows(file)) {
                Parameters p;
                p.n_flavors = int(num(r[2]));
                p.n_flavors_in_pgg = int(num(r[3]));
                p.alpha_s_at_mz = num(r[4]);
                p.lambda_qcd = num(r[5]);
                const GluonAtFixedX g(num(r[0]), p);
                worst = std::max(
                    worst, std::abs(g.at_q2(num(r[1])) / num(r[6]) - 1.0));
            }
            return report(
                "xg vs independent inversion, one convention changed at a "
                "time",
                worst, 1e-12);
        }
        if (mode == "corners") {
            // every corner of the validated numerical ranges
            const auto rows = read_rows(file);
            const int orders[] = {16, 64};
            const double segments[] = {0.25, 1.0},
                         truncations[] = {1e-25, 1e-15}, angles[] = {0.6, 0.8},
                         q2maxes[] = {1e8, 1e10};
            double worst = 0.0;
            std::size_t max_nodes = 0;
            const auto start = std::chrono::steady_clock::now();
            for (int o : orders)
                for (double s : segments)
                    for (double tr : truncations)
                        for (double a : angles)
                            for (double qm : q2maxes) {
                                Parameters p;
                                p.quadrature_order = o;
                                p.segment_scale = s;
                                p.truncation = tr;
                                p.contour_angle_over_pi = a;
                                p.q2_max = qm;
                                const double d =
                                    xg_deviation(rows, p, &max_nodes);
                                std::printf(
                                    "  order %2d segment_scale %4.2f "
                                    "truncation "
                                    "%.0e angle %.2f q2_max %.0e: %.3e\n",
                                    o, s, tr, a, qm, d);
                                worst = std::max(worst, d);
                            }
            std::printf(
                "largest contour: %zu nodes; %.1f s for 32 combinations\n",
                max_nodes,
                std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - start)
                    .count());
            return report(
                "xg vs independent inversion at all 32 corners of the "
                "validated numerical ranges",
                worst, 1e-12);
        }
        if (mode == "roots") {
            const auto rows = read_rows(file);
            const Parameters p;
            const auto t_grid = thickness_grid(p);
            const auto y_grid = rapidity_grid(p);
            if (rows.size() != t_grid.size() * y_grid.size())
                throw std::runtime_error("roots corpus: wrong number of rows");
            double worst = 0.0;
            for (std::size_t j = 0; j < y_grid.size(); ++j) {  // y outer
                const GluonAtFixedX g(p.x0 * std::exp(-y_grid[j]), p);
                for (std::size_t i = 0; i < t_grid.size(); ++i) {
                    const double v = stored_qs2(
                        fundamental_qs2(t_grid[i], g).qs2_fundamental, p);
                    worst = std::max(
                        worst,
                        std::abs(
                            v / num(rows[j * t_grid.size() + i][0]) - 1.0));
                }
            }
            // cross-platform tolerance; observed 1.5e-14 (Linux x86_64)
            return report(
                "stored Q_s^2 vs independent roots, full 240 x 44 grid", worst,
                1e-12);
        }
        if (mode == "sensitivity") {
            // Physics-prescription sensitivity, documented in the README and
            // independently measured by the audit (-7.68686%, +0.824458%,
            // median |.| 2.12801%). Not an accuracy test.
            const Table a = generate_table(Parameters {});
            const Table b = generate_table(preset("rezaeian2013"));
            std::vector<double> d(a.qs2.size());
            for (std::size_t k = 0; k < d.size(); ++k)
                d[k] = b.qs2[k] / a.qs2[k] - 1.0;
            std::vector<double> m(d.size());
            std::transform(d.begin(), d.end(), m.begin(), [](double v) {
                return std::abs(v);
            });
            std::nth_element(m.begin(), m.begin() + m.size() / 2, m.end());
            const double lo = *std::min_element(d.begin(), d.end()),
                         hi = *std::max_element(d.begin(), d.end()),
                         med = m[m.size() / 2];
            std::printf(
                "rezaeian2013 vs default: min %.5f%%, max %+.5f%%, median "
                "|.| %.5f%%\n",
                100 * lo, 100 * hi, 100 * med);
            const bool ok = std::abs(lo + 0.0768686) < 1e-6
                            && std::abs(hi - 0.00824458) < 1e-6
                            && std::abs(med - 0.0212801) < 1e-5;
            std::printf(
                "matches the documented sensitivity (audit values): %s\n",
                ok ? "PASS" : "FAIL");
            return ok ? 0 : 1;
        }
        if (mode == "check-diagnostics") {
            std::ifstream in(file);
            std::string header, line;
            if (!in || !std::getline(in, header)
                || header.rfind("y,T,x,qs2_stored,qs2_fundamental,r_s,mu2,", 0)
                       != 0)
                throw std::runtime_error("missing or wrong diagnostics header");
            const Parameters p;
            double worst = 0.0;
            int n = 0;
            while (std::getline(in, line)) {
                std::vector<double> v;
                std::stringstream ls(line);
                std::string f;
                while (std::getline(ls, f, ',')) v.push_back(num(f));
                if (v.size() != 13)
                    throw std::runtime_error("bad diagnostics row");
                ++n;
                // stored = 9/4 fundamental; Q_sF^2 r_s^2 = 2; mu^2 = mu0^2 +
                // 4/r_s^2; small residual; self-check within its tolerance
                worst = std::max(
                    {worst, std::abs(v[3] / (2.25 * v[4]) - 1.0),
                     std::abs(v[4] * v[5] * v[5] / 2.0 - 1.0),
                     std::abs(
                         v[6] / (p.mu0_squared + 4.0 / (v[5] * v[5])) - 1.0),
                     std::abs(v[8]) * 1e-4,  // residual of ln(exponent)
                     v[10] * 1e-4});
            }
            std::printf("diagnostics rows: %d\n", n);
            if (n == 0) throw std::runtime_error("no diagnostics rows");
            if (argc > 3 && (argc != 4 || std::to_string(n) != argv[3]))
                throw std::runtime_error("unexpected diagnostics row count");
            return report("diagnostics are self-consistent", worst, 1e-13);
        }
        std::fprintf(stderr, "unknown mode '%s'\n", mode.c_str());
        return 2;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
