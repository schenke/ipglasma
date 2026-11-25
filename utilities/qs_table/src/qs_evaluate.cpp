// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

// Evaluates single points with the same parameters as the table generator:
//   qs_evaluate [options] xg X Q2     ->  xg(x, Q^2)
//   qs_evaluate [options] qs T Y      ->  stored Q_s^2, Q_sF^2, r_s, mu^2(r_s)
// --diagnostics adds the numerical diagnostics (root iterations and residual,
// inversion condition, initial-condition self-check, contour) with 17 digits.
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>
#include <vector>

#include "cli.h"
#include "qs/physics.h"

namespace {
double number(const std::string& s) {
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0')
        throw qs::cli::UsageError("bad number '" + s + "'");
    return v;
}
}  // namespace

int main(int argc, char** argv) {
    qs::Parameters p;
    std::vector<std::string> args;
    bool diagnostics = false;
    try {
        for (int i = 1; i < argc; ++i)
            if (std::string(argv[i]) == "--diagnostics")
                diagnostics = true;
            else if (!qs::cli::parse_parameter_option(argc, argv, i, p))
                args.push_back(argv[i]);
        if (args.size() != 3 || (args[0] != "xg" && args[0] != "qs"))
            throw qs::cli::UsageError("expected 'xg X Q2' or 'qs T Y'");
        qs::validate(p);
    } catch (const std::invalid_argument& e) {
        std::fprintf(
            stderr,
            "error: %s\nusage: qs_evaluate [options] [--diagnostics] xg X Q2 "
            "| qs T Y\n%s",
            e.what(), qs::cli::kParameterHelp);
        return 2;
    }
    try {
        const double a = number(args[1]), b = number(args[2]);
        auto contour = [](const qs::GluonAtFixedX& g) {
            std::printf(
                "initial_condition_error %.17g\ncontour_intercept "
                "%.17g\ncontour_nodes %zu\n",
                g.initial_condition_error(), g.intercept(), g.n_nodes());
        };
        if (args[0] == "xg") {
            const qs::GluonAtFixedX g(a, p);
            std::printf("%.17g\n", g.at_q2(b));
            if (diagnostics) {
                std::printf(
                    "inversion_condition %.17g\n",
                    g.condition(qs::evolution_variable(b, p)));
                contour(g);
            }
        } else {
            const qs::GluonAtFixedX g(p.x0 * std::exp(-b), p);
            const auto r = qs::fundamental_qs2(a, g);
            std::printf(
                "qs2 %.17g\nqs2_fundamental %.17g\nr_s %.17g\nmu2 %.17g\n",
                qs::stored_qs2(r.qs2_fundamental, p), r.qs2_fundamental, r.r_s,
                r.mu2);
            if (diagnostics) {
                std::printf(
                    "root_iterations %d\nroot_residual %.17g\n"
                    "inversion_condition %.17g\n",
                    r.iterations, r.residual,
                    g.condition(qs::evolution_variable(r.mu2, p)));
                contour(g);
            }
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
    return 0;
}
