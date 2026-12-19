// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

// Generates the IP-Glasma saturation-scale table: lines "y T Q_s^2 " with T
// outer and y inner, as read by IP-Glasma. With --output FILE, the complete
// parameter set is written next to it as FILE.params (readable by --config).
#include <chrono>
#include <cstdio>
#include <exception>
#include <string>
#include <utility>
#include <vector>

#include "cli.h"
#include "qs/physics.h"

namespace {
void usage(FILE* to) {
    std::fprintf(
        to,
        "usage: generate_qs_table [options]\n"
        "%s"
        "  --n-thickness N     shortcut for --set n_thickness=N (240 default; "
        "200 = 2019 table)\n"
        "  --output FILE       write the table to FILE and parameters to "
        "FILE.params\n"
        "                      (default: table to standard output, no "
        "parameter file)\n"
        "  --force             replace FILE and FILE.params if they exist\n"
        "  --no-params-file    do not write FILE.params\n"
        "  --diagnostics FILE  also write per-entry diagnostics (CSV, 17 "
        "digits)\n"
        "  --print-params      print the effective parameters and exit\n"
        "  --help              show this help\n"
        "exit status: 0 success, 1 runtime error, 2 usage or parameter error\n",
        qs::cli::kParameterHelp);
}
}  // namespace

int main(int argc, char** argv) {
    using qs::cli::UsageError;
    qs::Parameters p;
    std::string output, diagnostics;
    bool force = false, params_file = true, print_params = false;
    std::string provenance = qs::cli::kDefaultProvenance;
    try {
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            if (qs::cli::parse_parameter_option(argc, argv, i, p, &provenance))
                continue;
            if (a == "--n-thickness" && i + 1 < argc) {
                try {
                    qs::set_parameter(p, "n_thickness", argv[i + 1]);
                    provenance +=
                        std::string(", then --n-thickness ") + argv[++i];
                } catch (const std::invalid_argument& e) {
                    throw UsageError(e.what());
                }
            } else if (a == "--output" && i + 1 < argc) {
                output = argv[++i];
            } else if (a == "--diagnostics" && i + 1 < argc) {
                diagnostics = argv[++i];
            } else if (a == "--force") {
                force = true;
            } else if (a == "--no-params-file") {
                params_file = false;
            } else if (a == "--print-params") {
                print_params = true;
            } else if (a == "--help") {
                usage(stdout);
                return 0;
            } else {
                throw UsageError("unknown or incomplete option '" + a + "'");
            }
        }
        try {
            qs::validate(p);
        } catch (const std::invalid_argument& e) {
            throw UsageError(e.what());
        }
    } catch (const UsageError& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        usage(stderr);
        return 2;
    }

    try {
        if (print_params) {
            qs::cli::write_stdout(
                "# " + provenance + "\n" + qs::describe(p) + qs::to_config(p));
            return 0;
        }
        const std::string params_path = (!output.empty() && params_file)
                                            ? output + ".params"
                                            : std::string();
        const std::vector<std::string> destinations = {
            output, params_path, diagnostics};
        for (std::size_t i = 0; i < destinations.size(); ++i)
            for (std::size_t j = i + 1; j < destinations.size(); ++j)
                if (!destinations[i].empty() && !destinations[j].empty()
                    && qs::cli::same_destination(
                        destinations[i], destinations[j]))
                    throw std::runtime_error(
                        "--output, its .params file and --diagnostics must be "
                        "different files");
        if (!output.empty()
            || !diagnostics.empty()) {  // fail before the computation
            for (const std::string& path : {output, params_path, diagnostics}) {
                if (path.empty()) continue;
                if (qs::cli::is_directory(path))
                    throw std::runtime_error("'" + path + "' is a directory");
                if (!force && qs::cli::path_exists(path))
                    throw std::runtime_error(
                        "'" + path
                        + "' exists; refusing to overwrite it (use --force)");
            }
        }

        const auto start = std::chrono::steady_clock::now();
        const qs::Table t = qs::generate_table(p);
        const double secs = std::chrono::duration<double>(
                                std::chrono::steady_clock::now() - start)
                                .count();

        std::string text;
        text.reserve(t.qs2.size() * 28);
        char line[96];
        for (std::size_t i = 0; i < t.thickness.size(); ++i)
            for (std::size_t j = 0; j < t.y.size(); ++j) {
                std::snprintf(
                    line, sizeof line, "%g %g %g \n", t.y[j], t.thickness[i],
                    t.qs2[i * t.y.size() + j]);
                text += line;
            }

        char summary[400];  // reproducible: no timing, so FILE.params is
                            // deterministic
        std::snprintf(
            summary, sizeof summary,
            "%zu x %zu entries; mu^2 at the roots in [%.4g, %.4g] GeV^2 "
            "(domain [%.4g, %.4g]); "
            "max inversion condition %.3g (limit %.3g); %.1f root iterations "
            "on average",
            t.thickness.size(), t.y.size(), t.mu2_min, t.mu2_max, p.mu0_squared,
            p.q2_max, t.max_condition, p.max_condition, t.mean_iterations);

        if (output.empty()) {
            if (!diagnostics.empty())
                qs::cli::write_file_atomically(
                    diagnostics, qs::diagnostics_csv(t), force);
            qs::cli::write_stdout(text);
        } else {
            // Both files are staged completely before either is moved into
            // place, and a failure keeps the previous pair (see write_files).
            std::vector<std::pair<std::string, std::string>> files;
            if (params_file)
                files.emplace_back(
                    params_path, "# parameters of " + output
                                     + ", generate_qs_table " + qs::kVersion
                                     + "\n# " + provenance + "\n"
                                     + qs::describe(p) + "# " + summary + "\n"
                                     + qs::to_config(p));
            if (!diagnostics.empty())
                files.emplace_back(diagnostics, qs::diagnostics_csv(t));
            files.emplace_back(output, text);
            qs::cli::write_files(files, force);
        }
        std::fprintf(stderr, "generated %s in %.2f s\n", summary, secs);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
    return 0;
}
