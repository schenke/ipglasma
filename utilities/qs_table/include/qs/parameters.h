// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

// All inputs of the saturation-scale table: physics, grid and numerics.
// Every field has a key; a configuration is a list of "key value" lines.
#pragma once
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace qs {

struct Parameters {
    // Initial gluon xg(x, mu0^2) = A_g x^{-lambda_g} (1-x)^{large_x_power}.
    double A_g = 2.308;
    double lambda_g = 0.058;
    double large_x_power = 5.6;
    double mu0_squared = 1.51;  // GeV^2

    // One-loop coupling. If lambda_qcd > 0 it defines alpha_s = 1/(b0
    // ln(Q^2/Lambda^2)); otherwise alpha_s is anchored to alpha_s_at_mz at the
    // scale mz.
    double alpha_s_at_mz = 0.113;
    double mz = 91.18;         // GeV
    double lambda_qcd = 0.0;   // GeV; 0 = use alpha_s_at_mz
    int n_flavors = 3;         // in the beta function
    int n_flavors_in_pgg = 3;  // in the delta(1-z) term of P_gg
    int n_colors = 3;

    // Dipole: S(r) = exp[-pi^2 r^2 alpha_s(mu^2) xg(x, mu^2) T / (2 N_c)],
    // mu^2 = mu0^2 + scale_coefficient / r^2. Saturation: S(r_s) =
    // exp(-saturation_exponent), Q_sF^2 = qs2_times_rs2 / r_s^2. Stored:
    // casimir_factor * Q_sF^2.
    double scale_coefficient = 4.0;
    double saturation_exponent = 0.5;
    double qs2_times_rs2 = 2.0;
    // 0 ("auto") = C_A / C_F = 2 N_c^2 / (N_c^2 - 1), i.e. 9/4 for N_c = 3;
    // 1 stores the fundamental scale.
    double casimir_factor = 0.0;

    // Grid: T_i = thickness_min * ratio^i (cumulative product), ratio =
    // 10^(1/thickness_per_decade), computed as exp(ln 10 /
    // thickness_per_decade); y_j = dy * j, x = x0 exp(-y).
    int n_thickness = 240;
    double thickness_min = 1e-4;  // GeV^2
    double thickness_per_decade = 40.0;
    int n_rapidity = 44;
    double dy = 0.25;
    double x0 = 0.01;

    // Numerics. The evolution is valid for mu0^2 <= Q^2 <= q2_max; the root
    // search for r_s is restricted accordingly.
    double q2_max = 1e8;            // GeV^2
    double r_max = 1e4;             // GeV^-1
    double root_tolerance = 1e-14;  // absolute, in ln r
    int quadrature_order = 24;
    double segment_scale = 1.0;
    double contour_angle_over_pi = 0.75;
    double truncation = 1e-17;
    double max_condition =
        1e6;  // max sum|terms| / |sum| accepted in the Mellin inversion
};

namespace detail {
struct Field {
    const char* key;
    std::function<std::string(const Parameters&)> get;
    std::function<void(Parameters&, const std::string&)> set;
};

inline double parse_double(const std::string& key, const std::string& s) {
    const char* begin = s.c_str();
    char* end = nullptr;
    errno = 0;
    const double v = std::strtod(begin, &end);
    if (end == begin || *end != '\0' || errno == ERANGE || !std::isfinite(v))
        throw std::invalid_argument(
            "bad number for '" + key + "': '" + s + "'");
    return v;
}

inline int parse_int(const std::string& key, const std::string& s) {
    const char* begin = s.c_str();
    char* end = nullptr;
    errno = 0;
    const long v = std::strtol(begin, &end, 10);
    if (end == begin || *end != '\0' || errno == ERANGE || v < -1000000000L
        || v > 1000000000L)
        throw std::invalid_argument(
            "bad integer for '" + key + "': '" + s + "'");
    return static_cast<int>(v);
}

// Shortest "%.Ng" text that reads back as exactly the same double.
inline std::string format_double(double v) {
    char buf[40];
    for (int digits = 6; digits <= 17; ++digits) {
        std::snprintf(buf, sizeof buf, "%.*g", digits, v);
        if (std::strtod(buf, nullptr) == v) break;
    }
    return buf;
}

#define QS_DOUBLE_FIELD(name)                                             \
    Field {                                                               \
        #name, [](const Parameters& p) { return format_double(p.name); }, \
            [](Parameters& p, const std::string& s) {                     \
                p.name = parse_double(#name, s);                          \
            }                                                             \
    }
#define QS_INT_FIELD(name)                                                 \
    Field {                                                                \
        #name, [](const Parameters& p) { return std::to_string(p.name); }, \
            [](Parameters& p, const std::string& s) {                      \
                p.name = parse_int(#name, s);                              \
            }                                                              \
    }

inline const std::vector<Field>& fields() {
    static const std::vector<Field> f = {
        QS_DOUBLE_FIELD(A_g),
        QS_DOUBLE_FIELD(lambda_g),
        QS_DOUBLE_FIELD(large_x_power),
        QS_DOUBLE_FIELD(mu0_squared),
        QS_DOUBLE_FIELD(alpha_s_at_mz),
        QS_DOUBLE_FIELD(mz),
        QS_DOUBLE_FIELD(lambda_qcd),
        QS_INT_FIELD(n_flavors),
        QS_INT_FIELD(n_flavors_in_pgg),
        QS_INT_FIELD(n_colors),
        QS_DOUBLE_FIELD(scale_coefficient),
        QS_DOUBLE_FIELD(saturation_exponent),
        QS_DOUBLE_FIELD(qs2_times_rs2),
        Field {
            "casimir_factor",
            [](const Parameters& p) {
                return p.casimir_factor == 0.0
                           ? std::string("auto")
                           : format_double(p.casimir_factor);
            },
            [](Parameters& p, const std::string& s) {
                p.casimir_factor =
                    s == "auto" ? 0.0 : parse_double("casimir_factor", s);
            }},
        QS_INT_FIELD(n_thickness),
        QS_DOUBLE_FIELD(thickness_min),
        QS_DOUBLE_FIELD(thickness_per_decade),
        QS_INT_FIELD(n_rapidity),
        QS_DOUBLE_FIELD(dy),
        QS_DOUBLE_FIELD(x0),
        QS_DOUBLE_FIELD(q2_max),
        QS_DOUBLE_FIELD(r_max),
        QS_DOUBLE_FIELD(root_tolerance),
        QS_INT_FIELD(quadrature_order),
        QS_DOUBLE_FIELD(segment_scale),
        QS_DOUBLE_FIELD(contour_angle_over_pi),
        QS_DOUBLE_FIELD(truncation),
        QS_DOUBLE_FIELD(max_condition),
    };
    return f;
}
#undef QS_DOUBLE_FIELD
#undef QS_INT_FIELD
}  // namespace detail

// Set one parameter from its key; throws std::invalid_argument for an
// unknown key or a malformed value.
inline void set_parameter(
    Parameters& p, const std::string& key, const std::string& value) {
    for (const auto& f : detail::fields())
        if (key == f.key) {
            f.set(p, value);
            return;
        }
    throw std::invalid_argument("unknown parameter '" + key + "'");
}

// Named starting points. "ipglasma" reproduces the distributed IP-Glasma
// table; "rezaeian2013" uses the coupling of Rezaeian et al., PRD 87 (2013)
// 034002 (N_f = 4, Lambda_QCD = 0.156 GeV) with the same fit parameters.
inline Parameters preset(const std::string& name) {
    Parameters p;
    if (name == "ipglasma") return p;
    if (name == "rezaeian2013") {
        p.n_flavors = 4;
        p.n_flavors_in_pgg = 4;
        p.lambda_qcd = 0.156;
        return p;
    }
    throw std::invalid_argument(
        "unknown preset '" + name + "' (known: ipglasma, rezaeian2013)");
}

// What a configuration file set: how many keys, and the provenance line a
// generated FILE.params records ("# preset ...").
struct ConfigInfo {
    int keys_set = 0;
    std::string recorded_provenance;
};

inline int number_of_parameters() { return int(detail::fields().size()); }

// Reads "key value" lines; '#' starts a comment.
inline void read_config(
    Parameters& p, std::istream& in, const std::string& source,
    ConfigInfo* info = nullptr) {
    std::string line;
    int number = 0;
    while (std::getline(in, line)) {
        ++number;
        if (info && info->recorded_provenance.empty()
            && line.rfind("# preset ", 0) == 0)
            info->recorded_provenance = line.substr(2);
        if (const auto hash = line.find('#'); hash != std::string::npos)
            line.erase(hash);
        std::istringstream ls(line);
        std::string key, value, extra;
        if (!(ls >> key)) continue;
        if (!(ls >> value) || (ls >> extra))
            throw std::invalid_argument(
                source + ":" + std::to_string(number)
                + ": expected 'key value'");
        try {
            set_parameter(p, key, value);
        } catch (const std::invalid_argument& e) {
            throw std::invalid_argument(
                source + ":" + std::to_string(number) + ": " + e.what());
        }
        if (info) ++info->keys_set;
    }
}

inline void read_config_file(
    Parameters& p, const std::string& path, ConfigInfo* info = nullptr) {
    std::ifstream in(path);
    if (!in)
        throw std::invalid_argument(
            "cannot read configuration file '" + path + "'");
    read_config(p, in, path, info);
}

// All parameters as "key value" lines, readable again by read_config.
inline std::string to_config(const Parameters& p) {
    std::string out;
    for (const auto& f : detail::fields())
        out += std::string(f.key) + " " + f.get(p) + "\n";
    return out;
}

// Returns a description of every inconsistent setting (empty if valid).
inline std::vector<std::string> validation_errors(const Parameters& p) {
    std::vector<std::string> e;
    auto need = [&e](bool ok, const char* what) {
        if (!ok) e.emplace_back(what);
    };
    need(p.A_g > 0, "A_g must be > 0");
    need(p.lambda_g >= 0 && p.lambda_g < 1, "lambda_g must be in [0, 1)");
    need(p.large_x_power > -1, "large_x_power must be > -1");
    need(p.mu0_squared > 0, "mu0_squared must be > 0");
    need(p.n_colors >= 2 && p.n_colors <= 10, "n_colors must be in [2, 10]");
    need(
        p.n_flavors >= 0 && p.n_flavors <= 6
            && 11LL * p.n_colors - 2LL * p.n_flavors > 0,
        "n_flavors must be in [0, 6] and keep b0 > 0");
    need(
        p.n_flavors_in_pgg >= 0 && p.n_flavors_in_pgg <= 6,
        "n_flavors_in_pgg must be in [0, 6]");
    need(p.lambda_qcd >= 0, "lambda_qcd must be >= 0");
    // mz is always used: as the anchor of alpha_s, or (Lambda mode) as the
    // scale at which the effective alpha_s(M_Z) is reported.
    need(p.mz > 0, "mz must be > 0");
    need(
        p.lambda_qcd > 0 || p.alpha_s_at_mz > 0,
        "alpha_s_at_mz must be > 0 (unless lambda_qcd is set)");
    need(
        p.lambda_qcd == 0 || p.mz > p.lambda_qcd,
        "mz must be above lambda_qcd");
    need(
        p.lambda_qcd == 0 || p.lambda_qcd * p.lambda_qcd < p.mu0_squared,
        "Lambda_QCD^2 must be below mu0_squared");
    need(p.scale_coefficient > 0, "scale_coefficient must be > 0");
    need(p.saturation_exponent > 0, "saturation_exponent must be > 0");
    need(p.qs2_times_rs2 > 0, "qs2_times_rs2 must be > 0");
    need(p.casimir_factor >= 0, "casimir_factor must be > 0 (or 0 = auto)");
    need(
        p.n_thickness >= 1 && p.n_thickness <= 100000,
        "n_thickness must be in [1, 100000]");
    need(p.thickness_min > 0, "thickness_min must be > 0");
    need(p.thickness_per_decade > 0, "thickness_per_decade must be > 0");
    need(
        p.n_rapidity >= 1 && p.n_rapidity <= 100000,
        "n_rapidity must be in [1, 100000]");
    need(p.dy >= 0, "dy must be >= 0");
    need(p.x0 > 0 && p.x0 <= 0.5, "x0 must be in (0, 0.5]");
    // Checked before anything is allocated (64-bit products).
    need(
        1LL * p.n_thickness * p.n_rapidity <= 10000000LL,
        "n_thickness * n_rapidity must be <= 10^7 entries");
    if (p.thickness_min > 0 && p.thickness_per_decade > 0
        && p.n_thickness >= 1) {
        const double log10_t_max =
            std::log10(p.thickness_min)
            + (p.n_thickness - 1) / p.thickness_per_decade;
        need(
            p.thickness_min >= 1e-12 && log10_t_max <= 8.0,
            "thickness grid must lie in [1e-12, 1e8] GeV^2");
    }
    if (p.x0 > 0 && p.dy >= 0 && p.n_rapidity >= 1) {
        const double ln_x_min = std::log(p.x0) - p.dy * (p.n_rapidity - 1);
        need(
            ln_x_min >= std::log(1e-14),
            "smallest x = x0 exp(-dy (n_rapidity - 1)) must be >= 1e-14");
    }
    need(p.q2_max > p.mu0_squared, "q2_max must be > mu0_squared");
    need(p.r_max > 0, "r_max must be > 0");
    // The root search runs on [r_min, r_max] with mu^2(r_min) = q2_max
    // (saturation.h); a reversed or empty interval would let the solver leave
    // the evolution domain (independent audit 2026-11-25, R01).
    if (p.scale_coefficient > 0 && p.q2_max > p.mu0_squared && p.r_max > 0)
        need(
            p.r_max
                > std::sqrt(p.scale_coefficient / (p.q2_max - p.mu0_squared)),
            "r_max must be above r_min = sqrt(scale_coefficient / (q2_max - "
            "mu0_squared))");
    // Numerical controls: only the ranges that were validated (convergence
    // tests and the corner combinations of the independent corpus test) are
    // accepted (independent audit 2026-11-25, N01/N02). Outside them the
    // safeguards would not be backed by tests.
    need(p.q2_max <= 1e10, "q2_max must be <= 1e10 GeV^2 (validated range)");
    need(
        p.root_tolerance >= 1e-15 && p.root_tolerance <= 1e-10,
        "root_tolerance must be in [1e-15, 1e-10] (validated range)");
    need(
        p.quadrature_order == 16 || p.quadrature_order == 24
            || p.quadrature_order == 32 || p.quadrature_order == 48
            || p.quadrature_order == 64,
        "quadrature_order must be one of 16, 24, 32, 48, 64 (tabulated, "
        "validated)");
    // [0.25, 1]: with segment_scale > 1, quadrature order 16 and angle 0.8
    // the corner validation (tests/validate_independent.cpp) found errors up
    // to 8e-8; the default 1 is the upper end.
    need(
        p.segment_scale >= 0.25 && p.segment_scale <= 1.0,
        "segment_scale must be in [0.25, 1] (validated range)");
    need(
        p.contour_angle_over_pi >= 0.6 && p.contour_angle_over_pi <= 0.8,
        "contour_angle_over_pi must be in [0.6, 0.8] (validated range)");
    need(
        p.truncation >= 1e-25 && p.truncation <= 1e-15,
        "truncation must be in [1e-25, 1e-15] (validated range)");
    need(
        p.max_condition >= 1 && p.max_condition <= 1e6,
        "max_condition must be in [1, 1e6]");
    return e;
}

// Effective Casimir factor: casimir_factor, or C_A / C_F = 2 N_c^2 / (N_c^2 -
// 1) if it is 0 ("auto"); exactly 9/4 for N_c = 3.
inline double casimir_factor_value(const Parameters& p) {
    if (p.casimir_factor > 0.0) return p.casimir_factor;
    const double nc2 = double(p.n_colors) * p.n_colors;
    return 2.0 * nc2 / (nc2 - 1.0);
}

inline void validate(const Parameters& p) {
    const auto e = validation_errors(p);
    if (e.empty()) return;
    std::string msg = "invalid parameters:";
    for (const auto& s : e) msg += "\n  " + s;
    throw std::invalid_argument(msg);
}

}  // namespace qs
