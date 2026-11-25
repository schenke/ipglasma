// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

// IP-Sat saturation scale and the (T, y) table.
//
// References: Kowalski & Teaney, PRD 68 (2003) 114005; Kowalski, Motyka &
// Watt, PRD 74 (2006) 074016; Rezaeian, Siddikov, Van de Klundert &
// Venugopalan, PRD 87 (2013) 034002.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "qs/gluon.h"
#include "qs/numerics.h"
#include "qs/parameters.h"

namespace qs {

struct SaturationResult {
    double qs2_fundamental;  // Q_sF^2 = qs2_times_rs2 / r_s^2, GeV^2
    double r_s;              // GeV^-1
    double mu2;              // mu^2(r_s), GeV^2
    int iterations;
    double residual;  // ln[exponent(r_s)] - ln(saturation_exponent)
};

// Smallest dipole size allowed by the evolution domain: mu^2(r_min) = q2_max.
inline double minimum_dipole_size(const Parameters& p) {
    return std::sqrt(p.scale_coefficient / (p.q2_max - p.mu0_squared));
}

// Relative round-off allowed when mu^2 is evaluated at the end point r_min of
// the root bracket, where mu^2 = q2_max up to rounding. Outside this band an
// evaluation is an error, never a silent clamp.
inline constexpr double kDomainRoundoff = 1e-12;

// ln[pi^2 r^2 alpha_s(mu^2) xg(x, mu^2) T / (2 N_c)] at u = ln r, with
// mu^2 = mu0^2 + C / r^2. Throws if mu^2 lies outside [mu0^2, q2_max] by
// more than kDomainRoundoff; alpha_s and xg are evaluated at the same scale.
inline double log_exponent(
    double u, double thickness, const GluonAtFixedX& gluon) {
    const Parameters& p = gluon.parameters();
    const double r = std::exp(u),
                 mu2 = p.mu0_squared + p.scale_coefficient / (r * r);
    if (!(mu2 <= p.q2_max * (1.0 + kDomainRoundoff)))
        throw std::domain_error(
            "dipole size r = " + std::to_string(r)
            + " GeV^-1 gives mu^2 above q2_max (outside the evolution domain)");
    const double q2 = std::min(mu2, p.q2_max);
    const double xg = gluon.at_q2(q2);
    if (!(xg > 0.0))
        throw std::runtime_error("fundamental_qs2: non-positive xg");
    return std::log(
        kPi * kPi * r * r * alpha_s(q2, p) * xg * thickness
        / (2.0 * p.n_colors));
}

// Solves S_F(r_s) = exp(-saturation_exponent), where
// S_F(r) = exp[-pi^2 r^2 alpha_s(mu^2) xg(x, mu^2) T / (2 N_c)] and mu^2 =
// mu0^2 + C / r^2, in ln r on [minimum_dipole_size, r_max]. T in GeV^2.
// The bracket is checked here as well as in validate(), because the function
// can be called without the generator (independent audit 2026-11-25, R01);
// the returned root is checked to lie in the bracket.
inline SaturationResult fundamental_qs2(
    double thickness, const GluonAtFixedX& gluon) {
    const Parameters& p = gluon.parameters();
    if (!(thickness > 0.0) || !std::isfinite(thickness))
        throw std::domain_error(
            "fundamental_qs2: thickness must be positive and finite");
    const double u_lo = std::log(minimum_dipole_size(p)),
                 u_hi = std::log(p.r_max);
    if (!(u_lo < u_hi))
        throw std::domain_error(
            "fundamental_qs2: r_max is not above r_min (reversed or empty "
            "radius bracket)");
    auto f = [&](double u) {
        return log_exponent(u, thickness, gluon)
               - std::log(p.saturation_exponent);
    };
    int iters = 0;
    double u;
    try {
        u = bisect_root(f, u_lo, u_hi, p.root_tolerance, 200, &iters);
    } catch (const std::runtime_error& e) {
        throw std::runtime_error(std::string(e.what()) +
                             " (r_s outside the evolution domain; raise q2_max or r_max if intended)");
    }
    if (!(u >= u_lo && u <= u_hi))
        throw std::runtime_error(
            "fundamental_qs2: root outside the radius bracket");
    const double r = std::exp(u);
    return {
        p.qs2_times_rs2 / (r * r), r,
        p.mu0_squared + p.scale_coefficient / (r * r), iters, f(u)};
}

// Q_s^2 as stored in the table: casimir_factor * Q_sF^2 (default 9/4 =
// C_A/C_F).
inline double stored_qs2(double qs2_fundamental, const Parameters& p) {
    return casimir_factor_value(p) * qs2_fundamental;
}

// Human-readable notes on the effective settings, as '#' comment lines:
// which coupling parameters are active, the effective alpha_s(M_Z), and the
// Casimir factor applied.
inline std::string describe(const Parameters& p) {
    char buf[600];
    std::string out;
    if (p.lambda_qcd > 0.0) {
        std::snprintf(
            buf, sizeof buf,
            "# coupling: one loop from Lambda_QCD = %g GeV with N_f = %d "
            "(alpha_s_at_mz is inactive); effective alpha_s(M_Z = %g GeV) = "
            "%.5f\n",
            p.lambda_qcd, p.n_flavors, p.mz, alpha_s(p.mz * p.mz, p));
    } else {
        std::snprintf(
            buf, sizeof buf,
            "# coupling: one loop from alpha_s(M_Z = %g GeV) = %g with N_f = "
            "%d "
            "(lambda_qcd = 0: inactive)\n",
            p.mz, p.alpha_s_at_mz, p.n_flavors);
    }
    out += buf;
    std::snprintf(
        buf, sizeof buf,
        "# P_gg delta(1-z) term with N_f = %d; stored Q_s^2 = %g x Q_sF^2 "
        "(%s)\n",
        p.n_flavors_in_pgg, casimir_factor_value(p),
        p.casimir_factor == 0.0 ? "auto: C_A/C_F" : "set explicitly");
    out += buf;
    return out;
}

// Grids exactly as the historical generator computes them: T by cumulative
// multiplication, y = dy * j.
inline std::vector<double> thickness_grid(const Parameters& p) {
    const double ratio = std::exp(std::log(10.0) / p.thickness_per_decade);
    std::vector<double> t(p.n_thickness);
    double v = p.thickness_min;
    for (int i = 0; i < p.n_thickness; ++i, v *= ratio) t[i] = v;
    return t;
}
inline std::vector<double> rapidity_grid(const Parameters& p) {
    std::vector<double> y(p.n_rapidity);
    for (int j = 0; j < p.n_rapidity; ++j) y[j] = p.dy * j;
    return y;
}

// Full-precision diagnostics of one table entry (generate_qs_table
// --diagnostics).
struct EntryDiagnostics {
    double r_s, mu2, residual, condition;
    int iterations;
};
// Diagnostics of the contour of one rapidity (one x).
struct ContourDiagnostics {
    double x, intercept, initial_condition_error;
    std::size_t nodes;
};

struct Table {
    std::vector<double> y, thickness;  // grids
    std::vector<double> qs2;  // [i * n_rapidity + j]: T_i outer, y_j inner
    std::vector<double> qs2_fundamental;      // same layout, Q_sF^2
    std::vector<EntryDiagnostics> entry;      // same layout
    std::vector<ContourDiagnostics> contour;  // [j]
    double mu2_min = 0, mu2_max = 0;  // range of mu^2(r_s) over the table
    double max_condition = 0;  // largest inversion condition number at a root
    double mean_iterations = 0;
};

inline Table generate_table(const Parameters& p) {
    validate(p);
    Table t;
    t.y = rapidity_grid(p);
    t.thickness = thickness_grid(p);
    t.qs2.assign(t.y.size() * t.thickness.size(), 0.0);
    t.qs2_fundamental.assign(t.qs2.size(), 0.0);
    t.entry.assign(t.qs2.size(), EntryDiagnostics {});
    t.mu2_min = 1e300;
    long iterations = 0;
    for (std::size_t j = 0; j < t.y.size(); ++j) {
        const double x = p.x0 * std::exp(-t.y[j]);
        const GluonAtFixedX gluon(x, p);
        t.contour.push_back(
            {x, gluon.intercept(), gluon.initial_condition_error(),
             gluon.n_nodes()});
        for (std::size_t i = 0; i < t.thickness.size(); ++i) {
            SaturationResult r {};
            try {
                r = fundamental_qs2(t.thickness[i], gluon);
            } catch (const std::exception& e) {
                throw std::runtime_error(
                    std::string(e.what())
                    + " at T = " + std::to_string(t.thickness[i])
                    + " GeV^2, y = " + std::to_string(t.y[j]));
            }
            const std::size_t k = i * t.y.size() + j;
            iterations += r.iterations;
            t.qs2[k] = stored_qs2(r.qs2_fundamental, p);
            t.qs2_fundamental[k] = r.qs2_fundamental;
            const double cond = gluon.condition(evolution_variable(r.mu2, p));
            t.entry[k] = {r.r_s, r.mu2, r.residual, cond, r.iterations};
            t.mu2_min = std::min(t.mu2_min, r.mu2);
            t.mu2_max = std::max(t.mu2_max, r.mu2);
            t.max_condition = std::max(t.max_condition, cond);
        }
    }
    t.mean_iterations = double(iterations) / double(t.qs2.size());
    return t;
}

// The diagnostics of a table as CSV, every number with 17 significant
// digits (independent audit 2026-11-25, O01/C1). Rows in table order.
inline std::string diagnostics_csv(const Table& t) {
    std::string out =
        "y,T,x,qs2_stored,qs2_fundamental,r_s,mu2,root_iterations,"
        "root_residual,inversion_condition,initial_condition_error,"
        "contour_intercept,contour_nodes\n";
    char line[512];
    for (std::size_t i = 0; i < t.thickness.size(); ++i)
        for (std::size_t j = 0; j < t.y.size(); ++j) {
            const std::size_t k = i * t.y.size() + j;
            const EntryDiagnostics& e = t.entry[k];
            const ContourDiagnostics& c = t.contour[j];
            std::snprintf(
                line, sizeof line,
                "%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%.17g,%.17g,"
                "%.17g,%.17g,%zu\n",
                t.y[j], t.thickness[i], c.x, t.qs2[k], t.qs2_fundamental[k],
                e.r_s, e.mu2, e.iterations, e.residual, e.condition,
                c.initial_condition_error, c.intercept, c.nodes);
            out += line;
        }
    return out;
}

}  // namespace qs
