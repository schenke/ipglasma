// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

// Leading-order, gluon-only DGLAP evolution of xg(x, Q^2) in Mellin space.
//
// References: Gribov & Lipatov (1972); Altarelli & Parisi (1977);
// Dokshitzer (1977). Contour inversion as in, e.g., A. Vogt, Comput. Phys.
// Commun. 170 (2005) 65.
//
// With one-loop running and no quark mixing, the moments
// M(N) = int_0^1 dx x^{N-1} xg(x) obey dM/dlnQ^2 = alpha_s/(2 pi) gamma_gg(N+1)
// M, which integrates in closed form:
//   M(N, Q^2) = M(N, mu0^2) exp[gamma_gg(N+1) L],
//   L = ln[alpha_s(mu0^2) / alpha_s(Q^2)] / (2 pi b0).
#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <string>
#include <vector>

#include "qs/numerics.h"
#include "qs/parameters.h"
#include "qs/special.h"

namespace qs {

// b0 = beta0 / (4 pi) with beta0 = (11 C_A - 2 N_f) / 3.
inline double beta0_over_4pi(const Parameters& p) {
    return (11.0 * p.n_colors - 2.0 * p.n_flavors) / (12.0 * kPi);
}

// One-loop coupling: anchored at M_Z, or defined by Lambda_QCD if lambda_qcd >
// 0.
inline double alpha_s(double q2, const Parameters& p) {
    if (!(q2 > 0.0)) throw std::domain_error("alpha_s: Q^2 must be positive");
    if (p.lambda_qcd > 0.0) {
        const double log_ratio = std::log(q2 / (p.lambda_qcd * p.lambda_qcd));
        if (!(log_ratio > 0.0))
            throw std::domain_error("alpha_s: Q^2 at or below Lambda_QCD^2");
        return 1.0 / (beta0_over_4pi(p) * log_ratio);
    }
    const double denom =
        1.0
        + p.alpha_s_at_mz * beta0_over_4pi(p) * std::log(q2 / (p.mz * p.mz));
    if (!(denom > 0.0))
        throw std::domain_error(
            "alpha_s: Q^2 at or below the one-loop Landau pole");
    return p.alpha_s_at_mz / denom;
}

// gamma_gg(N) = int_0^1 dz z^{N-1} P_gg(z) for
// P_gg(z) = 2 C_A [z/(1-z)_+ + (1-z)/z + z(1-z)] + delta(1-z) (11 C_A - 2
// N_f)/6, normalized so that dg/dln Q^2 = alpha_s/(2 pi) P_gg (x) g. S_1(N) =
// psi(N+1) + gamma_E.
inline cplx gamma_gg(cplx n, const Parameters& p) {
    const double ca = p.n_colors;
    const cplx s1 = digamma(n + 1.0) + kEulerGamma;
    const cplx regular =
        1.0 / (n - 1.0) - 1.0 / n + 1.0 / (n + 1.0) - 1.0 / (n + 2.0) - s1;
    return 2.0 * ca * regular + (11.0 * ca - 2.0 * p.n_flavors_in_pgg) / 6.0;
}

// ln M(N, mu0^2) = ln[A_g B(N - lambda_g, large_x_power + 1)].
inline cplx log_initial_moment(cplx n, const Parameters& p) {
    return std::log(p.A_g)
           + log_beta(n - p.lambda_g, cplx(p.large_x_power + 1.0, 0.0));
}

inline double initial_xg(double x, const Parameters& p) {
    if (!(x > 0.0 && x < 1.0))
        throw std::domain_error("initial_xg: x must be in (0,1)");
    return p.A_g * std::pow(x, -p.lambda_g)
           * std::pow(1.0 - x, p.large_x_power);
}

// L(Q^2) for mu0^2 <= Q^2 <= q2_max.
inline double evolution_variable(double q2, const Parameters& p) {
    if (!(q2 >= p.mu0_squared))
        throw std::domain_error(
            "evolution: Q^2 below mu0^2 (no backward evolution)");
    if (!(q2 <= p.q2_max))
        throw std::domain_error(
            "evolution: Q^2 = " + std::to_string(q2)
            + " GeV^2 above q2_max = " + std::to_string(p.q2_max));
    return std::log(alpha_s(p.mu0_squared, p) / alpha_s(q2, p))
           / (2.0 * kPi * beta0_over_4pi(p));
}

// xg(x, Q^2) at fixed x for all mu0^2 <= Q^2 <= q2_max, by inversion along
// N(t) = c + t e^{i phi}:  xg = (1/pi) int_0^inf dt Im[e^{i phi} x^{-N} M(N,
// Q^2)].
//  - c is the real-axis saddle point of the integrand at Q^2 = 20 GeV^2
//    clamped into [mu0^2, q2_max], to the right of the singularities at N =
//    lambda_g and N = 0;
//  - the contour is cut when, for two consecutive segments, the largest
//    integrand magnitude on the segment is below `truncation` times the
//    running maximum, separately for L = 0 and for L = L(q2_max)
//    (independent audit 2026-11-25, N02: one common scale weakened the
//    criterion at small L). This is a stopping heuristic based on sampled
//    nodes; it does not bound the integral of the omitted tail;
//  - after construction, the inversion at L = 0 must reproduce the analytic
//    initial condition to kInitialConditionTolerance (in units of the
//    cancellation scale, see check_initial_condition), otherwise the
//    construction throws. This is a necessary-condition safeguard (it caught
//    the audit's counterexamples of N01), not a certificate of accuracy at
//    L > 0; accuracy on the validated parameter ranges is established
//    empirically by the convergence tests and the independent corpus;
//  - each evaluation checks sum|terms| / |sum| <= max_condition. This bounds
//    only the loss to cancellation in the sum, not the quadrature or the
//    truncation error (audit N01).
inline constexpr double kInitialConditionTolerance = 1e-10;
inline constexpr std::size_t kMaxContourNodes = 250000;

namespace detail {
// Relative deviation of the inverted value at L = 0 from the analytic initial
// condition, measured in units of the cancellation scale: the error is
// divided by max(1, condition), where condition = sum|terms| / |sum| at L = 0
// (near x -> 1, xg -> 0 and only absolute accuracy relative to sum|terms| is
// meaningful). Throws if it exceeds kInitialConditionTolerance; returns the
// plain relative error.
inline double check_initial_condition(
    double inverted, double condition, double x, const Parameters& p) {
    const double exact = initial_xg(x, p);
    const double err = std::abs(inverted / exact - 1.0);
    if (!(err / std::max(1.0, condition) <= kInitialConditionTolerance))
        throw std::runtime_error(
            "GluonAtFixedX: initial-condition self-check failed at x = "
            + std::to_string(x) + " (relative error " + std::to_string(err)
            + ", condition " + std::to_string(condition)
            + "); the numerical settings are not adequate here");
    return err;
}
}  // namespace detail

class GluonAtFixedX {
  public:
    GluonAtFixedX(double x, const Parameters& p) : p_(p) {
        if (!(x > 0.0 && x < 1.0))
            throw std::domain_error("GluonAtFixedX: x must be in (0,1)");
        validate(p);
        const double lnx = std::log(x);
        // Reference scale of the saddle-point search: 20 GeV^2 clamped into
        // [mu0^2, q2_max] (independent audit 2026-11-25, N03: mu0^2 > 20
        // previously failed here).
        const double l_ref = evolution_variable(
            std::min(std::max(20.0, p.mu0_squared), p.q2_max), p);
        l_max_ = evolution_variable(p.q2_max, p);
        auto phi_real = [&](double n) {
            const cplx nn(n, 0.0);
            return (-nn * lnx + log_initial_moment(nn, p)
                    + gamma_gg(nn + 1.0, p) * l_ref)
                .real();
        };
        double a = std::max(p.lambda_g, 0.0) + 1e-3, b = 6.0;
        const double g = 0.5 * (std::sqrt(5.0) - 1.0);
        double c1 = b - g * (b - a), c2 = a + g * (b - a), f1 = phi_real(c1),
               f2 = phi_real(c2);
        for (int it = 0; it < 80; ++it) {
            if (f1 < f2) {
                b = c2;
                c2 = c1;
                f2 = f1;
                c1 = b - g * (b - a);
                f1 = phi_real(c1);
            } else {
                a = c1;
                c1 = c2;
                f1 = f2;
                c2 = a + g * (b - a);
                f2 = phi_real(c2);
            }
        }
        intercept_ = 0.5 * (a + b);
        dir_ = std::polar(1.0, p.contour_angle_over_pi * kPi);
        const QuadratureRule gl = gauss_legendre(p.quadrature_order);
        const double h =
            p.segment_scale / (0.25 + std::abs(lnx) * 0.7071067811865476);
        double scale0 = 0.0, scale1 = 0.0;  // running maxima at L = 0, L_max
        constexpr int kMaxSegments = 4000;
        int quiet = 0;  // consecutive segments below the truncation level
        bool converged = false;
        for (int seg = 0; seg < kMaxSegments && !converged; ++seg) {
            double seg0 = 0.0, seg1 = 0.0;
            for (int i = 0; i < p.quadrature_order; ++i) {
                const double t = h * (seg + 0.5 * (gl.x[i] + 1.0));
                const cplx n = intercept_ + t * dir_;
                Node nd;
                nd.log_base = -n * lnx + log_initial_moment(n, p);
                nd.gamma = gamma_gg(n + 1.0, p);
                nd.weight = 0.5 * h * gl.w[i] / kPi;
                seg0 = std::max(seg0, std::exp(nd.log_base.real()));
                seg1 = std::max(
                    seg1, std::exp((nd.log_base + nd.gamma * l_max_).real()));
                nodes_.push_back(nd);
            }
            if (nodes_.size() > kMaxContourNodes)
                throw std::runtime_error(
                    "GluonAtFixedX: contour exceeds the workload limit of "
                    + std::to_string(kMaxContourNodes) + " nodes");
            scale0 = std::max(scale0, seg0);
            scale1 = std::max(scale1, seg1);
            const bool below =
                seg0 < p.truncation * scale0 && seg1 < p.truncation * scale1;
            quiet = below ? quiet + 1 : 0;
            converged = seg > 2 && quiet >= 2;
        }
        if (!converged)
            throw std::runtime_error("GluonAtFixedX: contour did not converge");
        // Where cancellation already exceeds max_condition at L = 0 (x very
        // close to 1), at_l() refuses every evaluation and the self-check is
        // not applied; the plain error is still recorded.
        const Evaluation at0 = evaluate(0.0);
        ic_error_ = at0.condition <= p.max_condition
                        ? detail::check_initial_condition(
                              at0.value, at0.condition, x, p)
                        : std::abs(at0.value / initial_xg(x, p) - 1.0);
    }

    struct Evaluation {
        double value;      // xg
        double condition;  // sum|terms| / |sum|: digits lost to cancellation ~
                           // log10(condition)
    };

    // xg at L = evolution_variable(Q^2) together with its condition number;
    // does not apply the max_condition check (absolute accuracy is kept).
    Evaluation evaluate(double l) const {
        if (!(l >= 0.0 && l <= l_max_ * (1.0 + 1e-14)))
            throw std::domain_error(
                "GluonAtFixedX: evolution variable outside [0, L(q2_max)]");
        double sum = 0.0, sum_abs = 0.0;
        for (const auto& nd : nodes_) {
            const double term =
                nd.weight
                * (dir_ * std::exp(nd.log_base + nd.gamma * l)).imag();
            sum += term;
            sum_abs += std::abs(term);
        }
        return {sum, sum_abs / std::abs(sum)};
    }

    // xg(x, Q^2); throws if the cancellation in the inversion exceeds
    // max_condition (e.g. for x -> 1, where xg -> 0). This bounds only the loss
    // to cancellation, not the quadrature, truncation or special-function
    // errors; those are covered by the convergence tests.
    double at_l(double l) const {
        const Evaluation e = evaluate(l);
        if (!(e.condition <= p_.max_condition))
            throw std::runtime_error(
                "GluonAtFixedX: Mellin inversion lost too many digits "
                "(condition "
                + std::to_string(e.condition) + ")");
        return e.value;
    }
    double at_q2(double q2) const { return at_l(evolution_variable(q2, p_)); }
    double condition(double l) const { return evaluate(l).condition; }
    double intercept() const { return intercept_; }
    // relative error of the inversion at L = 0 (the self-check above)
    double initial_condition_error() const { return ic_error_; }
    std::size_t n_nodes() const { return nodes_.size(); }
    const Parameters& parameters() const { return p_; }

  private:
    struct Node {
        cplx log_base, gamma;
        double weight;
    };
    Parameters p_;
    double intercept_ = 0.0, l_max_ = 0.0, ic_error_ = 0.0;
    cplx dir_;
    std::vector<Node> nodes_;
};

}  // namespace qs
