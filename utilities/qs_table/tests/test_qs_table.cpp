// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

// Unit, convergence and domain tests. The full-table regression against the
// distributed table is a separate CTest test (generator + compare_qs_tables).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <string>
#include <vector>

#include "qs/physics.h"

namespace {
int failures = 0;
void check(bool ok, const std::string& name, double value = NAN) {
    std::printf("%-66s %s", name.c_str(), ok ? "PASS" : "FAIL");
    if (!std::isnan(value)) std::printf("  (%.3e)", value);
    std::printf("\n");
    if (!ok) ++failures;
}
template <class F>
bool throws(F f) {
    try {
        f();
    } catch (const std::exception&) {
        return true;
    }
    return false;
}
template <class F>
double integrate(F f, double a, double b, int n_seg) {
    static const qs::QuadratureRule gl = qs::gauss_legendre(24);
    double sum = 0.0, h = (b - a) / n_seg;
    for (int s = 0; s < n_seg; ++s)
        for (int i = 0; i < gl.order; ++i)
            sum += 0.5 * h * gl.w[i] * f(a + h * (s + 0.5 * (gl.x[i] + 1.0)));
    return sum;
}
}  // namespace

int main() {
    using namespace qs;
    const Parameters p;

    // --- special functions
    double e = 0.0;
    for (double x = 0.05; x < 40.0; x *= 1.2)
        e = std::max(e, std::abs(log_gamma(x).real() - std::lgamma(x)));
    check(e < 1e-13, "log_gamma matches std::lgamma on the real axis", e);
    const cplx z(-2.3, 1.7);
    check(
        std::abs(std::exp(log_gamma(z + 1.0) - log_gamma(z)) - z) < 1e-12,
        "Gamma(z+1) = z Gamma(z), Re z < 0");
    check(
        std::abs(digamma(z + 1.0) - digamma(z) - 1.0 / z) < 1e-12,
        "psi(z+1) = psi(z) + 1/z");
    check(
        std::abs(digamma(1.0).real() + kEulerGamma) < 1e-14,
        "psi(1) = -gamma_E");
    check(throws([] { log_gamma(-3.0); }), "log_gamma rejects poles");

    // --- Gauss-Legendre tables (independent audit 2026-11-25, R02): exact
    // for polynomials of degree <= 2n - 1, nodes are roots of P_n,
    // symmetric, positive weights summing to 2.
    {
        double e_poly = 0.0, e_root = 0.0, e_sym = 0.0;
        bool positive = true;
        for (int n : kQuadratureOrders) {
            const QuadratureRule r = gauss_legendre(n);
            for (int k = 0; k < 2 * n; ++k) {
                long double sum = 0.0L;
                for (int i = 0; i < n; ++i)
                    sum +=
                        (long double)r.w[i] * std::pow((long double)r.x[i], k);
                const double exact = k % 2 ? 0.0 : 2.0 / (k + 1);
                e_poly = std::max(
                    e_poly, double(std::abs(sum - exact))
                                / std::max(exact, 1e-300 + (k % 2)));
            }
            for (int i = 0; i < n; ++i) {
                long double p0 = 1.0L, p1 = r.x[i];
                for (int m = 2; m <= n; ++m) {
                    const long double p2 =
                        ((2 * m - 1) * (long double)r.x[i] * p1 - (m - 1) * p0)
                        / m;
                    p0 = p1;
                    p1 = p2;
                }
                e_root = std::max(e_root, double(std::abs(p1)));
                e_sym = std::max(e_sym, std::abs(r.x[i] + r.x[n - 1 - i]));
                positive =
                    positive && r.w[i] > 0 && (i == 0 || r.x[i] < r.x[i - 1]);
            }
        }
        check(
            e_poly < 1e-14,
            "R02: Gauss-Legendre tables integrate x^k exactly, k <= 2n-1",
            e_poly);
        check(e_root < 1e-11, "R02: tabulated nodes are roots of P_n", e_root);
        check(
            e_sym == 0.0 && positive,
            "R02: nodes symmetric and descending, weights positive");
        check(
            throws([] { gauss_legendre(20); })
                && !is_supported_quadrature_order(20),
            "R02: unsupported quadrature order rejected");
    }

    // --- parameters
    {
        Parameters q;
        std::istringstream cfg(
            "# comment\nA_g 2.5   # trailing comment\n\nn_flavors 4\n");
        read_config(q, cfg, "test");
        check(
            q.A_g == 2.5 && q.n_flavors == 4,
            "read_config reads keys, skips comments and blank lines");
        check(
            throws([&] { set_parameter(q, "no_such_key", "1"); }),
            "unknown key rejected");
        check(
            throws([&] { set_parameter(q, "n_thickness", "1junk"); }),
            "integer with trailing junk rejected");
        check(
            throws([&] { set_parameter(q, "n_thickness", "1.5"); }),
            "non-integer for integer key rejected");
        check(
            throws([&] { set_parameter(q, "A_g", "2.3x"); }),
            "number with trailing junk rejected");
        check(
            throws([&] { set_parameter(q, "A_g", "nan"); }),
            "non-finite number rejected");
        std::istringstream bad("A_g 1 2\n");
        check(
            throws([&] { read_config(q, bad, "test"); }),
            "config line with extra token rejected");
        Parameters r = preset("rezaeian2013"), back;
        std::istringstream round(to_config(r));
        read_config(back, round, "round trip");
        check(
            to_config(back) == to_config(r),
            "to_config / read_config round trip is exact");
        check(
            to_config(p).find("A_g 2.308\n") != std::string::npos,
            "parameters printed in shortest exact form");
        check(throws([] { preset("nope"); }), "unknown preset rejected");
        Parameters inv;
        inv.q2_max = 1.0;
        check(
            throws([&] { validate(inv); }),
            "inconsistent parameters rejected (q2_max < mu0^2)");
        Parameters big;
        big.n_colors = 1000000000;
        check(
            throws([&] { validate(big); }),
            "absurd n_colors rejected (no overflow)");
        Parameters grid;
        grid.n_thickness = 100000;
        grid.n_rapidity = 100000;
        check(
            throws([&] { validate(grid); }),
            "grid above 10^7 entries rejected before allocation");
        Parameters small_x;
        small_x.n_rapidity = 200;
        check(throws([&] { validate(small_x); }), "x below 1e-14 rejected");
        check(
            casimir_factor_value(p) == 2.25
                && to_config(p).find("casimir_factor auto\n")
                       != std::string::npos,
            "casimir_factor auto = C_A/C_F = 9/4 exactly for N_c = 3");
        Parameters nc2;
        nc2.n_colors = 2;
        check(
            std::abs(casimir_factor_value(nc2) - 8.0 / 3.0) < 1e-15,
            "casimir_factor auto = 8/3 for N_c = 2");
        Parameters fixed_c;
        set_parameter(fixed_c, "casimir_factor", "1");
        check(
            casimir_factor_value(fixed_c) == 1.0,
            "explicit casimir_factor overrides auto");
    }

    // --- coupling and anomalous dimension
    check(
        std::abs(alpha_s(p.mz * p.mz, p) - p.alpha_s_at_mz) < 1e-15,
        "alpha_s(M_Z^2) = 0.113");
    check(
        throws([&] { alpha_s(0.01, p); }),
        "alpha_s rejects Q^2 below the Landau pole");
    {
        // Lambda form with the Lambda equivalent to alpha_s(M_Z) gives the same
        // coupling.
        Parameters l = p;
        l.lambda_qcd =
            p.mz * std::exp(-0.5 / (beta0_over_4pi(p) * p.alpha_s_at_mz));
        check(
            std::abs(alpha_s(10.0, l) / alpha_s(10.0, p) - 1) < 1e-13,
            "Lambda_QCD and alpha_s(M_Z) forms agree");
    }
    check(
        std::abs(gamma_gg(2.0, p).real() + p.n_flavors / 3.0) < 1e-13,
        "gamma_gg(2) = -N_f/3 (momentum to quarks)");
    check(
        throws([&] { evolution_variable(1.0, p); }),
        "evolution rejects Q^2 < mu0^2");
    check(
        throws([&] { evolution_variable(2.0 * p.q2_max, p); }),
        "evolution rejects Q^2 > q2_max");

    // --- Mellin inversion reproduces the initial condition exactly
    e = 0.0;
    for (double x : {1e-12, 1e-9, 2e-7, 1e-4, 0.01, 0.1, 0.5}) {
        const GluonAtFixedX g(x, p);
        e = std::max(e, std::abs(g.at_l(0.0) / initial_xg(x, p) - 1.0));
    }
    check(
        e < 1e-12, "inversion at Q^2 = mu0^2 reproduces A_g x^-l (1-x)^5.6", e);
    check(
        throws([&] { GluonAtFixedX(1.5, p); }), "GluonAtFixedX rejects x >= 1");
    {
        // Independent audit 2026-11-25, N01/N02: the initial condition is
        // reproduced also for the largest allowed q2_max (separate tail
        // scales), and the self-check rejects a wrong inverted value.
        double worst = 0.0;
        for (double q2max : {1e8, 1e10}) {
            Parameters q = p;
            q.q2_max = q2max;
            for (double x : {1e-14, 2.1e-7, 1e-2, 0.3}) {
                const GluonAtFixedX g(x, q);
                worst = std::max(
                    worst, std::abs(g.at_l(0.0) / initial_xg(x, q) - 1.0));
                worst = std::max(worst, g.initial_condition_error());
            }
        }
        check(
            worst < 1e-11,
            "N02: initial condition for q2_max = 1e8 and 1e10, x to 1e-14",
            worst);
        check(
            throws([&] {
                detail::check_initial_condition(
                    initial_xg(1e-3, p) * (1.0 + 1e-8), 1.0, 1e-3, p);
            }) && !throws([&] {
                detail::check_initial_condition(
                    initial_xg(1e-3, p), 1.0, 1e-3, p);
            }),
            "N01: initial-condition self-check rejects a 1e-8 deviation");
        Parameters coarse = p;
        coarse.segment_scale = 100.0;
        Parameters low_order = p;
        low_order.quadrature_order = 4;
        Parameters huge_q2 = p;
        huge_q2.q2_max = 1e18;
        check(
            throws([&] { validate(coarse); }) && throws([&] {
                validate(low_order);
            }) && throws([&] { validate(huge_q2); }),
            "N01/N02: settings outside the validated ranges rejected");
    }
    {
        // Independent audit 2026-11-25, N03: an initial scale above the
        // 20 GeV^2 reference scale of the contour construction. Reference
        // values: mpmath Talbot inversion, 40 digits (packager, 2026-11-25).
        Parameters hi = p;
        hi.mu0_squared = 30.0;
        const GluonAtFixedX g3(1e-3, hi), g5(1e-5, hi);
        const double e_ic = std::abs(g3.at_l(0.0) / initial_xg(1e-3, hi) - 1.0);
        const double e_ev = std::max(
            std::abs(g3.at_q2(40.0) / 3.99297818904254226692632 - 1.0),
            std::abs(g5.at_q2(1000.0) / 32.87063246609956924534157 - 1.0));
        check(
            e_ic < 1e-11 && e_ev < 1e-12,
            "N03: mu0^2 = 30 GeV^2: initial condition and evolved xg", e_ev);
    }

    // Parameter sets for the physics tests: the default, the rezaeian2013
    // preset, and a deliberately different initial gluon and scale.
    Parameters alt = p;
    alt.A_g = 3.0;
    alt.lambda_g = 0.2;
    alt.large_x_power = 8.0;
    alt.mu0_squared = 2.0;
    struct Named {
        const char* name;
        Parameters p;
    };
    const Named sets[] = {
        {"ipglasma", p},
        {"rezaeian2013", preset("rezaeian2013")},
        {"alt", alt}};

    // --- the Mellin solution satisfies the x-space DGLAP equation (G = xg):
    //   dG(x)/dlnQ^2 = alpha_s/(2 pi) { 2C_A [ int_x^1 dz (z G(x/z) -
    //   G(x))/(1-z)
    //       + G(x) ln(1-x) + int_x^1 dz ((1-z)/z + z(1-z)) G(x/z) ]
    //       + (11 C_A - 2 N_f)/6 G(x) }
    // The evaluators at w = x/z are built once per x and reused for all Q^2.
    for (const auto& set : sets) {
        const Parameters& q = set.p;
        const double ca = q.n_colors;
        const QuadratureRule gl = gauss_legendre(24);
        constexpr int kSeg = 12;
        e = 0.0;
        for (double x : {1e-6, 1e-4, 1e-2}) {
            const double umax = std::log(1.0 / x), hseg = umax / kSeg;
            std::vector<double> zs;
            std::vector<double> ws;
            std::vector<GluonAtFixedX> gws;
            for (int s = 0; s < kSeg; ++s)
                for (int i = 0; i < gl.order; ++i) {
                    const double u = hseg * (s + 0.5 * (gl.x[i] + 1.0));
                    zs.push_back(std::exp(-u));
                    ws.push_back(0.5 * hseg * gl.w[i]);
                    gws.emplace_back(x / zs.back(), q);
                }
            const GluonAtFixedX gx(x, q);
            for (double q2 : {3.0, 50.0, 2000.0}) {
                const double l = evolution_variable(q2, q);
                const double gx_val = gx.at_l(l), h = 1e-3;
                const double lhs =
                    (gx.at_q2(q2 * std::exp(h)) - gx.at_q2(q2 * std::exp(-h)))
                    / (2.0 * h);
                double integral = 0.0;
                for (std::size_t k = 0; k < zs.size(); ++k) {
                    const double z = zs[k];
                    // near w = x/z -> 1, xg -> 0: absolute accuracy suffices
                    const double gw = gws[k].evaluate(l).value;
                    const double plus = (z * gw - gx_val) / (1.0 - z);
                    integral += ws[k] * z * 2.0 * ca
                                * (plus + ((1.0 - z) / z + z * (1.0 - z)) * gw);
                }
                const double conv =
                    integral + 2.0 * ca * gx_val * std::log(1.0 - x)
                    + (11.0 * ca - 2.0 * q.n_flavors_in_pgg) / 6.0 * gx_val;
                e = std::max(
                    e, std::abs(
                           lhs / (alpha_s(q2, q) / (2.0 * kPi) * conv) - 1.0));
            }
        }
        check(
            e < 1e-5,
            std::string("x-space DGLAP satisfied (plus prescription), ")
                + set.name,
            e);
    }

    // --- numerical convergence of the inversion over the whole domain
    for (const auto& set : sets) {
        const Parameters& base = set.p;
        const double xs[] = {base.x0, base.x0 * std::exp(-10.75), 1e-10, 0.3};
        const double q2s[] = {base.mu0_squared, 2.0, 10.0, 1e3, 1.3e5, 1e6,
                              base.q2_max};
        struct Variant {
            const char *key, *value;
        };
        const Variant variants[] = {
            {"quadrature_order", "48"},
            {"segment_scale", "0.5"},
            {"contour_angle_over_pi", "0.6"},
            {"truncation", "1e-22"}};
        double worst = 0.0;
        for (const auto& v : variants) {
            Parameters q = base;
            set_parameter(q, v.key, v.value);
            for (double x : xs) {
                const GluonAtFixedX g0(x, base), g1(x, q);
                for (double q2 : q2s)
                    worst = std::max(
                        worst, std::abs(g1.at_q2(q2) / g0.at_q2(q2) - 1.0));
            }
        }
        check(
            worst < 1e-12,
            std::string("inversion converged (order, segments, angle, "
                        "truncation), ")
                + set.name,
            worst);
        double cond = 0.0;
        for (double x : xs) {
            const GluonAtFixedX g(x, base);
            for (double q2 : q2s)
                cond =
                    std::max(cond, g.condition(evolution_variable(q2, base)));
        }
        check(
            cond < 100.0,
            std::string("inversion condition number < 100 over the domain, ")
                + set.name,
            cond);
    }

    // --- fixed benchmark values of this implementation (independent of the
    // historical table): xg(x, Q^2) and stored Q_s^2(T, y), relative 1e-12
    {
        struct Bench {
            const char* set;
            char kind;
            double a, b, value;
        };
        const Bench bench[] = {
            {"ipglasma", 'x', 0.001, 10, 9.6225132812912069},
            {"ipglasma", 'x', 2.1e-07, 100000, 1042.6978942151929},
            {"ipglasma", 'x', 0.01, 1000, 5.411090552857706},
            {"ipglasma", 'q', 0.0001, 0, 0.0015740783680441802},
            {"ipglasma", 'q', 0.5, 5, 50.344415294287707},
            {"ipglasma", 'q', 94.4061, 10.75, 137715.93781111261},
            {"rezaeian2013", 'x', 0.001, 10, 9.3102896439495577},
            {"rezaeian2013", 'x', 2.1e-07, 100000, 998.14125119392077},
            {"rezaeian2013", 'x', 0.01, 1000, 5.0226839517655533},
            {"rezaeian2013", 'q', 0.0001, 0, 0.0015413752731214152},
            {"rezaeian2013", 'q', 0.5, 5, 49.287932906857925},
            {"rezaeian2013", 'q', 94.4061, 10.75, 138851.34786209796},
            {"alt", 'x', 0.001, 10, 21.463569568459661},
            {"alt", 'x', 2.1e-07, 100000, 2436.6049579924493},
            {"alt", 'x', 0.01, 1000, 9.16779734039274},
            {"alt", 'q', 0.0001, 0, 0.0035719449510158083},
            {"alt", 'q', 0.5, 5, 125.49267773021454},
            {"alt", 'q', 94.4061, 10.75, 333567.15892239043}};
        double worst = 0.0;
        for (const auto& b : bench) {
            const Parameters* q = nullptr;
            for (const auto& set : sets)
                if (std::string(set.name) == b.set) q = &set.p;
            double v;
            if (b.kind == 'x') {
                v = GluonAtFixedX(b.a, *q).at_q2(b.b);
            } else {
                const GluonAtFixedX g(q->x0 * std::exp(-b.b), *q);
                v = stored_qs2(fundamental_qs2(b.a, g).qs2_fundamental, *q);
            }
            worst = std::max(worst, std::abs(v / b.value - 1.0));
        }
        check(
            worst < 1e-12, "18 benchmark values reproduced (3 parameter sets)",
            worst);
    }

    // --- saturation-scale solver
    {
        const double t = 0.5;
        const GluonAtFixedX g(1e-3, p);
        const auto r = fundamental_qs2(t, g);
        const double s = std::exp(
            -kPi * kPi * r.r_s * r.r_s * alpha_s(r.mu2, p) * g.at_q2(r.mu2) * t
            / (2.0 * p.n_colors));
        check(
            std::abs(s - std::exp(-0.5)) < 1e-12,
            "S_F(r_s) = exp(-1/2) at the returned root",
            std::abs(s - std::exp(-0.5)));
        check(
            std::abs(r.qs2_fundamental * r.r_s * r.r_s - 2.0) < 1e-14,
            "Q_sF^2 = 2 / r_s^2");
        check(
            std::abs(stored_qs2(4.0, p) - 9.0) < 1e-15,
            "stored Q_s^2 = (9/4) Q_sF^2");
        check(
            throws([&] { fundamental_qs2(0.0, g); }), "solver rejects T <= 0");
        check(
            throws([&] { fundamental_qs2(1e-30, g); }),
            "solver throws (no silent 0): r_s above r_max");
        check(
            throws([&] { fundamental_qs2(1e12, g); }),
            "solver throws (no silent 0): mu^2(r_s) above q2_max");
        // Independent audit 2026-11-25, R01: the radius bracket and the
        // evolution domain are enforced inside the solver.
        Parameters reversed = p;
        reversed.r_max = 1e-5;  // below r_min = sqrt(4 / (1e8 - 1.51))
        check(
            throws([&] { validate(reversed); })
                && throws([&] { GluonAtFixedX(1e-3, reversed); }),
            "R01: r_max below r_min rejected (library and validation)");
        const double r_min = minimum_dipole_size(p);
        check(
            throws([&] { log_exponent(std::log(0.5 * r_min), 1.0, g); }),
            "R01: opacity outside the evolution domain throws (no clamp)");
        check(
            std::isfinite(log_exponent(std::log(r_min), 1.0, g)),
            "R01: opacity at the end point r_min accepted (round-off band)");
        {
            // a root just inside r_min is found; one just outside is refused
            const double r_in = r_min * (1.0 + 1e-6);
            const double t_in = std::exp(
                std::log(p.saturation_exponent)
                - log_exponent(std::log(r_in), 1.0, g));
            const auto ri = fundamental_qs2(t_in, g);
            check(
                std::abs(ri.r_s / r_in - 1.0) < 1e-12 && ri.mu2 <= p.q2_max,
                "R01: root just inside r_min found, mu^2 <= q2_max",
                std::abs(ri.r_s / r_in - 1.0));
            check(
                throws([&] { fundamental_qs2(t_in * 1.01, g); }),
                "R01: root just outside r_min refused");
        }
        // Independent audit 2026-11-25, R02: bisection replaces Brent's
        // method. Analytic roots, bracket checks, tolerance and count.
        int it = 0;
        const double r2 = bisect_root(
            [](double u) { return u * u - 2.0; }, 0.0, 2.0, 1e-14, 200, &it);
        check(
            std::abs(r2 - std::sqrt(2.0)) <= 0.5e-14 && it >= 47 && it <= 48,
            "R02: bisect_root finds sqrt(2) to tol/2 in log2(2/tol) steps",
            std::abs(r2 - std::sqrt(2.0)));
        const double rd = bisect_root(
            [](double u) { return 1.0 - u; }, -3.0, 5.0, 1e-12, 200);
        check(
            std::abs(rd - 1.0) <= 0.5e-12,
            "R02: bisect_root with a decreasing function");
        check(
            throws([] {
                bisect_root(
                    [](double u) { return u * u + 1.0; }, -1, 1, 1e-12, 50);
            }),
            "R02: bisect_root throws without a sign change");
        check(
            throws([] {
                bisect_root([](double u) { return u; }, 1, -1, 1e-12, 50);
            }),
            "R02: bisect_root throws for a reversed bracket");
        check(
            throws([] {
                bisect_root([](double u) { return u; }, -1, 2, 1e-12, 10);
            }),
            "R02: bisect_root throws after max_iter halvings");
        check(
            bisect_root([](double u) { return u - 0.5; }, 0.5, 1.0, 1e-12, 50)
                == 0.5,
            "R02: bisect_root returns an exact zero at an end point");
    }

    // --- grids
    {
        const auto t = thickness_grid(p);
        check(
            t.size() == 240 && t[0] == 1e-4,
            "thickness grid: 240 points from 1e-4");
        check(
            std::abs(t[200] / 10.0 - 1.0) < 1e-13
                && std::abs(t[239] / 94.4061 - 1.0) < 1e-5,
            "thickness grid: T_200 = 10, T_239 = 94.4061");
        const auto y = rapidity_grid(p);
        check(
            y.size() == 44 && y[43] == 10.75,
            "rapidity grid: 44 points to y = 10.75");
    }

    // --- the default table stays inside the validated domain (small grid:
    // fast)
    {
        Parameters q = p;
        q.n_thickness = 6;
        q.thickness_per_decade = 1.0;  // T = 1e-4 ... 10
        const Table t = generate_table(q);
        check(
            t.mu2_min >= q.mu0_squared && t.mu2_max <= q.q2_max,
            "roots stay inside [mu0^2, q2_max]");
        check(
            t.max_condition < 100.0, "inversion condition at the roots < 100",
            t.max_condition);
    }

    std::printf(
        "%s (%d failures)\n", failures ? "TESTS FAILED" : "ALL TESTS PASSED",
        failures);
    return failures ? 1 : 0;
}
