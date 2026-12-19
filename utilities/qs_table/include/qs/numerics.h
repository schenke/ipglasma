// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

// Gauss-Legendre quadrature rules (precomputed tables) and a bisection root
// finder.
#pragma once
#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include "qs/gauss_legendre_tables.h"

namespace qs {

// Gauss-Legendre rule on [-1, 1]: nodes x (descending) and weights w for one
// of the supported orders. The values are precomputed at 60 digits by
// tools/generate_gauss_legendre_tables.py (Golub-Welsch, Newton-refined,
// exactness-checked) and stored as exact double literals in
// gauss_legendre_tables.h (independent audit 2026-11-25, R02: replaces a
// Newton-iteration routine whose textual provenance could not be
// established).
struct QuadratureRule {
    int order;
    const double* x;
    const double* w;
};

inline constexpr int kQuadratureOrders[] = {16, 24, 32, 48, 64};

inline bool is_supported_quadrature_order(int order) {
    for (int k : kQuadratureOrders)
        if (k == order) return true;
    return false;
}

inline QuadratureRule gauss_legendre(int order) {
    namespace d = gauss_legendre_data;
    switch (order) {
        case 16:
            return {16, d::x16, d::w16};
        case 24:
            return {24, d::x24, d::w24};
        case 32:
            return {32, d::x32, d::w32};
        case 48:
            return {48, d::x48, d::w48};
        case 64:
            return {64, d::x64, d::w64};
        default:
            throw std::invalid_argument(
                "gauss_legendre: order " + std::to_string(order)
                + " not supported (16, 24, 32, 48, 64)");
    }
}

// Root of a continuous function by bisection (independent audit 2026-11-25,
// R02: replaces an earlier Brent routine whose textual provenance could not
// be established). Specification:
//  - requires lo < hi and a sign change, f(lo) f(hi) <= 0, with finite
//    values; otherwise it throws;
//  - halves [lo, hi], keeping the half on which f changes sign, until
//    hi - lo <= tol or no floating-point number lies strictly between them;
//  - returns the midpoint of the final interval, or an end point at which
//    f is exactly zero; *iterations counts the function evaluations inside
//    the interval;
//  - throws if a function value is not finite or after max_iter halvings.
// The returned point is within tol / 2 of a root of f in [lo, hi]; if f has
// several roots there, it is one of them.
inline double bisect_root(
    const std::function<double(double)>& f, double lo, double hi, double tol,
    int max_iter, int* iterations = nullptr) {
    if (!(lo < hi) || !std::isfinite(lo) || !std::isfinite(hi))
        throw std::invalid_argument("bisect_root: need finite lo < hi");
    if (!(tol > 0.0)) throw std::invalid_argument("bisect_root: need tol > 0");
    const double f_lo = f(lo), f_hi = f(hi);
    if (!std::isfinite(f_lo) || !std::isfinite(f_hi))
        throw std::runtime_error("bisect_root: non-finite end point");
    if (iterations) *iterations = 0;
    if (f_lo == 0.0) return lo;
    if (f_hi == 0.0) return hi;
    if ((f_lo < 0.0) == (f_hi < 0.0))
        throw std::runtime_error("bisect_root: root not bracketed");
    const bool rising = f_lo < 0.0;  // sign pattern of the bracket
    for (int n = 1; hi - lo > tol; ++n) {
        if (n > max_iter)
            throw std::runtime_error("bisect_root: no convergence");
        const double mid = lo + 0.5 * (hi - lo);
        if (!(mid > lo && mid < hi)) break;  // interval cannot shrink further
        const double f_mid = f(mid);
        if (iterations) *iterations = n;
        if (!std::isfinite(f_mid))
            throw std::runtime_error("bisect_root: non-finite function value");
        if (f_mid == 0.0) return mid;
        if ((f_mid < 0.0) == rising)
            lo = mid;
        else
            hi = mid;
    }
    return lo + 0.5 * (hi - lo);
}

}  // namespace qs
