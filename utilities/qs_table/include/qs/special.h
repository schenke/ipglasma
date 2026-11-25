// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

// Complex special functions for Mellin-space evolution.
// Stirling series with upward recurrence; written for this project.
#pragma once
#include <cmath>
#include <complex>
#include <stdexcept>

namespace qs {
using cplx = std::complex<double>;
inline constexpr double kPi = 3.14159265358979323846;
inline constexpr double kEulerGamma = 0.57721566490153286061;

inline bool is_gamma_pole(cplx z) {
    return z.imag() == 0.0 && z.real() <= 0.0
           && z.real() == std::floor(z.real());
}

// log Gamma(z) for any z off the poles (upward recurrence + Stirling).
// The branch is irrelevant here: only exp() of sums of these values is used.
inline cplx log_gamma(cplx z) {
    if (is_gamma_pole(z) || !std::isfinite(z.real())
        || !std::isfinite(z.imag()))
        throw std::domain_error("log_gamma: pole or non-finite argument");
    cplx shift = 0.0;
    while (z.real() < 12.0) {
        shift += std::log(z);
        z += 1.0;
    }
    const cplx iz = 1.0 / z, iz2 = iz * iz;
    // sum_k B_{2k} / (2k (2k-1) z^{2k-1}), k = 1..7
    const cplx series =
        iz
        * (1.0 / 12.0
           + iz2
                 * (-1.0 / 360.0
                    + iz2
                          * (1.0 / 1260.0
                             + iz2
                                   * (-1.0 / 1680.0
                                      + iz2
                                            * (1.0 / 1188.0
                                               + iz2
                                                     * (-691.0 / 360360.0
                                                        + iz2
                                                              * (1.0
                                                                 / 156.0)))))));
    return (z - 0.5) * std::log(z) - z + 0.5 * std::log(2.0 * kPi) + series
           - shift;
}

// Digamma psi(z) for any z off the poles.
inline cplx digamma(cplx z) {
    if (is_gamma_pole(z) || !std::isfinite(z.real())
        || !std::isfinite(z.imag()))
        throw std::domain_error("digamma: pole or non-finite argument");
    cplx shift = 0.0;
    while (z.real() < 12.0) {
        shift += 1.0 / z;
        z += 1.0;
    }
    const cplx iz = 1.0 / z, iz2 = iz * iz;
    // sum_k B_{2k} / (2k z^{2k}), k = 1..7
    const cplx series =
        iz2
        * (1.0 / 12.0
           + iz2
                 * (-1.0 / 120.0
                    + iz2
                          * (1.0 / 252.0
                             + iz2
                                   * (-1.0 / 240.0
                                      + iz2
                                            * (1.0 / 132.0
                                               + iz2
                                                     * (-691.0 / 32760.0
                                                        + iz2
                                                              * (1.0
                                                                 / 12.0)))))));
    return std::log(z) - 0.5 * iz - series - shift;
}

inline cplx log_beta(cplx a, cplx b) {
    return log_gamma(a) + log_gamma(b) - log_gamma(a + b);
}
}  // namespace qs
