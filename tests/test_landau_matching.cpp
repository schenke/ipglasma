// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

// The Landau matching of MyEigen::solveFlowVelocity(): the shear-stress
// tensor of a cell at rest.

#include "Cell.h"
#include "Lattice.h"
#include "MyEigen.h"
#include "Parameters.h"
#include "doctest.h"
#include "test_helpers.h"

namespace {
const int N = 8;
const int it = 5;  // tau = it * dtau * a

// A fluid at rest with the energy density eps and the transverse and
// longitudinal pressures pT and pL (in fm^-4) in every cell.
void fillAtRest(
    Lattice &lat, const Parameters &param, double eps, double pT, double pL) {
    const double a = param.lattice.L / N;
    const double tau = it * param.run.dtau * a;
    for (int pos = 0; pos < N * N; ++pos) {
        Cell *cell = lat.cells[pos];
        cell->setTtautau(eps);
        cell->setTxx(pT);
        cell->setTyy(pT);
        cell->setTetaeta(pL / (tau * tau));
    }
}

void makeParam(Parameters &param) {
    makeLatticeParam(param, N);
    param.lattice.L = N;
    param.run.dtau = 0.1;
}
}  // namespace

TEST_CASE(
    "Landau matching: a cell at rest with anisotropic pressure keeps its "
    "shear stress") {
    Parameters param;
    makeParam(param);
    Lattice lat(&param, N);
    // traceless, eps = 2 pT + pL, with the eigenvalue eps distinct from the
    // others, so that the timelike eigenvector is exactly the rest frame
    const double eps = 3.;
    const double pT = 1.2;
    const double pL = 0.6;
    fillAtRest(lat, param, eps, pT, pL);
    MyEigen().solveFlowVelocity(&lat, &param, it);

    const double a = param.lattice.L / N;
    const double tau = it * param.run.dtau * a;
    for (int pos = 0; pos < N * N; ++pos) {
        const Cell *cell = lat.cells[pos];
        CAPTURE(pos);
        REQUIRE(cell->getutau() == 1.);
        REQUIRE(cell->getux() == 0.);
        REQUIRE(cell->getuy() == 0.);
        REQUIRE(cell->getueta() == 0.);
        CHECK(cell->getEpsilon() == doctest::Approx(eps));
        // pi^{mu nu} = T^{mu nu} - 4/3 eps u^mu u^nu + eps/3 g^{mu nu}
        CHECK(cell->getpitautau() == doctest::Approx(0.));
        CHECK(cell->getpixx() == doctest::Approx(pT - eps / 3.));
        CHECK(cell->getpiyy() == doctest::Approx(pT - eps / 3.));
        CHECK(
            cell->getpietaeta() * tau * tau == doctest::Approx(pL - eps / 3.));
    }
}

TEST_CASE(
    "Landau matching: a cell with eps <= 0.1 fm^-4 is left at rest without "
    "shear stress") {
    Parameters param;
    makeParam(param);
    Lattice lat(&param, N);
    fillAtRest(lat, param, 0.03, 0.012, 0.006);
    MyEigen().solveFlowVelocity(&lat, &param, it);

    for (int pos = 0; pos < N * N; ++pos) {
        const Cell *cell = lat.cells[pos];
        CAPTURE(pos);
        CHECK(cell->getutau() == 1.);
        CHECK(cell->getpixx() == 0.);
        CHECK(cell->getpiyy() == 0.);
        CHECK(cell->getpietaeta() == 0.);
    }
}
