// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

#include "Init.h"

#include <algorithm>
#include <functional>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include "Instrumentation.h"
#include "NucleonModel.h"
#include "PhysConst.h"
#include "WilsonLineIO.h"
#include "device/DeviceBackend.h"
#include "device/DeviceDrivers.h"

using PhysConst::hbarc;
using PhysConst::mbToFm2;
using PhysConst::Nc2m1;

//**************************************************************************
// Init class.

void Init::sampleTA(Parameters *param, Random *random, Glauber *glauber) {
    Nuclei nuclei = nucleusSampler_.sample(param, random, glauber);
    // move-assign: collisionGeometry_ keeps referring to these vectors
    nucleusA_ = std::move(nuclei.projectile);
    nucleusB_ = std::move(nuclei.target);
}

double Init::computeFluctuatingXG2mu2(
    Parameters *param, double a, double rapidity, double Tp, double qsmuRatio,
    double ySign) {
    // Q_s as a function of \sum T_p and y
    double Qs = 1.;
    double xVal = 0.;
    double g2mu2 = 0.;
    double localrapidity = rapidity;
    double yIn = rapidity;
    double Ydeviation = 10000;
    const int maxIterations = 1000;
    int iterations = 0;
    bool aboveOne = false;
    // iterative loops here to determine the fluctuating Y
    while (std::abs(Ydeviation) > 0.001 && iterations++ < maxIterations) {
        if (localrapidity >= 0) {
            Qs = sqrt(qsTable_.qs2(Tp, 0.01 * exp(-localrapidity)));
        } else {
            xVal = Qs * param->colorCharge.xQsFactor / param->collision.sqrtS
                   * exp(ySign * yIn);
            // Q_s = 0 at x = 0 and at x >= 1 (no gluons) ends the
            // iteration (x >= 1 is solved by bisection below); two square
            // roots, as before, keep x < 1 bitwise the same
            aboveOne = aboveOne || xVal >= 1.;
            if (xVal == 0)
                Qs = 0.;
            else
                Qs = sqrt(qsTable_.qs2(Tp, 0.01)) * sqrt(largeXQs2Factor(xVal));
        }
        if (Qs == 0) {
            Ydeviation = 0;
            g2mu2 = 0.;
        } else {
            g2mu2 = Qs * Qs / qsmuRatio / qsmuRatio * a * a / hbarc / hbarc
                    / param->coupling.g
                    / param->coupling.g;  // lattice units? check

            Ydeviation = localrapidity
                         - log(
                             0.01
                             / (Qs * param->colorCharge.xQsFactor
                                / param->collision.sqrtS * exp(ySign * yIn)));
            localrapidity =
                log(0.01
                    / (Qs * param->colorCharge.xQsFactor
                       / param->collision.sqrtS * exp(ySign * yIn)));
        }
    }
    // at a negative rapidity, the first step takes Q_s at the x of the
    // start Q_s = 1 GeV, not at x = 0.01 e^{-localrapidity}, so a deviation
    // below 0.001 after it does not mean that x is self-consistent
    const bool stoppedAtFirstStep = rapidity < 0 && iterations == 1 && Qs > 0;
    if (std::abs(Ydeviation) > 0.001 || aboveOne || stoppedAtFirstStep) {
        // the iteration jumped to x >= 1 (from the Q_s of a smaller x),
        // oscillates (for roots above x of about 0.24, where the slope of
        // the map is below -1), or stopped after its first step at a
        // negative rapidity: find the root by bisection instead; the cells
        // where the iteration converges are unchanged
        Qs = solveFluctuatingXQs(
            Tp, param->colorCharge.xQsFactor / param->collision.sqrtS
                    * exp(ySign * yIn));
        g2mu2 = Qs * Qs / qsmuRatio / qsmuRatio * a * a / hbarc / hbarc
                / param->coupling.g / param->coupling.g;
    }
    if (g2mu2 != g2mu2) {
        g2mu2 = 0.;
    }
    return g2mu2;
}

double Init::fluctuatingXQs(double Tp, double x) const {
    if (x <= 0.01) return sqrt(qsTable_.qs2(Tp, x));
    return sqrt(qsTable_.qs2(Tp, 0.01)) * sqrt(largeXQs2Factor(x));
}

double Init::solveFluctuatingXQs(double Tp, double scale) const {
    // h(u) = ln(scale Q_s(e^u)) - u, u = ln x, decreases; -infinity at
    // x = 1 and wherever Q_s vanishes
    auto h = [&](double u) {
        const double qs = fluctuatingXQs(Tp, std::exp(u));
        return (qs > 0.) ? std::log(scale * qs) - u
                         : -std::numeric_limits<double>::infinity();
    };
    double lower = std::log(NuclearQsTable::smallestX());
    if (!(h(lower) > 0.)) {
        // no charge, or a root below the table, where Q_s is constant
        return fluctuatingXQs(Tp, NuclearQsTable::smallestX());
    }
    double upper = 0.;
    while (upper - lower > 1e-6) {
        const double middle = 0.5 * (lower + upper);
        if (h(middle) > 0.)
            lower = middle;
        else
            upper = middle;
    }
    return fluctuatingXQs(Tp, std::exp(0.5 * (lower + upper)));
}

// g^2 mu^2 of a cell from the summed nucleon thicknesses T_p of each
// nucleus, through Q_s^2(T_p, x) of the table and g^2 mu = Q_s / QsMuRatio
void Init::computeCellColorCharge(
    Lattice *lat, Parameters *param, int ipos, double a, double rapidity) {
    if (param->colorCharge.useFluctuatingX) {  // Local Qs dependent x
        lat->cells[ipos]->setg2mu2A(computeFluctuatingXG2mu2(
            param, a, rapidity, lat->cells[ipos]->getTpA(),
            param->colorCharge.QsMuRatio, 1.));
        lat->cells[ipos]->setg2mu2B(computeFluctuatingXG2mu2(
            param, a, rapidity, lat->cells[ipos]->getTpB(),
            param->colorCharge.QsMuRatio, -1.));
    } else {  // Fixed x: jimwlkInitialX with JIMWLK, else projectileX/targetX
        // nucleus A
        lat->cells[ipos]->setg2mu2A(
            qsTable_.qs2(
                lat->cells[ipos]->getTpA(),
                param->initialX(NucleusRole::Projectile))
            / param->colorCharge.QsMuRatio / param->colorCharge.QsMuRatio * a
            * a / hbarc / hbarc / param->coupling.g
            / param->coupling.g);  // lattice units? check

        // nucleus B
        lat->cells[ipos]->setg2mu2B(
            qsTable_.qs2(
                lat->cells[ipos]->getTpB(),
                param->initialX(NucleusRole::Target))
            / param->colorCharge.QsMuRatio / param->colorCharge.QsMuRatio * a
            * a / hbarc / hbarc / param->coupling.g / param->coupling.g);
    }
}

void Init::readQsTable(const std::string &fileName) { qsTable_.read(fileName); }

void Init::setColorChargeDensity(
    Lattice *lat, Parameters *param, Random *random, Glauber *glauber) {
    IPG_PROFILE_SCOPE("initialization.color_charge_density");
    messager_.info(
        "[Init::setColorChargeDensity]: set color charge density ...");

    const int N = param->lattice.size;
    const double a = param->lattice.L / N;  // lattice spacing in fm

    double nucleiInAverage =
        static_cast<double>(param->collision.nucleiToAverage);

    if (!param->collision.useNucleus) {
        setConstantColorChargeDensity(lat, param);
        return;
    }

#pragma omp parallel for
    for (int ipos = 0; ipos < N * N; ipos++) {
        lat->cells[ipos]->setg2mu2A(0.);
        lat->cells[ipos]->setg2mu2B(0.);
    }

    // the rapidity the fluctuating-x iteration starts from
    double rapidity = 0.;
    if (param->colorCharge.useFluctuatingX) {
        rapidity = computeEffectiveRapidity(param);
    } else {
        messager_ << "[Init::setColorChargeDensity]: Q_s^2 of the projectile "
                     "at x = "
                  << param->initialX(NucleusRole::Projectile)
                  << ", of the target at x = "
                  << param->initialX(NucleusRole::Target);
        messager_.flush("info");
    }

    sampleNucleonAnisotropyAngles(param, random);
    sampleNucleonProfiles(param, random);

    // test what a smooth Woods-Saxon would give
    if (param->nucleus.useSmoothNucleus) {
        computeSmoothNucleusThickness(lat, param, glauber);
    } else {
        // Non-smooth nucleus add all T_p's (new in version 1.2)
        computeThicknessFromNucleons(lat, param, nucleiInAverage);
    }

    // get Q_s^2 (and from that g^2mu^2) for a given \sum T_p and Y
#pragma omp parallel for
    for (int ipos = 0; ipos < N * N; ipos++) {
        computeCellColorCharge(lat, param, ipos, a, rapidity);
    }
    messager_.info(
        "[Init::setColorChargeDensity]: Color charge densities for nucleus A "
        "and B set. ");
}

double Init::computeEffectiveRapidity(Parameters *param) {
    const double input = param->colorCharge.rapidity;
    if (!param->colorCharge.usePseudoRapidity) return input;
    // when using pseudorapidity as input convert to rapidity here.
    // later include Jacobian in multiplicity and energy
    messager_ << "[Init::setColorChargeDensity]: Using pseudorapidity "
              << input;
    messager_.flush("info");
    double m = param->colorCharge.jacobianMass;  // in GeV
    double P =
        0.13 + 0.32 * pow(param->collision.sqrtS / 1000., 0.115);  // in GeV
    const double rapidity =
        0.5
        * log(
            (sqrt(pow(cosh(input), 2.) + m * m / (P * P)) + sinh(input))
            / (sqrt(pow(cosh(input), 2.) + m * m / (P * P)) - sinh(input)));
    messager_ << "[Init::setColorChargeDensity]: Corresponds to rapidity "
              << rapidity;
    messager_.flush("info");
    return rapidity;
}

void Init::setConstantColorChargeDensity(Lattice *lat, Parameters *param) {
    const int N = param->lattice.size;
    const double a = param->lattice.L / N;  // lattice spacing [fm]
    // g^2 mu from GeV to lattice units
    const double g2mu = param->collision.g2muGeV * a / hbarc;
    const double g2mu2 = g2mu * g2mu / param->coupling.g / param->coupling.g;
    for (int pos = 0; pos < N * N; pos++) {
        lat->cells[pos]->setg2mu2A(g2mu2);
        lat->cells[pos]->setg2mu2B(g2mu2);
    }
    param->event.success = 1;
    messager_.info(
        "[Init::setColorChargeDensity]: constant color charge density set");
}

void Init::sampleNucleonAnisotropyAngles(Parameters *param, Random *random) {
    const int A1 = nucleusA_.size();
    const int A2 = nucleusB_.size();
    if (param->subnucleon.protonAnisotropy != 0.) {
        for (int i = 0; i < A1; i++) {
            nucleusA_.at(i).phi = 2 * M_PI * random->genrand64_real2();
        }

        for (int i = 0; i < A2; i++) {
            nucleusB_.at(i).phi = 2 * M_PI * random->genrand64_real2();
        }
    } else {
        for (int i = 0; i < A1; i++) {
            nucleusA_.at(i).phi = 0.;
        }

        for (int i = 0; i < A2; i++) {
            nucleusB_.at(i).phi = 0.;
        }
    }
}

void Init::computeSmoothNucleusThickness(
    Lattice *lat, Parameters *param, Glauber *glauber) {
    messager_ << "[Init::setColorChargeDensity]: Using smooth nucleus for "
                 "test purposes. "
                 "Does not "
                 "include "
                 "deformation.";
    messager_.flush("info");
    const int N = param->lattice.size;
    const double L = param->lattice.L;
    const double a = L / N;
    // Both profiles are centered at the origin: the impact parameter is
    // sampled later and applied by shiftFieldsWithImpactParameter(), the
    // same as for nucleon-based nuclei. Nucleus A is the projectile.
    // The deuteron's Hulthen density is that of the neutron-proton
    // separation r; its nucleons sit at r/2 from the center, so their
    // thickness is the Hulthen one at 2r (normalized to A below).
    const double scaleA = (glauber->nucleusA1() == 2) ? 2. : 1.;
    const double scaleB = (glauber->nucleusA2() == 2) ? 2. : 1.;
    double normA = 0.;
    double normB = 0.;
    for (int ix = 0; ix < N; ix++) {
        const double x = -L / 2. + a * ix;
        for (int iy = 0; iy < N; iy++) {
            const double y = -L / 2. + a * iy;
            const int localpos = lat->positionFromXY(ix, iy);
            const double r = sqrt(x * x + y * y);

            double TA = glauber->interNuPInSP(scaleA * r);
            double TB = glauber->interNuTInST(scaleB * r);
            normA += TA * a * a;
            normB += TB * a * a;

            // remove the far tails of each nucleus separately (the overlap
            // region is not known before b is sampled)
            if (TA < 0.001) TA = 0.;
            if (TB < 0.001) TB = 0.;
            lat->cells[localpos]->setTpA(TA);
            lat->cells[localpos]->setTpB(TB);
        }
    }

    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            const int localpos = lat->positionFromXY(ix, iy);
            lat->cells[localpos]->setTpA(
                lat->cells[localpos]->getTpA() / normA * glauber->nucleusA1()
                * hbarc * hbarc);
            lat->cells[localpos]->setTpB(
                lat->cells[localpos]->getTpB() / normB * glauber->nucleusA2()
                * hbarc * hbarc);
        }
    }
}

void Init::sampleNucleonProfiles(Parameters *param, Random *random) {
    const std::unique_ptr<NucleonModel> model = NucleonModel::create(*param);
    profilesA_.clear();
    profilesB_.clear();
    for (const ReturnValue &nucleon : nucleusA_) {
        profilesA_.push_back(model->sample(*random, nucleon));
    }
    for (const ReturnValue &nucleon : nucleusB_) {
        profilesB_.push_back(model->sample(*random, nucleon));
    }
}

double Init::computeNucleonThicknessAtCell(
    const std::vector<std::unique_ptr<NucleonProfile>> &profiles, double x,
    double y, double nucleiInAverage) const {
    double Tp = 0.;
    for (const auto &profile : profiles) {
        // most nucleons of a nucleus are far away from a given cell
        if (profile->negligibleAt(x, y)) continue;
        Tp += profile->thickness(x, y) / nucleiInAverage;  // add up all T_p
    }
    return Tp;
}

void Init::computeThicknessFromNucleons(
    Lattice *lat, Parameters *param, double nucleiInAverage) {
    const int N = param->lattice.size;
    const double L = param->lattice.L;
    const double a = L / N;

#pragma omp parallel for
    for (int ipos = 0; ipos < N * N; ipos++) {
        // loop over all positions
        int iy = lat->yFromPosition(ipos);
        int ix = lat->xFromPosition(ipos);
        double x = -L / 2. + a * ix;
        double y = -L / 2. + a * iy;

        lat->cells[ipos]->setTpA(
            computeNucleonThicknessAtCell(profilesA_, x, y, nucleiInAverage));
        lat->cells[ipos]->setTpB(
            computeNucleonThicknessAtCell(profilesB_, x, y, nucleiInAverage));
    }
}

std::vector<double> Init::computeWilsonLineMomentumKernel(
    int N, int sites, double m, double UVdamp, bool removeZeroMode) {
    std::vector<double> momentumKernel(static_cast<std::size_t>(sites));
#pragma omp parallel for
    for (int pos = 0; pos < sites; ++pos) {
        const int i = latticeX(pos, N);
        const int j = latticeY(pos, N);
        const double kx =
            2. * M_PI
            * (-0.5 + static_cast<double>(i) / static_cast<double>(N));
        const double ky =
            2. * M_PI
            * (-0.5 + static_cast<double>(j) / static_cast<double>(N));
        const double sx = sin(kx / 2.);
        const double sy = sin(ky / 2.);
        const double kt2 = 4. * (sx * sx + sy * sy);
        // the UV damping applies with and without the infrared regulator
        const double damping = exp(-sqrt(kt2) * UVdamp);

        if (m == 0.) {
            // without a regulator, the zero mode is removed: K(0) = 0
            momentumKernel[static_cast<std::size_t>(pos)] =
                (kt2 != 0.) ? (1. / kt2) * damping : 0.;
        } else if (removeZeroMode && kt2 == 0.) {
            momentumKernel[static_cast<std::size_t>(pos)] = 0.;
        } else {
            momentumKernel[static_cast<std::size_t>(pos)] =
                (1. / (kt2 + m * m)) * damping;
        }
    }
    return momentumKernel;
}

ColorChargeScales Init::computeWilsonLineColorChargeScales(
    Lattice *lat, int sites, double g, double invNy) {
    ColorChargeScales scales;
    std::vector<double> &colorChargeScaleA = scales.projectile;
    std::vector<double> &colorChargeScaleB = scales.target;
    colorChargeScaleA.resize(static_cast<std::size_t>(sites));
    colorChargeScaleB.resize(static_cast<std::size_t>(sites));
#pragma omp parallel for
    for (int pos = 0; pos < sites; ++pos) {
        colorChargeScaleA[static_cast<std::size_t>(pos)] =
            g * sqrt(lat->cells[pos]->getg2mu2A() * invNy);
        colorChargeScaleB[static_cast<std::size_t>(pos)] =
            g * sqrt(lat->cells[pos]->getg2mu2B() * invNy);
    }
    return scales;
}

void Init::buildWilsonLines(
    Lattice *lat, Parameters *param, Random *random,
    const std::vector<double> &g2mu2Factors,
    const std::function<void(std::size_t, NucleusRole)> &done) {
    // g2mu2Factors: the targets of these Gaussian numbers, the color
    // charges of the cells times sqrt(factor); {1} is a usual event, whose
    // Wilson lines end up in lat->U and lat->U2. With several, done(k,
    // nucleus) is called when target k of the nucleus is in lat->U (the
    // projectile) or lat->U2 (the target).
    const std::size_t nTargets = g2mu2Factors.size();
    const int A1 = nucleusA_.size();
    const int A2 = nucleusB_.size();

    const double d2 = param->collision.sigmaNN * mbToFm2 / M_PI;  // in fm^2
    const int N = param->lattice.size;
    const int Ny = param->colorCharge.Ny;
    const int sites = N * N;
    const int nn[2] = {N, N};
    const double L = param->lattice.L;
    const double a = L / N;  // lattice spacing in fm
    const double m = param->subnucleon.m * a / hbarc;
    const double g = param->coupling.g;
    const double invNy = 1. / static_cast<double>(Ny);
    double UVdamp = param->subnucleon.UVDamp;  // GeV^-1
    UVdamp = UVdamp / a * hbarc;

    // The lattice Poisson/UV kernel depends only on transverse momentum and
    // run parameters.  The historical implementation recomputed the same
    // sin/sqrt/exp expressions for every longitudinal sheet of both nuclei.
    std::vector<double> momentumKernel = computeWilsonLineMomentumKernel(
        N, sites, m, UVdamp, param->subnucleon.removeZeroMode);

    // rhoACoeffData owns the Nc2m1*sites backing storage; rhoACoeff is a
    // pointer-per-component view over it for FFT::fftnComplexArray's T**
    // interface.
    std::vector<complex<double>> rhoACoeffData(
        static_cast<std::size_t>(Nc2m1) * sites);
    std::vector<complex<double> *> rhoACoeff(Nc2m1);
    for (int i = 0; i < Nc2m1; i++) {
        rhoACoeff[i] = rhoACoeffData.data() + i * sites;
    }

    auto applyMomentumKernel = [&]() {
#pragma omp parallel for
        for (int n = 0; n < Nc2m1; ++n) {
            complex<double> *rho = rhoACoeff[n];
            for (int pos = 0; pos < sites; ++pos) {
                rho[pos] *= momentumKernel[static_cast<std::size_t>(pos)];
            }
        }
    };

    // Reuse the bulk Gaussian buffers for every longitudinal sheet.  The
    // linear ordering matches the historical pos-major/color-minor gauss()
    // call sequence exactly.
    std::vector<double> gaussianField(
        static_cast<std::size_t>(sites) * static_cast<std::size_t>(Nc2m1));
    std::vector<double> gaussianScratch;
    gaussianScratch.reserve(5 * ((gaussianField.size() + 1) / 2));

    // g2mu2 and Ny are fixed throughout Wilson-line construction.  Cache the
    // color-independent site scale once for each nucleus instead of repeating
    // the same sqrt in every longitudinal sheet.
    const ColorChargeScales scales =
        computeWilsonLineColorChargeScales(lat, sites, g, invNy);
    // the scales of every target (a factor 1 takes the scales above as they
    // are, so that a usual event is computed exactly as before)
    std::vector<std::vector<double>> targetScalesA(nTargets);
    std::vector<std::vector<double>> targetScalesB(nTargets);
    for (std::size_t t = 0; t < nTargets; ++t) {
        const double factor = g2mu2Factors[t];
        if (factor == 1.) {
            targetScalesA[t] = scales.projectile;
            targetScalesB[t] = scales.target;
            continue;
        }
        targetScalesA[t].resize(static_cast<std::size_t>(sites));
        targetScalesB[t].resize(static_cast<std::size_t>(sites));
#pragma omp parallel for
        for (int pos = 0; pos < sites; ++pos) {
            targetScalesA[t][static_cast<std::size_t>(pos)] =
                g * sqrt(lat->cells[pos]->getg2mu2A() * factor * invNy);
            targetScalesB[t][static_cast<std::size_t>(pos)] =
                g * sqrt(lat->cells[pos]->getg2mu2B() * factor * invNy);
        }
    }

    auto drawGaussians = [&]() {
        IPG_PROFILE_SCOPE("initialization.wilson_random.gauss");
        random->gaussBulk(
            gaussianField.data(), gaussianField.size(), gaussianScratch);
    };
    auto scaleColorCharge = [&](const std::vector<double> &scale) {
        {
            IPG_PROFILE_SCOPE("initialization.wilson_random.scale");
#pragma omp parallel for
            for (int pos = 0; pos < sites; ++pos) {
                const double localScale = scale[static_cast<std::size_t>(pos)];
                const std::size_t base = static_cast<std::size_t>(pos)
                                         * static_cast<std::size_t>(Nc2m1);
                for (int n = 0; n < Nc2m1; ++n) {
                    rhoACoeff[n][pos] =
                        localScale
                        * gaussianField[base + static_cast<std::size_t>(n)];
                }
            }
        }
    };

    // IPGLASMA_DEVICE: the sheets of a nucleus on the device. The Gaussian
    // numbers come from the host, in the order of the CPU code, or with
    // IPGLASMA_DEVICE_NOISE=device from the generator of the device.
    // one device object per target (their buffers on the device)
    std::vector<std::unique_ptr<ipgdev::WilsonLineDevice>> devices;
    bool deviceNoise = false;
    unsigned int noiseKey0 = 0;
    unsigned int noiseKey1 = 0;
    unsigned int deviceSheet = 0;
    if (ipgdev::runBackend() != nullptr && ipgdev::runConfig().wilsonLines
        && ipgdev::runBackend()->fftAvailable(N)) {
        ipgdev::Backend &backend = *ipgdev::runBackend();
        messager_ << "[Init::setV]: on the device " << backend.name() << " ("
                  << backend.description() << ")";
        messager_.flush("info");
        for (std::size_t t = 0; t < nTargets; ++t) {
            devices.emplace_back(new ipgdev::WilsonLineDevice(
                backend, N, momentumKernel.data()));
        }
        deviceNoise = ipgdev::runConfig().chargesOnDevice;
        if (deviceNoise) {
            const unsigned long long word = random->genrand64_int64();
            noiseKey0 = static_cast<unsigned int>(word & 0xFFFFFFFFULL);
            noiseKey1 = static_cast<unsigned int>(word >> 32);
            messager_ << "[Init::setV]: the color charges are drawn on the "
                         "device (IPGLASMA_DEVICE_NOISE=device): this is not "
                         "the event a CPU run gives for this seed.";
            messager_.flush("info");
        }
    }
    auto buildNucleusWilsonLinesOnDevice =
        [&](const std::vector<std::vector<double>> &colorChargeScales,
            std::vector<Matrix> &U, NucleusRole nucleus) {
            IPG_PROFILE_SCOPE("initialization.wilson_device");
            // every target starts from the Wilson lines in U
            for (std::size_t t = 0; t < nTargets; ++t) {
                devices[t]->upload(U, colorChargeScales[t].data());
            }
            for (int k = 0; k < Ny; k++) {
                if (deviceNoise) {
                    for (std::size_t t = 0; t < nTargets; ++t) {
                        devices[t]->sheetWithDeviceNoise(
                            noiseKey0, noiseKey1, deviceSheet);
                    }
                    deviceSheet++;
                } else {
                    {
                        IPG_PROFILE_SCOPE("initialization.wilson_random");
                        IPG_PROFILE_SCOPE("initialization.wilson_random.gauss");
                        random->gaussBulk(
                            gaussianField.data(), gaussianField.size(),
                            gaussianScratch);
                    }
                    for (std::size_t t = 0; t < nTargets; ++t) {
                        devices[t]->sheet(gaussianField.data());
                    }
                }
            }
            for (std::size_t t = 0; t < nTargets; ++t) {
                devices[t]->download(U);
                if (done) done(t, nucleus);
            }
        };

    // loop over longitudinal direction, once for each nucleus
    auto buildNucleusWilsonLines =
        [&](const std::vector<std::vector<double>> &colorChargeScales,
            std::vector<Matrix> &U, NucleusRole nucleus) {
            if (!devices.empty()) {
                buildNucleusWilsonLinesOnDevice(colorChargeScales, U, nucleus);
                return;
            }
            // the Wilson lines of the targets; the only one is U itself
            std::vector<std::vector<Matrix>> others(
                nTargets > 1 ? nTargets : 0, U);
            for (int k = 0; k < Ny; k++) {
                {
                    IPG_PROFILE_SCOPE("initialization.wilson_random");
                    drawGaussians();
                }
                for (std::size_t t = 0; t < nTargets; ++t) {
                std::vector<Matrix> &Ut = nTargets > 1 ? others[t] : U;
                {
                    IPG_PROFILE_SCOPE("initialization.wilson_random");
                    scaleColorCharge(colorChargeScales[t]);
                }

                fft_.fftnComplexArray(
                    rhoACoeff.data(), rhoACoeff.data(), nn, 1, Nc2m1);

                {
                    IPG_PROFILE_SCOPE("initialization.wilson_Poisson");
                    applyMomentumKernel();
                }

                fft_.fftnComplexArray(
                    rhoACoeff.data(), rhoACoeff.data(), nn, -1, Nc2m1);

                {
                    IPG_PROFILE_SCOPE("initialization.wilson_exponent");
#pragma omp parallel
                    {
                        std::vector<double> in(Nc2m1, 0.);
                        Matrix temp(1.);
                        Matrix tempNew(0.);

#pragma omp for
                        for (int pos = 0; pos < sites; pos++) {
                            for (int aa = 0; aa < Nc2m1; aa++) {
                                // fromAlgebraExponent calculates
                                // exp(i in[a] t[a]), so multiply by -1 (not
                                // -i).
                                in[aa] = -(rhoACoeff[aa][pos]).real();
                            }
                            tempNew = Matrix::fromAlgebraExponent(in);
                            temp = tempNew * Ut[pos];
                            Ut[pos] = temp;
                        }
                    }
                }
                }  // targets
            }
            for (std::size_t t = 0; t < nTargets; ++t) {
                if (nTargets > 1) U = others[t];
                if (done) done(t, nucleus);
            }
        };

    buildNucleusWilsonLines(targetScalesA, lat->U, NucleusRole::Projectile);
    buildNucleusWilsonLines(targetScalesB, lat->U2, NucleusRole::Target);
}

void Init::setV(Lattice *lat, Parameters *param, Random *random) {
    IPG_PROFILE_SCOPE("initialization.wilson_lines");
    messager_.info("[Init::setV]: Setting Wilson lines ...");
    buildWilsonLines(lat, param, random, {1.}, nullptr);


    if (param->output.writeWilsonLineSnapshot) {
        WilsonLineIO().writeTrainingData(lat, param);
    }

    // output U
    if (param->wilsonLines.writeWilsonLines > 0
        && (param->jimwlk.saveSnapshots || !param->jimwlk.enabled)) {
        WilsonLineIO io;
        io.write(
            lat, param, NucleusRole::Projectile,
            param->initialX(NucleusRole::Projectile));
        io.write(
            lat, param, NucleusRole::Target,
            param->initialX(NucleusRole::Target));
    }
    writeGeometry(lat, param);

    messager_ << "[Init::setV]: Wilson lines V_A and V_B set on rank "
              << param->run.MPIRank << ". ";
    messager_.flush("info");
}

bool Init::sampleCollision(
    Lattice *lat, Parameters *param, Random *random, Glauber *glauber,
    bool resampleNuclei, int maxConfigurations, int maxLatticeRejections) {
    // Read nuclei at a fixed impact parameter and reaction plane (e.g. the
    // CYM slices of a 3+1D event, which must all use the same geometry): the
    // lattice quantities depend only on the nuclei, b and phi_RP, so a
    // collision rejected on the lattice would be rejected again in every
    // further attempt. One attempt is enough (before, 1000 identical attempts
    // took ~10 min for a grazing event's slice without Q_s,min > 0).
    if (!resampleNuclei && param->collision.bMin == param->collision.bMax
        && !param->collision.rotateReactionPlane) {
        maxLatticeRejections = 1;
    }
    int latticeRejections = 0;
    for (int attempt = 1; attempt <= maxConfigurations; attempt++) {
        param->event.success = 0;
        if (resampleNuclei) sampleTA(param, random, glauber);
        collisionGeometry_.sampleImpactParameter(param, random);
        // the wounded nucleons only need the nucleon positions: reject
        // configurations without a collision before the lattice work
        const WoundedNucleons wounded =
            collisionGeometry_.determineNpartAndNcoll(param, random);
        if (!wounded.accepted || wounded.Npart < 2) continue;
        if (resampleNuclei) setColorChargeDensity(lat, param, random, glauber);
        collisionGeometry_.computeLatticeQuantities(lat, param, wounded);
        if (param->event.success) {
            messager_ << "[Init::sampleCollision]: collision accepted after "
                      << attempt << " attempts.";
            messager_.flush("info");
            return true;
        }
        if (++latticeRejections >= maxLatticeRejections) {
            messager_ << "[Init::sampleCollision]: " << latticeRejections
                      << " of " << attempt
                      << " attempts had wounded nucleons but were rejected "
                         "on the lattice (no overlap region, no physical "
                         "Q_s, or Q_s,min^2 S_T below minimumQs2ST = "
                      << param->colorCharge.minimumQs2ST
                      << "); check bMin, bMax and minimumQs2ST.";
            messager_.flush("error");
            return false;
        }
    }
    messager_ << "[Init::sampleCollision]: no collision accepted in "
              << maxConfigurations
              << " attempts; check bMin and bMax (whether the nuclei can "
                 "overlap), useFixedNpart (whether it can be reached) and "
                 "minimumQs2ST.";
    messager_.flush("error");
    return false;
}

void Init::init(
    Lattice *lat, Parameters *param, Random *random, Glauber *glauber,
    InitializationMethod init_method) {
    random_ptr_ = random;

    messager_.info("[Init::init]: Initializing fields ... ");

    if (!param->collision.useNucleus) {
        // No real collision geometry in the constant-g^2mu case: skip
        // sampleImpactParameter() entirely, but still give b/phi_RP the
        // same defaults it would have produced.
        param->event.b = 0.;
        param->event.phiRP = 0.;
        param->event.success = 1;
    } else {
        readQsTable(param->colorCharge.nucleusQsTableFileName);
    }

    // The configuration files are only used with nucleonPositionsFromFile;
    // don't require them to exist for Woods-Saxon sampling.
    if (param->collision.useNucleus && param->nucleus.nucleonPositionsFromFile
        && init_method == InitializationMethod::SampleColorCharges) {
        nucleusSampler_.readConfigurations(param, glauber, random);
    }

    // a collision is needed for the evolution; without it the Wilson lines
    // of the two nuclei are independent
    const bool collide =
        param->collision.useNucleus && param->evolution.runEvolution;
    if (init_method == InitializationMethod::ReadWlineBinary
        or init_method == InitializationMethod::ReadWlineText) {
        // to read Wilson lines from file, with their nuclei's geometry so
        // that they are collided like sampled ones
        WilsonLineIO().read(
            lat, param,
            (init_method == InitializationMethod::ReadWlineBinary) ? 2 : 1);
        // (the geometry files are not written again: a run that writes the
        // Wilson lines it read, e.g. after JIMWLK, uses the same names)
        if (param->collision.useNucleus) {
            readGeometry(lat, param);
            reportColorChargeResolution(lat, param);
        }
        // the nuclei are given: only the impact parameter can be redrawn
        if (collide
            && !sampleCollision(
                lat, param, random, glauber, /*resampleNuclei=*/false)) {
            exit(1);
        }
    } else {
        // to generate your own Wilson lines
        if (collide) {
            // draw the nuclei together with the impact parameter until they
            // collide, before building their Wilson lines
            if (!sampleCollision(
                    lat, param, random, glauber, /*resampleNuclei=*/true)) {
                exit(1);
            }
        } else {
            if (param->collision.useNucleus) {
                // populate the lists nucleusA_ and nucleusB_ with position
                // data
                sampleTA(param, random, glauber);
            }
            setColorChargeDensity(lat, param, random, glauber);
        }
        reportColorChargeResolution(lat, param);
        // sample color charges and find Wilson lines V_A and V_B; with
        // colorChargeSeed, the color charges come from their own stream, so
        // that they can be varied at a fixed geometry (issue #127)
        if (param->random.colorChargeSeed >= 0) {
            Random colorChargeRandom;
            colorChargeRandom.init_genrand64(colorChargeRandomSeed(
                param->random.colorChargeSeed, param->event.eventId));
            setV(lat, param, &colorChargeRandom);
        } else {
            setV(lat, param, random);
        }
    }
}

void Init::initRatios(
    Lattice *lat, const std::vector<Parameters *> &params, Random *random,
    Glauber *glauber) {
    // the events differ only in QsMuRatio (and where they write): g^2 mu^2 =
    // Q_s^2 / QsMuRatio^2 of the first, times (QsMuRatio_0 / QsMuRatio)^2
    Parameters *param = params.front();
    random_ptr_ = random;
    messager_ << "[Init::initRatios]: Wilson lines for " << params.size()
              << " values of QsMuRatio from the same nucleons and color "
                 "charges ...";
    messager_.flush("info");
    readQsTable(param->colorCharge.nucleusQsTableFileName);
    if (param->nucleus.nucleonPositionsFromFile) {
        nucleusSampler_.readConfigurations(param, glauber, random);
    }
    sampleTA(param, random, glauber);
    setColorChargeDensity(lat, param, random, glauber);
    reportColorChargeResolution(lat, param);
    const double q0 = param->colorCharge.QsMuRatio;
    std::vector<double> factors;
    for (const Parameters *p : params) {
        const double r = q0 / p->colorCharge.QsMuRatio;
        factors.push_back(r * r);
    }
    const auto write = [&](std::size_t t, NucleusRole nucleus) {
        WilsonLineIO().write(
            lat, params[t], nucleus, params[t]->initialX(nucleus));
    };
    {
        IPG_PROFILE_SCOPE("initialization.wilson_lines");
        if (param->random.colorChargeSeed >= 0) {
            Random colorChargeRandom;
            colorChargeRandom.init_genrand64(colorChargeRandomSeed(
                param->random.colorChargeSeed, param->event.eventId));
            buildWilsonLines(lat, param, &colorChargeRandom, factors, write);
        } else {
            buildWilsonLines(lat, param, random, factors, write);
        }
    }
    // the geometry files, with the color charges of each event
    const int cells = param->lattice.size * param->lattice.size;
    std::vector<double> g2mu2A(cells), g2mu2B(cells);
    for (int pos = 0; pos < cells; pos++) {
        g2mu2A[pos] = lat->cells[pos]->getg2mu2A();
        g2mu2B[pos] = lat->cells[pos]->getg2mu2B();
    }
    for (std::size_t t = 0; t < params.size(); ++t) {
        for (int pos = 0; pos < cells; pos++) {
            lat->cells[pos]->setg2mu2A(
                factors[t] == 1. ? g2mu2A[pos] : g2mu2A[pos] * factors[t]);
            lat->cells[pos]->setg2mu2B(
                factors[t] == 1. ? g2mu2B[pos] : g2mu2B[pos] * factors[t]);
        }
        writeGeometry(lat, params[t]);
    }
    for (int pos = 0; pos < cells; pos++) {
        lat->cells[pos]->setg2mu2A(g2mu2A[pos]);
        lat->cells[pos]->setg2mu2B(g2mu2B[pos]);
    }
    messager_ << "[Init::initRatios]: Wilson lines V_A and V_B of "
              << params.size() << " events written.";
    messager_.flush("info");
}

double Init::medianG2muA(std::vector<double> g2mu2, double g) {
    // the weight (g^2 mu)^2 grows with g^2 mu a = g sqrt(g2mu2), so the
    // median is where the sorted weights reach half of their sum
    std::sort(g2mu2.begin(), g2mu2.end());
    double total = 0.;
    for (const double weight : g2mu2) total += weight;
    if (!(total > 0.)) return 0.;
    double sum = 0.;
    for (const double weight : g2mu2) {
        sum += weight;
        if (sum >= 0.5 * total) return g * sqrt(weight);
    }
    return g * sqrt(g2mu2.back());
}

double Init::nucleiMedianG2muA(Lattice *lat, Parameters *param) {
    const int cells = param->lattice.size * param->lattice.size;
    std::vector<double> g2mu2;
    g2mu2.reserve(2 * cells);
    for (int pos = 0; pos < cells; pos++) {
        g2mu2.push_back(lat->cells[pos]->getg2mu2A());
        g2mu2.push_back(lat->cells[pos]->getg2mu2B());
    }
    return medianG2muA(std::move(g2mu2), param->coupling.g);
}

void Init::reportColorChargeResolution(Lattice *lat, Parameters *param) {
    const double median = nucleiMedianG2muA(lat, param);
    if (median <= 0.) return;
    const double a = param->lattice.L / param->lattice.size;  // fm
    messager_ << "[Init::init]: median g^2 mu a = " << median
              << " (g^2 mu = " << median * hbarc / a << " GeV, a = " << a
              << " fm), weighted with (g^2 mu)^2";
    // the color charges are those of the initial condition
    if (param->jimwlk.enabled) messager_ << ", before the JIMWLK evolution";
    messager_.flush("info");
    if (median > 1.) {
        messager_ << "[Init::init]: the lattice does not resolve the "
                     "color-charge density: the median g^2 mu a is "
                  << median
                  << " > 1. The gluon multiplicity converges in the lattice "
                     "spacing only for g^2 mu a below about 1, the energy "
                     "more slowly, and the JIMWLK evolution raises the "
                     "required resolution further. Use a smaller lattice "
                     "spacing (size, L); see the README.";
        messager_.flush("warning");
    }
}

void Init::writeGeometry(Lattice *lat, Parameters *param) {
    // with every event whose Wilson lines are written, so that they can be
    // read back and collided like sampled ones
    if (param->wilsonLines.writeWilsonLines == 0
        || !param->wilsonLines.writeGeometry || !param->collision.useNucleus) {
        return;
    }
    WilsonLineIO io;
    io.writeGeometry(lat, param, NucleusRole::Projectile, nucleusA_);
    io.writeGeometry(lat, param, NucleusRole::Target, nucleusB_);
}

void Init::readGeometry(Lattice *lat, Parameters *param) {
    WilsonLineIO io;
    NucleusGeometry projectile =
        io.readGeometry(lat, param, NucleusRole::Projectile);
    NucleusGeometry target = io.readGeometry(lat, param, NucleusRole::Target);
    // the color-charge maps were built with this ratio, which a posterior
    // parameter set may have chosen for the event
    if (!PhysConst::isClose(projectile.QsMuRatio, target.QsMuRatio)) {
        messager_ << "[Init::readGeometry]: the geometry files of the "
                     "projectile and the target were written with different "
                     "QsMuRatio ("
                  << projectile.QsMuRatio << ", " << target.QsMuRatio
                  << "). Exiting.";
        messager_.flush("error");
        exit(1);
    }
    param->colorCharge.QsMuRatio = projectile.QsMuRatio;
    // move-assign: collisionGeometry_ keeps referring to these vectors
    nucleusA_ = std::move(projectile.nucleons);
    nucleusB_ = std::move(target.nucleons);
}

void Init::shiftFieldsWithImpactParameter(Lattice *lat, Parameters *param) {
    messager_.info(
        "[Init::shiftFieldsWithImpactParameter]: Shifting fields with impact "
        "parameter...");
    const double b = param->event.b;
    const double phiRP = param->event.phiRP;
    messager_ << "[Init::shiftFieldsWithImpactParameter]: b = " << b
              << " fm, phi_RP = " << phiRP;
    messager_.flush("info");

    const int N = param->lattice.size;
    BufferLattice lat_tmp(param->lattice.size);
    for (int ipos = 0; ipos < N * N; ipos++) {
        lat_tmp.buffer1[ipos] = lat->U[ipos];
        lat_tmp.buffer2[ipos] = lat->U2[ipos];
    }

    const double a = param->lattice.L / N;  // lattice spacing in fm
    const NucleusShifts shifts = CollisionGeometry::latticeShifts(b, phiRP, a);
    messager_ << "[Init::shiftFieldsWithImpactParameter]: shifting nucleus A "
                 "by ("
              << shifts.xA << ", " << shifts.yA << ") and nucleus B by ("
              << shifts.xB << ", " << shifts.yB << ") lattice sites";
    messager_.flush("info");
    for (int ipos = 0; ipos < N * N; ipos++) {
        int ix = lat->xFromPosition(ipos);
        int iy = lat->yFromPosition(ipos);

        // the cells of the unshifted nuclei that are moved to (ix, iy)
        int ixA = ix - shifts.xA;
        int iyA = iy - shifts.yA;
        int ixB = ix - shifts.xB;
        int iyB = iy - shifts.yB;

        if (ixA < 0 || ixA >= N || iyA < 0 || iyA >= N) {
            lat->U[ipos] = one_;
        } else {
            int posA = lat->positionFromXY(ixA, iyA);
            lat->U[ipos] = lat_tmp.buffer1[posA];
        }
        if (ixB < 0 || ixB >= N || iyB < 0 || iyB >= N) {
            lat->U2[ipos] = one_;
        } else {
            int posB = lat->positionFromXY(ixB, iyB);
            lat->U2[ipos] = lat_tmp.buffer2[posB];
        }
    }
}
