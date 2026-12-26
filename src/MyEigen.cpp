// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

#include "MyEigen.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "Instrumentation.h"
#include "PhysConst.h"
#include "RunningCoupling.h"
#include "gsl/gsl_complex.h"
#include "gsl/gsl_complex_math.h"
#include "gsl/gsl_eigen.h"

using PhysConst::hbarc;
using PhysConst::smallEps;

using std::endl;
using std::ofstream;
using std::string;
using std::stringstream;
using std::vector;

namespace {

/// Output stream buffer size used by openBufferedTextOutput(), chosen
/// to keep the hydro-text/raw-Tmunu writers' many small `<<` calls from
/// each hitting the OS individually.
const std::size_t kTextOutputBufferBytes = 4u * 1024u * 1024u;

/**
 * Opens a text output file with a caller-owned, oversized stream
 * buffer (see kTextOutputBufferBytes) installed before opening, so the
 * writer's many small insertions coalesce into few OS writes.
 * \param[out] output Stream to open; must not already be open.
 * \param[in,out] buffer Backing buffer for \p output's `streambuf`;
 * must outlive \p output.
 * \param[in] filename Path to open.
 * \throw std::runtime_error if the file can't be opened.
 */
void openBufferedTextOutput(
    ofstream &output, vector<char> &buffer, const string &filename) {
    output.rdbuf()->pubsetbuf(
        buffer.data(), static_cast<std::streamsize>(buffer.size()));
    output.open(filename.c_str(), std::ios::out);
    if (!output) {
        throw std::runtime_error("could not open output file " + filename);
    }
}

/**
 * Closes an output stream and checks the close succeeded. Works for
 * any `ofstream`, not just one opened via openBufferedTextOutput()
 * (used to close writeRawTmunu()'s binary stream too).
 * \param[in,out] output Stream to close.
 * \param[in] filename Path \p output was opened from, for the error
 * message.
 * \throw std::runtime_error if the stream is in a failed state after
 * closing.
 */
void closeBufferedTextOutput(ofstream &output, const string &filename) {
    output.close();
    if (!output) {
        throw std::runtime_error(
            "failed while writing output file " + filename);
    }
}

/**
 * Bilinearly interpolates per-cell values, given the four
 * surrounding-cell indices (`pos1`/`pos2` share the low-\f$y\f$ row,
 * `pos3`/`pos4` the high-\f$y\f$ row) and the fractional offsets
 * within that cell. Each pair counts as `0` when out of the lattice.
 * \param[in] pos1 Low-\f$x\f$, low-\f$y\f$ corner index.
 * \param[in] pos2 High-\f$x\f$, low-\f$y\f$ corner index.
 * \param[in] pos3 Low-\f$x\f$, high-\f$y\f$ corner index.
 * \param[in] pos4 High-\f$x\f$, high-\f$y\f$ corner index.
 * \param[in] N Lattice side length, used to range-check each index.
 * \param[in] fracx Fractional \f$x\f$ offset within the cell, `[0,1)`.
 * \param[in] fracy Fractional \f$y\f$ offset within the cell, `[0,1)`.
 * \param[in] valueAt Returns the value of the cell at a position.
 * \return The bilinearly interpolated value.
 */
template <typename ValueAt>
double interpolateCorners(
    int pos1, int pos2, int pos3, int pos4, int N, double fracx, double fracy,
    ValueAt valueAt) {
    double x1 = 0.;
    if (pos1 >= 0 && pos1 < N * N && pos2 >= 0 && pos2 < N * N) {
        x1 = (1. - fracx) * valueAt(pos1) + fracx * valueAt(pos2);
    }
    double x2 = 0.;
    if (pos3 >= 0 && pos3 < N * N && pos4 >= 0 && pos4 < N * N) {
        x2 = (1. - fracx) * valueAt(pos3) + fracx * valueAt(pos4);
    }
    return (1. - fracy) * x1 + fracy * x2;
}

/**
 * Bilinearly interpolates a per-cell scalar field, given the four
 * surrounding-cell indices (`pos1`/`pos2` share the low-\f$y\f$ row,
 * `pos3`/`pos4` the high-\f$y\f$ row) and the fractional offsets
 * within that cell. Each pair falls back to `0` when out of the
 * lattice, matching the historical behavior at the edges.
 * \param[in] lat Lattice to read from.
 * \param[in] pos1 Low-\f$x\f$, low-\f$y\f$ corner index (or out of
 * range).
 * \param[in] pos2 High-\f$x\f$, low-\f$y\f$ corner index (or out of
 * range).
 * \param[in] pos3 Low-\f$x\f$, high-\f$y\f$ corner index (or out of
 * range).
 * \param[in] pos4 High-\f$x\f$, high-\f$y\f$ corner index (or out of
 * range).
 * \param[in] N Lattice side length, used to range-check each index.
 * \param[in] fracx Fractional \f$x\f$ offset within the cell, `[0,1)`.
 * \param[in] fracy Fractional \f$y\f$ offset within the cell, `[0,1)`.
 * \param[in] getter Cell getter to sample at each corner.
 * \param[in] takeAbs If `true`, take each sampled value's absolute
 * value before blending -- replicates call sites that previously
 * wrapped each sample in `abs()` before blending (\c epsilon, \c
 * g2mu2A, \c g2mu2B).
 * \return The bilinearly interpolated value.
 */
double interpolateCellField(
    Lattice *lat, int pos1, int pos2, int pos3, int pos4, int N, double fracx,
    double fracy, double (Cell::*getter)() const, bool takeAbs = false) {
    return interpolateCorners(
        pos1, pos2, pos3, pos4, N, fracx, fracy, [&](int pos) {
            const double value = (lat->cells[pos]->*getter)();
            return takeAbs ? abs(value) : value;
        });
}

/**
 * Bilinearly interpolates the running-coupling factor to an output
 * point, like interpolateCellField() interpolates a cell field.
 * \param[in] coupling The factor of every lattice cell.
 * \param[in] pos1 Low-\f$x\f$, low-\f$y\f$ corner index.
 * \param[in] pos2 High-\f$x\f$, low-\f$y\f$ corner index.
 * \param[in] pos3 Low-\f$x\f$, high-\f$y\f$ corner index.
 * \param[in] pos4 High-\f$x\f$, high-\f$y\f$ corner index.
 * \param[in] N Lattice side length.
 * \param[in] fracx Fractional \f$x\f$ offset within the cell, `[0,1)`.
 * \param[in] fracy Fractional \f$y\f$ offset within the cell, `[0,1)`.
 * \return The interpolated factor, or `coupling.uniform` if the factor
 * is the same in every cell.
 */
double interpolateCouplingFactor(
    const CouplingFactor &coupling, int pos1, int pos2, int pos3, int pos4,
    int N, double fracx, double fracy) {
    if (coupling.perCell.empty()) return coupling.uniform;
    return interpolateCorners(
        pos1, pos2, pos3, pos4, N, fracx, fracy,
        [&](int pos) { return coupling.perCell[pos]; });
}

/**
 * The four lattice cells around an output point, and the point's
 * fractional offsets between them, for interpolateCellField() and
 * interpolateCouplingFactor().
 */
struct InterpolationStencil {
    /// Low-\f$x\f$, low-\f$y\f$ cell.
    int pos1;
    /// High-\f$x\f$, low-\f$y\f$ cell.
    int pos2;
    /// Low-\f$x\f$, high-\f$y\f$ cell.
    int pos3;
    /// High-\f$x\f$, high-\f$y\f$ cell.
    int pos4;
    /// Fractional \f$x\f$ offset from the low-\f$x\f$ cells, `[0,1)`.
    double fracx;
    /// Fractional \f$y\f$ offset from the low-\f$y\f$ cells, `[0,1)`.
    double fracy;
};

/**
 * Finds the cells around the output point \f$(x, y)\f$ for values
 * located at \f$-L/2 + a\,(i + \text{offset})\f$ along each axis:
 * `offset` 0 for values at the lattice sites (\f$g^2\mu^2\f$, the
 * running-coupling factor), 1/2 for values at the plaquette centers
 * (\f$T^{\mu\nu}\f$ and the \f$\epsilon\f$, \f$u^\mu\f$,
 * \f$\pi^{\mu\nu}\f$ obtained from it, see EnergyMomentumTensor). A
 * point before the first value takes the first value, a point after the
 * last one the last; on a periodic lattice (`useNucleus 0`) the values
 * continue across the edges instead, so such a point lies between the
 * last and the first value.
 * \param[in] lat Lattice, for its cell indices and boundaries.
 * \param[in] x Output point [fm].
 * \param[in] y Output point [fm].
 * \param[in] L Lattice size [fm].
 * \param[in] a Lattice spacing [fm].
 * \param[in] N Lattice side length.
 * \param[in] offset Position of the values within a cell, in units of
 * \p a.
 * \return The stencil.
 */
InterpolationStencil interpolationStencil(
    Lattice *lat, double x, double y, double L, double a, int N,
    double offset) {
    const bool periodic = lat->isPeriodic();
    auto axis = [&](double coordinate, int &low, int &high, double &frac) {
        const double shifted = coordinate - a * offset;
        low = static_cast<int>(floor((shifted + L / 2.) / a + 0.0000000001));
        frac = (shifted - (-L / 2. + a * low)) / a;
        if (periodic) {
            low = (low % N + N) % N;
            high = (low + 1) % N;
            return;
        }
        if (low < 0) {
            low = 0;
            frac = 0.;
        }
        high = (low < N - 1) ? low + 1 : low;
    };
    int xpos, xposUp, ypos, yposUp;
    InterpolationStencil stencil;
    axis(x, xpos, xposUp, stencil.fracx);
    axis(y, ypos, yposUp, stencil.fracy);
    stencil.pos1 = lat->positionFromXY(xpos, ypos);
    stencil.pos2 = lat->positionFromXY(xposUp, ypos);
    stencil.pos3 = lat->positionFromXY(xpos, yposUp);
    stencil.pos4 = lat->positionFromXY(xposUp, yposUp);
    return stencil;
}

/**
 * Whether the output point \f$(x, y)\f$ lies on the lattice, so the output
 * writers interpolate the fields there; points outside are written as
 * vacuum. A periodic lattice (`useNucleus 0`) covers
 * \f$-L/2 \le x < L/2\f$, so the edge at \f$-L/2\f$, lattice site 0, is
 * an ordinary point. On a clamped lattice the points on either edge are left
 * out, where the cells are the guard ring of EnergyMomentumTensor.
 * \param[in] lat Lattice, for its boundaries.
 * \param[in] x Output point [fm].
 * \param[in] y Output point [fm].
 * \param[in] L Lattice size [fm].
 * \return Whether the point is on the lattice.
 */
bool onOutputLattice(const Lattice *lat, double x, double y, double L) {
    if (lat->isPeriodic()) {
        return -L / 2. <= x && x < L / 2. && -L / 2. <= y && y < L / 2.;
    }
    return std::abs(x) < L / 2. && std::abs(y) < L / 2.;
}

/**
 * The cells of one Landau matching in which \f$T^\mu{}_\nu\f$ has no
 * timelike eigenvector: their number, their sum of \f$T^{\tau\tau}\f$,
 * and the one with the largest \f$T^{\tau\tau}\f$ (the lowest position
 * among equal values, so that the chosen cell does not depend on the
 * number of threads; the sum does, in its last bits).
 */
struct CellsWithoutFlow {
    /// The number of cells.
    int count = 0;
    /// Their sum of \f$T^{\tau\tau}\f$ [fm\f$^{-4}\f$].
    double ttautauSum = 0.;
    /// The position of the cell with the largest \f$T^{\tau\tau}\f$
    /// (`-1` if there is none).
    int largestPos = -1;
    /// Its \f$T^{\tau\tau}\f$ [fm\f$^{-4}\f$].
    double largestTtautau = 0.;

    /**
     * Records a candidate for the cell with the largest
     * \f$T^{\tau\tau}\f$.
     * \param[in] pos Flat cell index (`-1`: none, ignored).
     * \param[in] ttautau Its \f$T^{\tau\tau}\f$.
     */
    void consider(int pos, double ttautau) {
        if (pos < 0) return;
        if (largestPos < 0 || ttautau > largestTtautau
            || (ttautau == largestTtautau && pos < largestPos)) {
            largestPos = pos;
            largestTtautau = ttautau;
        }
    }

    /**
     * Adds a cell.
     * \param[in] pos Flat cell index.
     * \param[in] ttautau Its \f$T^{\tau\tau}\f$.
     */
    void add(int pos, double ttautau) {
        ++count;
        ttautauSum += ttautau;
        consider(pos, ttautau);
    }

    /**
     * Adds the cells of another thread.
     * \param[in] other The other thread's cells.
     */
    void merge(const CellsWithoutFlow &other) {
        count += other.count;
        ttautauSum += other.ttautauSum;
        consider(other.largestPos, other.largestTtautau);
    }
};

/**
 * Solves for the local flow velocity \f$u^\mu\f$ and energy density at
 * one lattice cell by diagonalizing the mixed tensor \f$T^\mu_\nu\f$
 * (Landau matching: find its timelike eigenvector, normalized under
 * the Milne metric with \f$u^\tau>0\f$; falls back to the local rest
 * frame \f$(1,0,0,0)\f$ if no such eigenvector is found, or if the
 * eigen-decomposition comes out complex away from the lattice edges),
 * then fills in that cell's \f$u^\mu\f$, \f$\epsilon\f$, and
 * \f$\pi^{\mu\nu}\f$ (the traceless part of \f$T^{\mu\nu}\f$ in that
 * rest frame).
 *
 * Reads only `lat->cells[pos]`'s \f$T^{\mu\nu}\f$ and writes only
 * `lat->cells[pos]`, so it is safe to call from an OpenMP-parallel loop
 * over \p pos with `eval_ws`/`evec_ws`/`w_ws` as thread-private GSL
 * workspace.
 * \param[in] lat Lattice to read from and write into.
 * \param[in] pos Flat cell index to solve.
 * \param[in] si Cell's \f$x\f$ index (for edge-proximity checks only).
 * \param[in] sj Cell's \f$y\f$ index (for edge-proximity checks only).
 * \param[in] N Lattice side length.
 * \param[in] it Current evolution time step.
 * \param[in] dtau Evolution time step [lattice units].
 * \param[in] a Lattice spacing [fm].
 * \param[in,out] eval_ws Thread-private GSL eigenvalue workspace.
 * \param[in,out] evec_ws Thread-private GSL eigenvector workspace.
 * \param[in,out] w_ws Thread-private GSL `gsl_eigen_nonsymmv`
 * workspace.
 * \param[in,out] averageux OpenMP reduction accumulator: running sum of
 * \f$u_x^2\epsilon\f$ across every cell a timelike eigenvector was
 * found for.
 * \param[in,out] averageuy OpenMP reduction accumulator: running sum of
 * \f$u_y^2\epsilon\f$.
 * \param[in,out] averageueta OpenMP reduction accumulator: running sum
 * of \f$(\tau u_\eta)^2\epsilon\f$.
 * \param[in,out] averageeps OpenMP reduction accumulator: running sum
 * of \f$\epsilon\f$.
 * \param[in,out] count OpenMP reduction accumulator: number of cells a
 * timelike eigenvector was found for.
 * \param[in,out] withoutFlow This thread's cells without a timelike
 * eigenvector.
 */
void solveFlowVelocityAtCell(
    Lattice *lat, int pos, int si, int sj, int N, int it, double dtau, double a,
    gsl_vector_complex *eval_ws, gsl_matrix_complex *evec_ws,
    gsl_eigen_nonsymmv_workspace *w_ws, double &averageux, double &averageuy,
    double &averageueta, double &averageeps, int &count,
    CellsWithoutFlow &withoutFlow) {
    // Flow velocity defaults to the local rest frame (0,0,0,1):
    // zero spatial flow, u^tau = 1. (See note in the serial
    // version: this also removes the old cross-cell carryover bug.)
    double ux = 0., uy = 0., ueta = 0., utau = 1.;
    double eps = 0.;
    int changeSign;
    int foundU;
    gsl_complex square;
    gsl_complex factor;
    gsl_complex euklidiansquare;
    gsl_complex z_aux;
    gsl_complex tau2;

    GSL_SET_COMPLEX(&square, 0, 0);
    // one upper, one lower index
    double data[] = {
        lat->cells[pos]->getTtautau(),
        -lat->cells[pos]->getTtaux(),
        -lat->cells[pos]->getTtauy(),
        -(it * dtau * a) * (it * dtau * a) * lat->cells[pos]->getTtaueta(),
        lat->cells[pos]->getTtaux(),
        -lat->cells[pos]->getTxx(),
        -lat->cells[pos]->getTxy(),
        -(it * dtau * a) * (it * dtau * a) * lat->cells[pos]->getTxeta(),
        lat->cells[pos]->getTtauy(),
        -lat->cells[pos]->getTxy(),
        -lat->cells[pos]->getTyy(),
        -(it * dtau * a) * (it * dtau * a) * lat->cells[pos]->getTyeta(),
        lat->cells[pos]->getTtaueta(),
        -lat->cells[pos]->getTxeta(),
        -lat->cells[pos]->getTyeta(),
        -(it * dtau * a) * (it * dtau * a) * lat->cells[pos]->getTetaeta()};

    gsl_matrix_view m = gsl_matrix_view_array(data, 4, 4);  // matrix

    gsl_vector_complex *eval = eval_ws;
    gsl_matrix_complex *evec = evec_ws;

    gsl_eigen_nonsymmv(
        &m.matrix, eval, evec,
        w_ws);  // solve for eigenvalues and eigenvectors (without
                // 'v' only compute eigenvalues)

    // set to 'zero'
    lat->cells[pos]->setEpsilon(lat->cells[pos]->getTtautau());
    lat->cells[pos]->setutau(1.);
    lat->cells[pos]->setux(0.);
    lat->cells[pos]->setuy(0.);
    lat->cells[pos]->setueta(0.);

    {  // output:
        int i;
        foundU = 0;
        for (i = 0; i < 4; i++) {
            gsl_complex eval_i = gsl_vector_complex_get(eval, i);
            gsl_vector_complex_view evec_i = gsl_matrix_complex_column(evec, i);

            GSL_SET_COMPLEX(&square, 0, 0);
            GSL_SET_COMPLEX(&tau2, a * it * dtau * a * it * dtau, 0);
            GSL_SET_COMPLEX(&euklidiansquare, 0, 0);

            for (int j = 0; j < 4; ++j) {
                gsl_complex z = gsl_vector_complex_get(&evec_i.vector, j);
                z_aux = gsl_complex_mul(tau2, z);
                euklidiansquare =
                    gsl_complex_add(euklidiansquare, gsl_complex_mul(z, z));

                if (j == 0)
                    square = gsl_complex_add(square, gsl_complex_mul(z, z));
                else if (j < 3)
                    square = gsl_complex_sub(square, gsl_complex_mul(z, z));
                else
                    square = gsl_complex_sub(square, gsl_complex_mul(z_aux, z));
            }

            GSL_SET_COMPLEX(
                &factor,
                sqrt(abs(GSL_REAL(euklidiansquare) / GSL_REAL(square))), 0);
            if (GSL_REAL(square) > 0) {
                eps = GSL_REAL(eval_i);
                // at least five sites from every edge (the lower edges
                // used to be left out only at site 0)
                if (abs(GSL_IMAG(eval_i)) > 0.001
                    && (lat->isPeriodic()
                        || (si >= 5 && sj >= 5 && si < N - 5 && sj < N - 5))) {
                    eps = lat->cells[pos]->getTtautau();
                }
            }

            GSL_SET_COMPLEX(&square, 0, 0);

            for (int j = 0; j < 4; ++j) {
                gsl_complex z = gsl_vector_complex_get(&evec_i.vector, j);
                z = gsl_complex_mul(z, factor);
                z_aux = gsl_complex_mul(tau2, z);

                if (j == 0)
                    square = gsl_complex_add(square, gsl_complex_mul(z, z));
                else if (j < 3)
                    square = gsl_complex_sub(square, gsl_complex_mul(z, z));
                else
                    square = gsl_complex_sub(square, gsl_complex_mul(z_aux, z));
            }
            changeSign = 0;
            // for the time-like eigenvector do the following (this
            // is the flow velocity)
            if (GSL_REAL(square) > 0) {
                foundU += 1;
                for (int j = 0; j < 4; ++j) {
                    gsl_complex z = gsl_vector_complex_get(&evec_i.vector, j);
                    z = gsl_complex_mul(z, factor);

                    if (j == 0 && GSL_REAL(z) < 0) {
                        changeSign = 1;
                        GSL_SET_COMPLEX(
                            &z, -1. * GSL_REAL(z), -1. * GSL_IMAG(z));
                    }

                    if (j > 0 && changeSign == 1) {
                        GSL_SET_COMPLEX(
                            &z, -1. * GSL_REAL(z), -1. * GSL_IMAG(z));
                    }

                    if (j == 0) {
                        if (eps > 0.1)
                            utau = GSL_REAL(z);
                        else
                            utau = 1.;
                    }
                    if (j == 1) {
                        if (eps > 0.1)
                            ux = GSL_REAL(z);
                        else
                            ux = 0.;
                    }
                    if (j == 2) {
                        if (eps > 0.1)
                            uy = GSL_REAL(z);
                        else
                            uy = 0.;
                    }
                    if (j == 3) {
                        if (eps > 0.1)
                            ueta = GSL_REAL(z);
                        else
                            ueta = 0.;
                    }
                    if (abs(GSL_IMAG(z)) > 0.001 && eps > 0.001
                        && (lat->isPeriodic()
                            || (si >= 10 && sj >= 10 && si < N - 10
                                && sj < N - 10))) {
                        utau = 1.;
                        ux = 0.;
                        uy = 0.;
                        ueta = 0.;
                        eps = lat->cells[pos]->getTtautau();
                    }
                }

                lat->cells[pos]->setutau(utau);
                lat->cells[pos]->setux(ux);
                lat->cells[pos]->setuy(uy);
                lat->cells[pos]->setueta(ueta);
                lat->cells[pos]->setEpsilon(eps);

                averageux += ux * ux * eps;
                averageuy += uy * uy * eps;
                averageueta +=
                    ueta * ueta * eps * it * dtau * a * it * dtau * a;
                averageeps += eps;

                count++;
            }
        }
    }

    // reported once per Landau matching, by solveFlowVelocity()
    if (foundU == 0) {
        withoutFlow.add(pos, lat->cells[pos]->getTtautau());
    }

    // compute pi^{\mu\nu}
    if (utau == 1 && ux == 0 && uy == 0 && ueta == 0) {
        lat->cells[pos]->setpitautau(0.);
        lat->cells[pos]->setpixx(0.);
        lat->cells[pos]->setpiyy(0.);
        lat->cells[pos]->setpietaeta(0.);

        lat->cells[pos]->setpitaux(0.);
        lat->cells[pos]->setpitauy(0.);
        lat->cells[pos]->setpitaueta(0.);

        lat->cells[pos]->setpixeta(0.);
        lat->cells[pos]->setpixy(0.);
        lat->cells[pos]->setpiyeta(0.);
    } else {
        lat->cells[pos]->setpitautau(
            lat->cells[pos]->getTtautau() - 4. / 3. * eps * utau * utau
            + eps / 3.);
        lat->cells[pos]->setpixx(
            lat->cells[pos]->getTxx() - 4. / 3. * eps * ux * ux - eps / 3.);
        lat->cells[pos]->setpiyy(
            lat->cells[pos]->getTyy() - 4. / 3. * eps * uy * uy - eps / 3.);
        lat->cells[pos]->setpietaeta(
            lat->cells[pos]->getTetaeta() - 4. / 3. * eps * ueta * ueta
            - eps / 3. / it / dtau / a / it / dtau / a);

        lat->cells[pos]->setpitaux(
            lat->cells[pos]->getTtaux() - 4. / 3. * eps * utau * ux);
        lat->cells[pos]->setpitauy(
            lat->cells[pos]->getTtauy() - 4. / 3. * eps * utau * uy);
        lat->cells[pos]->setpitaueta(
            lat->cells[pos]->getTtaueta() - 4. / 3. * eps * utau * ueta);

        lat->cells[pos]->setpixeta(
            lat->cells[pos]->getTxeta() - 4. / 3. * eps * ux * ueta);
        lat->cells[pos]->setpixy(
            lat->cells[pos]->getTxy() - 4. / 3. * eps * ux * uy);
        lat->cells[pos]->setpiyeta(
            lat->cells[pos]->getTyeta() - 4. / 3. * eps * uy * ueta);
    }
}

/**
 * Checks the host's byte order, since openTmunuBinaryOutput()'s format
 * is defined as little-endian.
 * \return `true` if this host is little-endian.
 */
bool littleEndianHost() {
    const std::uint16_t probe = 1;
    return *reinterpret_cast<const unsigned char *>(&probe) == 1;
}

/**
 * Writes a 32-bit unsigned integer in little-endian byte order,
 * regardless of host byte order.
 * \param[in,out] output Stream to write to.
 * \param[in] value Value to write.
 */
void writeUint32LittleEndian(ofstream &output, std::uint32_t value) {
    const unsigned char bytes[4] = {
        static_cast<unsigned char>(value & 0xffu),
        static_cast<unsigned char>((value >> 8) & 0xffu),
        static_cast<unsigned char>((value >> 16) & 0xffu),
        static_cast<unsigned char>((value >> 24) & 0xffu)};
    output.write(reinterpret_cast<const char *>(bytes), sizeof(bytes));
}

/**
 * Opens writeRawTmunu()'s binary output file and writes its header: an
 * 8-byte magic string, a little-endian `uint32` metadata length, then
 * a JSON metadata blob (format/version/dtype/shape/axis order/
 * component names/physical parameters) describing how to interpret the
 * per-cell rows that follow.
 * \param[out] output Stream to open; must not already be open.
 * \param[in] filename Path to open.
 * \param[in] hx Output grid size in \f$x\f$, recorded in the metadata.
 * \param[in] hy Output grid size in \f$y\f$, recorded in the metadata.
 * \param[in] heta Output grid size in \f$\eta\f$, recorded in the
 * metadata.
 * \param[in] tauFm Current proper time [fm/c], recorded in the
 * metadata.
 * \param[in] deta Output grid spacing in \f$\eta\f$, recorded in the
 * metadata.
 * \param[in] dxFm Output grid spacing in \f$x\f$/\f$y\f$ [fm], recorded
 * in the metadata.
 * \param[in] eventId Event identifier, recorded in the metadata.
 * \throw std::runtime_error if the host isn't little-endian, the file
 * can't be opened, the metadata is implausibly large, or the header
 * write fails.
 */
void openTmunuBinaryOutput(
    ofstream &output, const string &filename, int hx, int hy, int heta,
    double tauFm, double deta, double dxFm, int eventId) {
    if (!littleEndianHost()) {
        throw std::runtime_error(
            "binary Tmunu output currently requires a little-endian host");
    }
    output.open(
        filename.c_str(), std::ios::out | std::ios::binary | std::ios::trunc);
    if (!output) {
        throw std::runtime_error("could not open output file " + filename);
    }

    std::ostringstream metadata;
    metadata << std::setprecision(17) << "{\"format\":\"ipglasma-tmunu\","
             << "\"version\":1,"
             << "\"dtype\":\"<f4\","
             << "\"shape\":[" << hy << "," << hx << ",10],"
             << "\"axis_order\":[\"y\",\"x\",\"component\"],"
             << "\"components\":[\"T00\",\"Txx\",\"Tyy\","
                "\"tau2_Tetaeta\",\"neg_T0x\",\"neg_T0y\","
                "\"neg_tau_T0eta\",\"neg_Txy\",\"neg_tau_Tyeta\","
                "\"neg_tau_Txeta\"],"
             << "\"tau_fm\":" << tauFm << ","
             << "\"eta_points\":" << heta << ","
             << "\"deta\":" << deta << ","
             << "\"dx_fm\":" << dxFm << ","
             << "\"dy_fm\":" << dxFm << ","
             << "\"event_id\":" << eventId << "}";
    const string metadataText = metadata.str();
    if (metadataText.size() > 0xffffffffu) {
        throw std::runtime_error("binary Tmunu metadata is unexpectedly large");
    }

    static const char magic[8] = {'I', 'P', 'G', 'T', 'M', 'U', '0', '1'};
    output.write(magic, sizeof(magic));
    writeUint32LittleEndian(
        output, static_cast<std::uint32_t>(metadataText.size()));
    output.write(
        metadataText.data(), static_cast<std::streamsize>(metadataText.size()));
    if (!output) {
        throw std::runtime_error(
            "failed while writing Tmunu header " + filename);
    }
}

}  // namespace

//**************************************************************************
// MyEigen class.

void MyEigen::flowVelocity4D(
    Lattice *lat, Parameters *param, int it, bool finalFlag) {
    flowVelocity4DImpl(lat, param, it, finalFlag, false);
}

void MyEigen::writeTmunu4D(Lattice *lat, Parameters *param, int it) {
    flowVelocity4DImpl(lat, param, it, false, true);
}

std::vector<char> MyEigen::tmunuOutputCells(
    Lattice *lat, const Parameters *param) {
    const int N = param->lattice.size;
    const double L = param->lattice.L;
    const double a = L / N;  // lattice spacing in fm
    const int hx = param->output.sizeOutput;
    const double hL = param->output.LOutput;
    const double ha = hL / hx;  // output grid spacing in fm
    std::vector<char> cells(static_cast<std::size_t>(N) * N, 0);
    // the points and stencils of writeRawTmunu()
    for (int iy = 0; iy < hx; iy++) {
        for (int ix = 0; ix < hx; ix++) {
            const double x = -hL / 2. + ha * ix;
            const double y = -hL / 2. + ha * iy;
            if (!onOutputLattice(lat, x, y, L)) continue;
            const InterpolationStencil plaquette =
                interpolationStencil(lat, x, y, L, a, N, 0.5);
            for (const int pos :
                 {plaquette.pos1, plaquette.pos2, plaquette.pos3,
                  plaquette.pos4}) {
                cells[static_cast<std::size_t>(pos)] = 1;
            }
        }
    }
    return cells;
}

double MyEigen::writeHydroText(
    Lattice *lat, Parameters *param, int it, bool finalFlag, bool tmunuOnly,
    int N, double L, double a, double dtau, const CouplingFactor &coupling,
    int hx, int hy, int heta, double hL, double deta, double ha, double tau0) {
    double Etot = 0.;
    const bool writeText = param->output.writeHydro;
    // writeJazma() normalizes with Etot
    const bool needsEtot = writeText || param->output.writeJazma;
    if (tmunuOnly || !needsEtot) return Etot;

    IPG_PROFILE_SCOPE("output.hydro_text");
    string outputFilename;
    vector<char> outputBuffer;
    ofstream foutEps2;
    if (writeText) {
        stringstream streuH_name;
        if (finalFlag) {
            streuH_name << "epsilon-u-Hydro-TauHydro-" << param->event.eventId
                        << ".dat";
        } else {
            streuH_name << "epsilon-u-Hydro-t" << it * dtau * a << "-"
                        << param->event.eventId << ".dat";
        }
        outputFilename = streuH_name.str();
        outputBuffer.resize(kTextOutputBufferBytes);
        openBufferedTextOutput(foutEps2, outputBuffer, outputFilename);

        foutEps2 << "# dummy " << 1 << " etamax= " << heta << " xmax= " << hx
                 << " ymax= " << hy << " deta= " << deta << " dx= " << ha
                 << " dy= " << ha << " tau= " << tau0 << '\n';
    }

    int pos1, pos2, pos3, pos4;
    double fracx, fracy, x, y;
    double resultE, resultutau, resultux, resultuy, resultueta;
    double resultpi00, resultpi0x, resultpi0y, resultpi0eta;
    double resultpixy, resultpixeta, resultpiyeta, resultpixx, resultpiyy,
        resultpietaeta;
    double g2mu2A, g2mu2B;

    for (int ieta = 0; ieta < heta; ieta++)  // loop over all positions
    {
        for (int ix = 0; ix < hx; ix++)  // loop over all positions
        {
            for (int iy = 0; iy < hy; iy++) {
                x = -hL / 2. + ha * ix;
                y = -hL / 2. + ha * iy;

                if (std::abs(x) < (L / 2. - 0.5)
                    && std::abs(y) < (L / 2. - 0.5)) {
                    // the coupling factor and g^2 mu^2 are at the lattice
                    // sites, epsilon, u and pi (from T^{mu nu}) at the
                    // plaquette centers
                    const InterpolationStencil site =
                        interpolationStencil(lat, x, y, L, a, N, 0.);
                    const double gfactor = interpolateCouplingFactor(
                        coupling, site.pos1, site.pos2, site.pos3, site.pos4, N,
                        site.fracx, site.fracy);
                    g2mu2A = interpolateCellField(
                        lat, site.pos1, site.pos2, site.pos3, site.pos4, N,
                        site.fracx, site.fracy, &Cell::getg2mu2A, true);
                    g2mu2B = interpolateCellField(
                        lat, site.pos1, site.pos2, site.pos3, site.pos4, N,
                        site.fracx, site.fracy, &Cell::getg2mu2B, true);
                    const InterpolationStencil plaquette =
                        interpolationStencil(lat, x, y, L, a, N, 0.5);
                    pos1 = plaquette.pos1;
                    pos2 = plaquette.pos2;
                    pos3 = plaquette.pos3;
                    pos4 = plaquette.pos4;
                    fracx = plaquette.fracx;
                    fracy = plaquette.fracy;

                    // Note: the interpolated utau computed here would be
                    // immediately overwritten below by the u^mu
                    // normalization condition, so it is intentionally
                    // not interpolated at all.
                    resultE = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getEpsilon, true);
                    resultux = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getux);
                    resultuy = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getuy);
                    resultueta = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getueta);
                    resultpi00 = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getpitautau);
                    resultpi0x = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getpitaux);
                    resultpi0y = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getpitauy);
                    resultpi0eta = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getpitaueta);
                    resultpixy = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getpixy);
                    resultpixeta = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getpixeta);
                    resultpiyeta = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getpiyeta);
                    resultpixx = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getpixx);
                    resultpiyy = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getpiyy);
                    resultpietaeta = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getpietaeta);

                    resultutau = sqrt(
                        1. + resultux * resultux + resultuy * resultuy
                        + tau0 * tau0 * resultueta * resultueta);

                    Etot += abs(hbarc * resultE * gfactor) * ha * ha * it * dtau
                            * a;
                    if (!writeText) continue;
                    if (abs(hbarc * resultE * gfactor) > 0.0000000001) {
                        foutEps2 << -(heta - 1) / 2. * deta + deta * ieta << " "
                                 << x << " " << y << " "
                                 << abs(hbarc * resultE * gfactor) << " "
                                 << resultutau << " " << resultux << " "
                                 << resultuy << " " << resultueta << " "
                                 << resultpi00 * gfactor << " "
                                 << resultpi0x * gfactor << " "
                                 << resultpi0y * gfactor << " "
                                 << resultpi0eta * gfactor << " "
                                 << resultpixx * gfactor << " "
                                 << resultpixy * gfactor << " "
                                 << resultpixeta * gfactor << " "
                                 << resultpiyy * gfactor << " "
                                 << resultpiyeta * gfactor << " "
                                 << resultpietaeta * gfactor << '\n';
                    } else {
                        foutEps2 << -(heta - 1) / 2. * deta + deta * ieta << " "
                                 << x << " " << y << " " << 0. << " " << 1.
                                 << " " << 0. << " " << 0. << " " << 0. << " "
                                 << 0. << " " << 0. << " " << 0. << " " << 0.
                                 << " " << 0. << " " << 0. << " " << 0. << " "
                                 << 0. << " " << 0. << " " << 0. << '\n';
                    }
                } else if (writeText) {
                    foutEps2 << -(heta - 1) / 2. * deta + deta * ieta << " "
                             << x << " " << y << " " << 0. << " " << 1. << " "
                             << 0. << " " << 0. << " " << 0. << " " << 0. << " "
                             << 0. << " " << 0. << " " << 0. << " " << 0. << " "
                             << 0. << " " << 0. << " " << 0. << " " << 0. << " "
                             << 0. << '\n';
                }
            }
        }
        if (writeText) foutEps2 << '\n';
    }

    if (writeText) closeBufferedTextOutput(foutEps2, outputFilename);
    messager_ << "[MyEigen::flowVelocity4DImpl]: Etot = " << Etot << " GeV";
    messager_.flush("info");
    return Etot;
}

void MyEigen::writeRawTmunu(
    Lattice *lat, Parameters *param, int it, int N, double L, double a,
    double dtau, const CouplingFactor &coupling, int hx, int hy, int heta,
    double hL, double deta, double ha, double tau0) {
    if (!param->output.writeTmunu) return;

    double resultT00, resultT0x, resultT0y, resultT0eta, resultTxx, resultTxy;
    double resultTxeta, resultTyy, resultTyeta, resultTetaeta;
    const bool writeBinaryTmunu = param->output.writeTmunuBinary;
    stringstream strTmunu_name;
    strTmunu_name << "Tmunu-t" << it * dtau * a << "-" << param->event.eventId
                  << (writeBinaryTmunu ? ".ipgt" : ".dat");
    IPG_PROFILE_SCOPE(
        writeBinaryTmunu ? "output.tmunu_binary" : "output.tmunu_text");
    const string outputFilename = strTmunu_name.str();
    ofstream foutEps1;
    vector<char> outputBuffer;
    vector<float> binaryRow;
    if (writeBinaryTmunu) {
        openTmunuBinaryOutput(
            foutEps1, outputFilename, hx, hy, heta, tau0, deta, ha,
            param->event.eventId);
        binaryRow.resize(static_cast<std::size_t>(hx) * 10u);
    } else {
        outputBuffer.resize(kTextOutputBufferBytes);
        openBufferedTextOutput(foutEps1, outputBuffer, outputFilename);
        foutEps1 << "# dummy " << 1 << " etamax= " << heta << " xmax= " << hx
                 << " ymax= " << hy << " deta= " << deta << " dx= " << ha
                 << " dy= " << ha << '\n';
    }

    int pos1, pos2, pos3, pos4;
    double fracx, fracy, x, y;
    // loop over all positions
    for (int iy = 0; iy < hy; iy++) {
        for (int ix = 0; ix < hx; ix++) {
            x = -hL / 2. + ha * ix;
            y = -hL / 2. + ha * iy;
            if (onOutputLattice(lat, x, y, L)) {
                // the coupling factor is at the lattice sites, T^{mu nu} at
                // the plaquette centers
                const InterpolationStencil site =
                    interpolationStencil(lat, x, y, L, a, N, 0.);
                const double gfactor = interpolateCouplingFactor(
                    coupling, site.pos1, site.pos2, site.pos3, site.pos4, N,
                    site.fracx, site.fracy);
                const InterpolationStencil plaquette =
                    interpolationStencil(lat, x, y, L, a, N, 0.5);
                pos1 = plaquette.pos1;
                pos2 = plaquette.pos2;
                pos3 = plaquette.pos3;
                pos4 = plaquette.pos4;
                fracx = plaquette.fracx;
                fracy = plaquette.fracy;

                resultT00 = interpolateCellField(
                    lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                    &Cell::getTtautau);
                resultT0x = interpolateCellField(
                    lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                    &Cell::getTtaux);
                resultT0y = interpolateCellField(
                    lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                    &Cell::getTtauy);
                resultT0eta = interpolateCellField(
                    lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                    &Cell::getTtaueta);
                resultTxx = interpolateCellField(
                    lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                    &Cell::getTxx);
                resultTxy = interpolateCellField(
                    lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                    &Cell::getTxy);
                resultTxeta = interpolateCellField(
                    lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                    &Cell::getTxeta);
                resultTyy = interpolateCellField(
                    lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                    &Cell::getTyy);
                resultTyeta = interpolateCellField(
                    lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                    &Cell::getTyeta);
                resultTetaeta = interpolateCellField(
                    lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                    &Cell::getTetaeta);

                double values[10];
                if (resultT00 * gfactor * hbarc > smallEps) {
                    values[0] = resultT00 * gfactor * hbarc;
                    values[1] = resultTxx * gfactor * hbarc;
                    values[2] = resultTyy * gfactor * hbarc;
                    values[3] = tau0 * tau0 * resultTetaeta * gfactor * hbarc;
                    // the off-diagonal components with a flipped sign,
                    // the input format of KoMPoST (see OUTPUT.md)
                    values[4] = -resultT0x * gfactor * hbarc;
                    values[5] = -resultT0y * gfactor * hbarc;
                    values[6] = -tau0 * resultT0eta * gfactor * hbarc;
                    values[7] = -resultTxy * gfactor * hbarc;
                    values[8] = -tau0 * resultTyeta * gfactor * hbarc;
                    values[9] = -tau0 * resultTxeta * gfactor * hbarc;
                } else {
                    values[0] = smallEps;
                    values[1] = smallEps / 2.;
                    values[2] = smallEps / 2.;
                    for (int component = 3; component < 10; ++component) {
                        values[component] = 0.0;
                    }
                }
                if (writeBinaryTmunu) {
                    const std::size_t offset =
                        static_cast<std::size_t>(ix) * 10u;
                    for (int component = 0; component < 10; ++component) {
                        binaryRow[offset + component] =
                            static_cast<float>(values[component]);
                    }
                } else {
                    foutEps1 << ix << " " << iy;
                    for (int component = 0; component < 10; ++component) {
                        foutEps1 << " " << values[component];
                    }
                    foutEps1 << '\n';
                }
            } else {
                double values[10] = {
                    smallEps, smallEps / 2., smallEps / 2., 0.0, 0.0,
                    0.0,      0.0,           0.0,           0.0, 0.0};
                if (writeBinaryTmunu) {
                    const std::size_t offset =
                        static_cast<std::size_t>(ix) * 10u;
                    for (int component = 0; component < 10; ++component) {
                        binaryRow[offset + component] =
                            static_cast<float>(values[component]);
                    }
                } else {
                    foutEps1 << ix << " " << iy;
                    for (int component = 0; component < 10; ++component) {
                        foutEps1 << " " << values[component];
                    }
                    foutEps1 << '\n';
                }
            }
        }
        if (writeBinaryTmunu) {
            foutEps1.write(
                reinterpret_cast<const char *>(binaryRow.data()),
                static_cast<std::streamsize>(
                    binaryRow.size() * sizeof(binaryRow[0])));
        } else {
            foutEps1 << '\n';
        }
    }
    closeBufferedTextOutput(foutEps1, outputFilename);
}

void MyEigen::writeJazma(
    Lattice *lat, Parameters *param, int it, double Etot, int N, double L,
    double a, double dtau, int hx, int hy, int heta, double hL, double deta,
    double ha) {
    if (!param->output.writeJazma) return;

    int pos1, pos2, pos3, pos4;
    double fracx, fracy, x, y;
    double g2mu2A, g2mu2B;

    double Jaztot = 0.;
    // Jazma output:
    // compute sum first for normalization
    for (int ieta = 0; ieta < heta; ieta++)  // loop over all positions
    {
        for (int ix = 0; ix < hx; ix++)  // loop over all positions
        {
            for (int iy = 0; iy < hy; iy++) {
                x = -hL / 2. + ha * ix;
                y = -hL / 2. + ha * iy;

                if (onOutputLattice(lat, x, y, L)) {
                    // g^2 mu^2 is at the lattice sites
                    const InterpolationStencil site =
                        interpolationStencil(lat, x, y, L, a, N, 0.);
                    pos1 = site.pos1;
                    pos2 = site.pos2;
                    pos3 = site.pos3;
                    pos4 = site.pos4;
                    fracx = site.fracx;
                    fracy = site.fracy;

                    g2mu2A = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getg2mu2A, true);
                    g2mu2B = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getg2mu2B, true);

                    Jaztot += g2mu2A * g2mu2B * ha * ha * it * dtau
                              * a;  // same units as in Etot above
                }
            }
        }
    }

    stringstream strJaz_name;
    strJaz_name << "Jazma-Hydro-t" << it * dtau * a << "-"
                << param->event.eventId << ".dat";
    std::string Jaz_name;
    Jaz_name = strJaz_name.str();

    ofstream foutEps3(Jaz_name.c_str(), std::ios::out);

    foutEps3 << "# dummy " << 1 << " etamax= " << heta << " xmax= " << hx
             << " ymax= " << hy << " deta= " << deta << " dx= " << ha
             << " dy= " << ha << endl;

    for (int ieta = 0; ieta < heta; ieta++)  // loop over all positions
    {
        for (int ix = 0; ix < hx; ix++)  // loop over all positions
        {
            for (int iy = 0; iy < hy; iy++) {
                x = -hL / 2. + ha * ix;
                y = -hL / 2. + ha * iy;

                if (onOutputLattice(lat, x, y, L)) {
                    // g^2 mu^2 is at the lattice sites
                    const InterpolationStencil site =
                        interpolationStencil(lat, x, y, L, a, N, 0.);
                    pos1 = site.pos1;
                    pos2 = site.pos2;
                    pos3 = site.pos3;
                    pos4 = site.pos4;
                    fracx = site.fracx;
                    fracy = site.fracy;

                    g2mu2A = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getg2mu2A, true);
                    g2mu2B = interpolateCellField(
                        lat, pos1, pos2, pos3, pos4, N, fracx, fracy,
                        &Cell::getg2mu2B, true);

                    foutEps3 << -(heta - 1) / 2. * deta + deta * ieta << " "
                             << x << " " << y << " "
                             << g2mu2A * g2mu2B / Jaztot * Etot << " " << 1.
                             << " " << 0. << " " << 0. << " " << 0. << " " << 0.
                             << " " << 0. << " " << 0. << " " << 0. << " " << 0.
                             << " " << 0. << " " << 0. << " " << 0. << " " << 0.
                             << " " << 0. << endl;
                } else {
                    foutEps3 << -(heta - 1) / 2. * deta + deta * ieta << " "
                             << x << " " << y << " " << 0. << " " << 1. << " "
                             << 0. << " " << 0. << " " << 0. << " " << 0. << " "
                             << 0. << " " << 0. << " " << 0. << " " << 0. << " "
                             << 0. << " " << 0. << " " << 0. << " " << 0. << " "
                             << 0. << endl;
                }
            }
        }
    }
}

void MyEigen::solveFlowVelocity(Lattice *lat, Parameters *param, int it) {
    const int N = param->lattice.size;
    const double a = param->lattice.L / N;  // lattice spacing in fm
    const double dtau = param->run.dtau;
    double averageux = 0.;
    double averageuy = 0.;
    double averageueta = 0.;
    double averageeps = 0.;
    int count = 0;
    double ttautauSum = 0.;
    double ttautauMax = 0.;
    CellsWithoutFlow withoutFlow;

    // The per-cell flow-velocity solve is now independent across cells (the
    // velocity carryover that previously serialized it has been removed via
    // the rest-frame reset below), so it is parallelized over the lattice.
    // Each thread allocates its own GSL workspace/eigenvalue/eigenvector
    // objects once. All per-cell writes touch only cells[pos], so every
    // DATA-FILE output is bit-for-bit identical to the serial version
    // regardless of thread count. The four diagnostic averages, and the
    // share of T^tautau in the cells without a flow velocity (printed to
    // stdout only), use OpenMP reductions whose summation order differs
    // from serial, so those logged numbers may differ in their last bits --
    // no data file is affected.
#pragma omp parallel reduction(                                               \
        + : averageux, averageuy, averageueta, averageeps, count, ttautauSum) \
    reduction(max : ttautauMax)
    {
        gsl_vector_complex *eval_ws = gsl_vector_complex_alloc(4);
        gsl_matrix_complex *evec_ws = gsl_matrix_complex_alloc(4, 4);
        gsl_eigen_nonsymmv_workspace *w_ws = gsl_eigen_nonsymmv_alloc(4);
        CellsWithoutFlow threadWithoutFlow;

#pragma omp for
        for (int posLoop = 0; posLoop < N * N; posLoop++) {
            const int si = lat->xFromPosition(posLoop);
            const int sj = lat->yFromPosition(posLoop);
            const int pos = posLoop;
            ttautauSum += lat->cells[pos]->getTtautau();
            ttautauMax = std::max(ttautauMax, lat->cells[pos]->getTtautau());
            solveFlowVelocityAtCell(
                lat, pos, si, sj, N, it, dtau, a, eval_ws, evec_ws, w_ws,
                averageux, averageuy, averageueta, averageeps, count,
                threadWithoutFlow);
        }  // omp for over posLoop
#pragma omp critical(MyEigen_cellsWithoutFlow)
        withoutFlow.merge(threadWithoutFlow);

        gsl_eigen_nonsymmv_free(w_ws);
        gsl_vector_complex_free(eval_ws);
        gsl_matrix_complex_free(evec_ws);
    }  // omp parallel

    messager_ << "[MyEigen::solveFlowVelocity]: tau=" << it * dtau * a
              << " fm/c: average u^x=" << sqrt(averageux / averageeps)
              << ", average u^y=" << sqrt(averageuy / averageeps)
              << ", average tau*u^eta=" << sqrt(averageueta / averageeps);
    messager_.flush("info");

    // Cells without a timelike eigenvector are common in the dilute
    // periphery, and some of them can be dense (in a Pb+Pb event of the
    // example input at b = 7.5 fm, 1.3% of the cells with about 0.01% of
    // the energy, the densest with 12% of the largest T^tautau), so they
    // are reported in one line, with the T^tautau of the densest relative
    // to the largest one, and as a warning, with T^munu of the densest of
    // them, only if they carry more than 1% of the energy.
    if (withoutFlow.count > 0) {
        const double share =
            ttautauSum > 0. ? withoutFlow.ttautauSum / ttautauSum : 0.;
        const double densest =
            ttautauMax > 0. ? withoutFlow.largestTtautau / ttautauMax : 0.;
        messager_ << "[MyEigen::solveFlowVelocity]: tau=" << it * dtau * a
                  << " fm/c: no timelike eigenvector of T^mu_nu in "
                  << withoutFlow.count << " of " << N * N << " cells, with "
                  << 100. * share
                  << "% of the sum of T^tautau (the densest of them has "
                  << 100. * densest
                  << "% of the largest T^tautau); they are left at rest with "
                     "epsilon = T^tautau.";
        if (share > 0.01) {
            const int pos = withoutFlow.largestPos;
            const Cell &cell = *lat->cells[pos];
            messager_ << " The one with the largest T^tautau, at site ("
                      << lat->xFromPosition(pos) << ", "
                      << lat->yFromPosition(pos)
                      << "), has T^munu (in fm^-4; with eta indices in fm^-5 "
                         "and fm^-6):\n\n"
                      << cell.getTtautau() << " " << cell.getTtaux() << " "
                      << cell.getTtauy() << " " << cell.getTtaueta() << "\n"
                      << cell.getTtaux() << " " << cell.getTxx() << " "
                      << cell.getTxy() << " " << cell.getTxeta() << "\n"
                      << cell.getTtauy() << " " << cell.getTxy() << " "
                      << cell.getTyy() << " " << cell.getTyeta() << "\n"
                      << cell.getTtaueta() << " " << cell.getTxeta() << " "
                      << cell.getTyeta() << " " << cell.getTetaeta();
            messager_.flush("warning");
        } else {
            messager_.flush("info");
        }
    }
}

void MyEigen::flowVelocity4DImpl(
    Lattice *lat, Parameters *param, int it, bool finalFlag, bool tmunuOnly) {
    int N = param->lattice.size;
    double L = param->lattice.L;
    double a = L / N;  // lattice spacing in fm
    double dtau = param->run.dtau;

    if (!tmunuOnly) {
        solveFlowVelocity(lat, param, it);
    }

    // output for hydro
    if (!param->output.anyFieldOutput()) return;

    int hx = param->output.sizeOutput;
    int hy = hx;
    // the fields are boost invariant: one eta slice (the headers still
    // record etamax= 1 and deta= 0 for MUSIC)
    const int heta = 1;
    double hL = param->output.LOutput;
    const double deta = 0.;
    // the running-coupling factor of the gluon spectrum and the
    // eccentricity weights (issue #55)
    const CouplingFactor coupling = latticeCouplingFactor(lat, param);

    // a larger output grid leaves room for the hydrodynamic expansion (the
    // example input writes a 34 fm grid for its 30 fm lattice)
    if (hL > L) {
        messager_ << "[MyEigen::flowVelocity4DImpl]: the output grid (" << hL
                  << " fm) extends beyond the lattice (" << L
                  << " fm); it is vacuum outside the lattice.";
        messager_.flush("info");
    }

    double tau0 = it * dtau * a;
    double ha = hL / static_cast<double>(hx);

    const double Etot = writeHydroText(
        lat, param, it, finalFlag, tmunuOnly, N, L, a, dtau, coupling, hx, hy,
        heta, hL, deta, ha, tau0);
    writeRawTmunu(
        lat, param, it, N, L, a, dtau, coupling, hx, hy, heta, hL, deta, ha,
        tau0);
    if (tmunuOnly) return;
    writeJazma(lat, param, it, Etot, N, L, a, dtau, hx, hy, heta, hL, deta, ha);

    messager_.info("[MyEigen::flowVelocity4DImpl]: Wrote outputs");
    // done output for hydro
}
