//
// ClosedOrbitFinder
//   The arithmetic of the closed orbit search on a RING: a linear solve, Newton's method on the
//   one-turn map, the landing on a plane and the optics read from the transfer matrices.
//
#include "Algorithms/ClosedOrbitFinder.h"

#include "Physics/Physics.h"
#include "Utilities/OpalException.h"

#include <limits>
#include <sstream>

namespace closed_orbit {
    namespace {
        constexpr unsigned maxIterations = 20;
        constexpr unsigned maxHalvings   = 20;
        constexpr double notANumber      = std::numeric_limits<double>::quiet_NaN();

        double largest(const Vector4& v) {
            double result = 0.0;
            for (const double value : v)
                result = std::max(result, std::abs(value));
            return result;
        }

        std::string text(const Vector4& v) {
            std::ostringstream out;
            out.precision(10);
            out << "(" << v[0] << ", " << v[1] << ", " << v[2] << ", " << v[3] << ")";
            return out.str();
        }

        /// T(u) - u, or empty if the particle does not complete the turn.
        std::optional<Vector4> residual(const OneTurn& turn, const Vector4& u) {
            const std::optional<Vector4> end = turn(u);
            if (!end) return std::nullopt;
            Vector4 f;
            for (std::size_t i = 0; i < 4; ++i)
                f[i] = (*end)[i] - u[i];
            return f;
        }

        /// The one-turn matrix at @p u from central differences.
        Matrix4 oneTurnMatrix(const OneTurn& turn, const Vector4& u) {
            Matrix4 m{};
            for (std::size_t j = 0; j < 4; ++j) {
                Vector4 plus = u, minus = u;
                plus[j] += differenceStep;
                minus[j] -= differenceStep;
                const std::optional<Vector4> endPlus = turn(plus), endMinus = turn(minus);
                if (!endPlus || !endMinus) {
                    throw OpalException(
                            "closed_orbit::findFixedPoint",
                            "A particle 1e-6 off " + text(u) + " does not complete one turn.");
                }
                for (std::size_t i = 0; i < 4; ++i)
                    m[i][j] = ((*endPlus)[i] - (*endMinus)[i]) / (2.0 * differenceStep);
            }
            return m;
        }

        /// atan2(y, x) moved by a multiple of 2 pi to at least @p previous, allowing 1e-9 rad
        /// less for rounding.
        double unwrap(double y, double x, double previous) {
            double step = std::atan2(y, x) - previous;
            step -= Physics::two_pi * std::floor((step + 1e-9) / Physics::two_pi);
            return previous + step;
        }
    }  // namespace

    double findPlaneCrossing(
            const std::function<double(double)>& distance, const double dt,
            const double distanceAtStart, const double distanceAtEnd, const double tolerance) {
        double lower = 0.0, upper = dt;
        double h0 = 0.0, d0 = distanceAtStart, h1 = dt, d1 = distanceAtEnd;
        double best = dt, bestDistance = distanceAtEnd;
        for (int trial = 0; trial < 64 && !(std::abs(bestDistance) < tolerance); ++trial) {
            double h = h1 - d1 * (h1 - h0) / (d1 - d0);
            if (!(h > lower && h < upper)) h = 0.5 * (lower + upper);
            if (h <= lower || h >= upper) break;  // the interval cannot be split further
            const double d = distance(h);
            if (std::abs(d) < std::abs(bestDistance)) {
                best         = h;
                bestDistance = d;
            }
            if (d < 0.0) {
                lower = h;
            } else {
                upper = h;
            }
            h0 = h1;
            d0 = d1;
            h1 = h;
            d1 = d;
        }
        return best;
    }

    NewtonResult findFixedPoint(const OneTurn& turn, const Vector4& start) {
        Vector4 u                    = start;
        std::optional<Vector4> error = residual(turn, u);
        if (!error) {
            throw OpalException(
                    "closed_orbit::findFixedPoint",
                    "The particle at " + text(u) + " does not complete one turn.");
        }
        for (unsigned iteration = 0;; ++iteration) {
            if (largest(*error) < tolerance) return {u, iteration, largest(*error), true};
            if (iteration == maxIterations) {
                std::ostringstream message;
                message << "No closed orbit after " << maxIterations << " iterations; T(u) - u is "
                        << text(*error) << " at u = " << text(u) << ".";
                throw OpalException("closed_orbit::findFixedPoint", message.str());
            }

            Matrix4 a = oneTurnMatrix(turn, u);
            Vector4 b;
            for (std::size_t i = 0; i < 4; ++i) {
                a[i][i] -= 1.0;
                b[i] = -(*error)[i];
            }
            const std::optional<Vector4> step = solveLinear(a, b);
            if (!step) {
                throw OpalException(
                        "closed_orbit::findFixedPoint",
                        "M - I is singular at u = " + text(u)
                                + "; near a closed orbit this means a tune at an integer, so "
                                  "there is no single closed orbit.");
            }

            bool reduced = false;
            double scale = 1.0;
            for (unsigned halving = 0; halving <= maxHalvings && !reduced; ++halving) {
                Vector4 trial;
                for (std::size_t i = 0; i < 4; ++i)
                    trial[i] = u[i] + scale * (*step)[i];
                const std::optional<Vector4> trialError = residual(turn, trial);
                if (trialError && largest(*trialError) < largest(*error)) {
                    u       = trial;
                    error   = trialError;
                    reduced = true;
                }
                scale *= 0.5;
            }
            if (!reduced) {
                // The one-turn map jumps where a step crosses the end of a cut field map, so
                // T(u) - u may stop above the tolerance.
                if (largest(*error) < stalledTolerance) {
                    return {u, iteration + 1, largest(*error), false};
                }
                throw OpalException(
                        "closed_orbit::findFixedPoint",
                        "No step from u = " + text(u) + " reduces T(u) - u = " + text(*error)
                                + "; it does not get below 1e-6.");
            }
        }
    }

    Optics computeOptics(
            const std::vector<Matrix6>& matrices, const double turnTime, const double gamma) {
        // 1. Coupling, from M4: the x, a, y, b part of the one-turn matrix M.
        Optics optics;
        const Matrix6& m = matrices.back();
        Matrix4 m4;
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j)
                m4[i][j] = m[i][j];
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j)
                if ((i < 2) != (j < 2) && std::abs(m4[i][j]) > couplingLimit) optics.coupled = true;

        // 2. tau = 2 cos mu of both modes: the traces of the diagonal blocks of an uncoupled ring;
        // on a coupled ring the roots of tau^2 - c1 tau + c2 - 2 = 0, c1 = tr M4 = tau1 + tau2,
        // c2 = 2 + tau1 tau2. The modes are stable if |tau| <= 2.
        const double traceX = m4[0][0] + m4[1][1], traceY = m4[2][2] + m4[3][3];
        double trace = 0.0, traceOfSquare = 0.0;
        for (std::size_t i = 0; i < 4; ++i) {
            trace += m4[i][i];
            for (std::size_t k = 0; k < 4; ++k)
                traceOfSquare += m4[i][k] * m4[k][i];
        }
        const double c2           = 0.5 * (trace * trace - traceOfSquare);
        const double discriminant = trace * trace - 4.0 * (c2 - 2.0);
        std::array<double, 2> tau{notANumber, notANumber};
        if (!optics.coupled) {
            tau           = {traceX, traceY};
            optics.stable = std::abs(traceX) <= 2.0 && std::abs(traceY) <= 2.0;
        } else if (discriminant >= 0.0) {
            const double root = std::sqrt(discriminant);
            tau               = {0.5 * (trace + root), 0.5 * (trace - root)};
            if (std::abs(tau[1] - traceX) + std::abs(tau[0] - traceY)
                < std::abs(tau[0] - traceX) + std::abs(tau[1] - traceY)) {
                std::swap(tau[0], tau[1]);
            }
            optics.stable = std::abs(tau[0]) <= 2.0 && std::abs(tau[1]) <= 2.0;
        }

        // 3. and 4. Phase advance per turn mu, tune, and beta and alpha at the launch plane.
        optics.tunes     = {notANumber, notANumber};
        optics.fullTunes = {notANumber, notANumber};
        std::array<double, 2> beta0{notANumber, notANumber}, alpha0{notANumber, notANumber};
        for (std::size_t plane = 0; optics.stable && plane < 2; ++plane) {
            const std::size_t i = 2 * plane;
            double mu           = std::acos(std::clamp(0.5 * tau[plane], -1.0, 1.0));
            // acos gives mu in [0, pi]; M12 = beta sin mu with beta > 0 gives the sign of sin mu.
            if (m4[i][i + 1] < 0.0) mu = Physics::two_pi - mu;
            optics.tunes[plane] = mu / Physics::two_pi;
            if (!optics.coupled) {
                // The entries of M = I cos mu + J sin mu, J = (alpha, beta; -gamma, -alpha).
                const double sinMu = std::sin(mu);
                beta0[plane]       = m4[i][i + 1] / sinMu;
                alpha0[plane]      = (m4[i][i] - m4[i + 1][i + 1]) / (2.0 * sinMu);
            }
        }

        // 5. Dispersion at the launch plane: (I - M4) D0 = the delta column of M4. NaN if I - M4
        // is singular (a tune at an integer).
        Matrix4 a;
        Vector4 b;
        for (std::size_t i = 0; i < 4; ++i) {
            for (std::size_t j = 0; j < 4; ++j)
                a[i][j] = (i == j ? 1.0 : 0.0) - m4[i][j];
            b[i] = m[i][5];
        }
        const Vector4 dispersion0 =
                solveLinear(a, b).value_or(Vector4{notANumber, notANumber, notANumber, notANumber});

        // 6. Optics at each plane from its matrix R. beta = (R B0 R^T)_11 and
        // alpha = -(R B0 R^T)_12, with B0 = (beta0, -alpha0; -alpha0, gamma0) the matched beam at
        // the launch plane, written with gamma0 = (1 + alpha0^2) / beta0. With
        // cosine = R11 beta0 - R12 alpha0: R12 = sqrt(beta0 beta) sin(phase) and
        // cosine = sqrt(beta0 beta) cos(phase).
        std::array<double, 2> phase{0.0, 0.0};
        for (const Matrix6& r : matrices) {
            PlaneOptics plane;
            for (std::size_t p = 0; p < 2; ++p) {
                const std::size_t i = 2 * p;
                const double r11 = r[i][i], r12 = r[i][i + 1], r21 = r[i + 1][i],
                             r22    = r[i + 1][i + 1];
                const double cosine = r11 * beta0[p] - r12 * alpha0[p];
                plane.beta[p]       = (cosine * cosine + r12 * r12) / beta0[p];
                plane.alpha[p] =
                        -(cosine * (r21 * beta0[p] - r22 * alpha0[p]) + r12 * r22) / beta0[p];
                // The phase only grows along the ring, so add 2 pi where atan2 would fall.
                phase[p]       = unwrap(r12, cosine, phase[p]);
                plane.phase[p] = phase[p];
            }
            // D = R4 D0 + the delta column of R: the off-momentum closed orbit carried by R.
            for (std::size_t i = 0; i < 4; ++i) {
                plane.dispersion[i] = r[i][5];
                for (std::size_t j = 0; j < 4; ++j)
                    plane.dispersion[i] += r[i][j] * dispersion0[j];
            }
            optics.planes.push_back(plane);
        }
        for (std::size_t p = 0; p < 2; ++p)
            optics.fullTunes[p] = phase[p] / Physics::two_pi;

        // 7. The turn time of the closed orbit at momentum p0 (1 + delta), which starts at
        // D0 delta, changes by timePerDelta delta. M[4][5] alone would start that particle on
        // the closed orbit of p0, not on its own.
        double timePerDelta = m[4][5];
        for (std::size_t j = 0; j < 4; ++j)
            timePerDelta += m[4][j] * dispersion0[j];
        optics.slipFactor         = timePerDelta / turnTime;
        optics.momentumCompaction = optics.slipFactor + 1.0 / (gamma * gamma);
        return optics;
    }
}  // namespace closed_orbit
