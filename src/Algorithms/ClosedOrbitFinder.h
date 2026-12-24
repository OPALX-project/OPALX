//
// ClosedOrbitFinder
//   The arithmetic of the closed orbit search on a RING: a linear solve, Newton's method on the
//   one-turn map, the landing on a plane and the optics read from the transfer matrices.
//   BunchReference::findClosedOrbits() tracks the particles.
//
#ifndef OPALX_CLOSED_ORBIT_FINDER_H
#define OPALX_CLOSED_ORBIT_FINDER_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace closed_orbit {
    template <std::size_t N>
    using Vector = std::array<double, N>;
    template <std::size_t N>
    using Matrix = std::array<std::array<double, N>, N>;

    /// Coordinates on a plane: x (m), a = px/p0, y (m), b = py/p0.
    using Vector4 = Vector<4>;
    using Matrix4 = Matrix<4>;
    /// Coordinates x, a, y, b, t (s) and delta = (|p| - p0)/p0.
    using Vector6 = Vector<6>;
    using Matrix6 = Matrix<6>;

    /// Step of the central differences: 1e-6 m in x and y, 1e-6 in a, b and delta.
    constexpr double differenceStep = 1e-6;
    /// The search has converged when every component of T(u) - u is below this (m or 1).
    constexpr double tolerance = 1e-10;
    /// If no Newton step reduces T(u) - u any more, the search still ends when every component
    /// is below this (m or 1).
    constexpr double stalledTolerance = 1e-6;
    /// Off-diagonal 2x2 blocks of the one-turn matrix below this count as uncoupled. Rounding alone
    /// gives entries up to about 6e-6 with 344000 steps per turn, more with more steps.
    constexpr double couplingLimit = 1e-4;

    /**
     * @brief Solve @p a x = @p b by Gaussian elimination with partial pivoting.
     * @return Empty if a pivot is not above 1e-9 times the largest entry of @p a (or is NaN).
     */
    template <std::size_t N>
    std::optional<Vector<N>> solveLinear(Matrix<N> a, Vector<N> b) {
        double scale = 0.0;
        for (const auto& row : a)
            for (const double entry : row)
                scale = std::max(scale, std::abs(entry));
        for (std::size_t k = 0; k < N; ++k) {
            std::size_t pivot = k;
            for (std::size_t i = k + 1; i < N; ++i)
                if (std::abs(a[i][k]) > std::abs(a[pivot][k])) pivot = i;
            if (!(std::abs(a[pivot][k]) > 1e-9 * scale)) return std::nullopt;
            std::swap(a[k], a[pivot]);
            std::swap(b[k], b[pivot]);
            for (std::size_t i = k + 1; i < N; ++i) {
                const double factor = a[i][k] / a[k][k];
                for (std::size_t j = k; j < N; ++j)
                    a[i][j] -= factor * a[k][j];
                b[i] -= factor * b[k];
            }
        }
        Vector<N> x{};
        for (std::size_t k = N; k-- > 0;) {
            double sum = b[k];
            for (std::size_t j = k + 1; j < N; ++j)
                sum -= a[k][j] * x[j];
            x[k] = sum / a[k][k];
        }
        return x;
    }

    /**
     * @brief The step h in (0, @p dt] after which a particle that starts behind a plane is on it.
     *
     * Secant method on the signed distance d(h) from the plane: start with the points h = 0 and
     * h = @p dt, then take the zero of the line through the two newest points. The interval in
     * which d changes sign is kept; a guess outside it is replaced by its middle. Stops when
     * |d| < @p tolerance, after 64 trial steps, or when the interval cannot be split further.
     * @param distance d(h) (m): the distance after a trial step of length h, positive ahead.
     * @param distanceAtStart d(0) (m), below 0.
     * @param distanceAtEnd d(@p dt) (m), at least 0.
     * @return The h with the smallest |d| found.
     */
    double findPlaneCrossing(
            const std::function<double(double)>& distance, double dt, double distanceAtStart,
            double distanceAtEnd, double tolerance);

    /// One turn of a particle that starts at u on the launch plane: its coordinates when it
    /// comes back to the plane, or empty if it does not come back.
    using OneTurn = std::function<std::optional<Vector4>(const Vector4& u)>;

    /// What findFixedPoint() returns.
    struct NewtonResult {
        Vector4 orbit;            ///< The closed orbit u*.
        unsigned iterations = 0;  ///< Newton iterations taken.
        double residual     = 0;  ///< Largest component of T(u*) - u*.
        /// The residual is below closed_orbit::tolerance; false if the search stalled below
        /// closed_orbit::stalledTolerance.
        bool converged = true;
    };

    /**
     * @brief Newton's method for T(u) = u, with T = @p turn.
     *
     * Each iteration takes the one-turn matrix M from central differences (8 turns) and solves
     * (M - I) du = u - T(u). The step du is halved, at most 20 times, until the largest component
     * of T(u) - u gets smaller. At most 20 iterations. The search ends when every component of
     * T(u) - u is below 1e-10, or when no halved step reduces it and it is below 1e-6: the
     * one-turn map jumps where a step crosses the end of a field map that is not zero there.
     * @param start The first guess.
     * @throws OpalException If the particle at @p start or one of the difference particles does
     *         not complete the turn, if M - I is singular (near a closed orbit: a tune at an
     *         integer), if no halved step reduces T(u) - u while it is 1e-6 or more, or after 20
     *         iterations.
     */
    NewtonResult findFixedPoint(const OneTurn& turn, const Vector4& start);

    /// Optics at one plane, from the matrix R from the launch plane to it.
    struct PlaneOptics {
        /// beta x and beta y (m). A matched beam of rms emittance eps has rms size
        /// sqrt(eps beta) here. NaN if unstable or coupled.
        std::array<double, 2> beta{};

        /// alpha x and alpha y = -(d beta / ds) / 2. Above 0 the matched beam gets smaller
        /// downstream, below 0 larger. NaN if unstable or coupled.
        std::array<double, 2> alpha{};

        /// Betatron phase advance from the launch plane, x and y (rad), counted on without
        /// jumps; at the last plane it is 2 pi times the full tune. NaN if unstable or coupled.
        std::array<double, 2> phase{};

        /// Dispersion: a particle with momentum p0 (1 + delta) has its closed orbit at the closed
        /// orbit plus delta times (Dx (m), Da, Dy (m), Db). NaN if a tune is an integer.
        Vector4 dispersion{};
    };

    /// The optics of a ring, from computeOptics().
    struct Optics {
        /// Small offsets from the closed orbit stay small: |2 cos mu| <= 2 for both modes.
        bool stable = false;

        /// The x and y motion mix: an entry of the off-diagonal 2x2 blocks of M is above 1e-6.
        bool coupled = false;

        /// Fractional tunes of the x-like and y-like modes, in [0, 1): the part of a betatron
        /// oscillation done in one turn, whole oscillations left out. NaN if unstable.
        std::array<double, 2> tunes{};

        /// Tunes with the whole oscillations: phase advance over one turn / 2 pi. NaN if unstable
        /// or coupled.
        std::array<double, 2> fullTunes{};

        /// eta = (dT/T0) / delta: relative change of the turn time per relative change of the
        /// momentum, each particle on its own closed orbit. 0 in an isochronous cyclotron.
        double slipFactor = 0;

        /// alpha_p = (dC/C) / delta = eta + 1/gamma^2: relative change of the closed orbit length
        /// per delta. The Lorentz factor at transition is 1/sqrt(alpha_p).
        double momentumCompaction = 0;

        /// One per matrix: the launch plane, each element entrance plane, the launch plane after
        /// one turn.
        std::vector<PlaneOptics> planes;
    };

    /**
     * @brief The optics of a ring from the transfer matrices from its launch plane.
     *
     * Coordinates are (x, a, y, b, t, delta). R is the matrix from the launch plane to a plane,
     * M the last one (one turn) and M4 its x, a, y, b part. Steps, numbered as in the body:
     *  1. Coupling: the ring is coupled if an entry of the off-diagonal 2x2 blocks of M4 (x to y
     *     or y to x) is above 1e-4.
     *  2. tau = 2 cos mu of each mode, mu its phase advance per turn. Uncoupled: the trace of its
     *     2x2 diagonal block. Coupled: the roots of tau^2 - c1 tau + c2 - 2 = 0, from the
     *     eigenvalues exp(+-i mu1), exp(+-i mu2) of M4: c1 = tr M4 = tau1 + tau2 and
     *     c2 = ((tr M4)^2 - tr(M4^2)) / 2 = 2 + tau1 tau2. The root closer to the trace of the x
     *     block goes to x. Stable if |tau| <= 2 for both modes.
     *  3. Tunes: mu = acos(tau / 2), replaced by 2 pi - mu if M12 (M34) < 0, because
     *     M12 = beta sin mu with beta > 0. tunes = mu / 2 pi.
     *  4. beta and alpha at the launch plane, uncoupled only: M = I cos mu + J sin mu with
     *     J = (alpha, beta; -gamma, -alpha), so beta0 = M12 / sin mu and
     *     alpha0 = (M11 - M22) / (2 sin mu).
     *  5. Dispersion at the launch plane: the closed orbit at momentum p0 (1 + delta) is D0 delta
     *     with (I - M4) D0 = the delta column of M4.
     *  6. At each plane: beta and alpha from the matched beam B0 = (beta0, -alpha0; -alpha0,
     *     gamma0) carried there as R B0 R^T; the phase advance atan2(R12, R11 beta0 - R12 alpha0),
     *     increased by 2 pi each time it would fall; the dispersion R4 D0 plus the delta column
     *     of R. fullTunes = the phase advance at the last plane / 2 pi.
     *  7. Slip factor: the closed orbit at p0 (1 + delta) starts at D0 delta, so its turn time
     *     changes by (M_t,x..b D0 + M_t,delta) delta; eta = that / (T0 delta).
     *     momentumCompaction = eta + 1/gamma^2.
     * @note fullTunes counts whole oscillations only if the phase advance between two
     *       neighbouring planes is below 2 pi.
     * @param matrices The 6x6 matrices (x, a, y, b, t, delta) from the launch plane to each plane;
     *        the first is the unit matrix, the last M.
     * @param turnTime Time of one turn on the closed orbit (s).
     * @param gamma Lorentz factor of the closed orbit.
     */
    Optics computeOptics(const std::vector<Matrix6>& matrices, double turnTime, double gamma);

    /// One row of the closed orbit output: a plane the closed orbit passes.
    struct PlaneRow {
        std::string name;   ///< The element whose entrance plane it is, or LAUNCH.
        double pathLength;  ///< Path length from the launch plane (m).
        double time;        ///< Time from the launch plane (s).
        Vector4 orbit;      ///< The closed orbit there, in the frame of the plane.
        Matrix6 matrix;     ///< The transfer matrix from the launch plane.
    };

    /// The matched beam of a BEAM MATCH: its sizes repeat after every turn.
    struct Match {
        std::array<double, 2> emittances{};  ///< Normalised rms emittances (m rad).
        double current     = 0;              ///< Current of the self field (A).
        double deltaSpread = 0;              ///< rms of delta = dp/p0 of the particles.
        /// With a current: Optics::fullTunes without the self field, and how often the beam sizes
        /// and the self field were worked out from each other.
        std::array<double, 2> bareTunes{};
        unsigned rounds = 0;
        /// One per row: the covariance of (x, a, y, b), dispersion included.
        std::vector<Matrix4> covariances;
    };

    /// The closed orbit of one beam.
    struct Result {
        NewtonResult newton;
        double momentum      = 0;  ///< p0 (beta gamma).
        double turnTime      = 0;  ///< T0 (s).
        double circumference = 0;  ///< Path length of one turn (m).
        /// Relative change of the momentum of the closed orbit over one turn.
        double momentumChange = 0;
        std::vector<PlaneRow> rows;  ///< The launch plane, the entrance planes, the launch plane.
        Optics optics;               ///< One PlaneOptics per row.
        /// Set if the beam has a MATCH. With a current, the matrices and the optics are those
        /// with the self field.
        std::optional<Match> match;
    };
}  // namespace closed_orbit

#endif  // OPALX_CLOSED_ORBIT_FINDER_H
