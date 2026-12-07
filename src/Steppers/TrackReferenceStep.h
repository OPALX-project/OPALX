#ifndef OPALX_TRACK_REFERENCE_STEP_H
#define OPALX_TRACK_REFERENCE_STEP_H

#include <cmath>
#include <functional>
#include <stdexcept>
#include "OPALTypes.h"
#include "Steppers/BorisPusher.h"

/** Internal host-side TRACK transport, independent of particle storage.
 * Positions are metres, momenta P/(mc), times seconds, mass rest energy [eV],
 * and charge in proton-charge units. The advance preserves scaled-position
 * drift/kick/drift arithmetic.
 */
namespace track_reference {
    struct State {
        Vector_t<double, 3> position, momentum;
        bool hitMaterial = false;
    };

    /// Field callback of a reference step: adds E (V/m) and B (T) at position r, momentum p and
    /// time t, and returns whether r is in material.
    using FieldEvaluator = std::function<bool(
            const Vector_t<double, 3>& r, const Vector_t<double, 3>& p, double t,
            Vector_t<double, 3>& E, Vector_t<double, 3>& B)>;

    /// Plane callback of a reference step: called for each straight piece of path the particle
    /// has taken, with the state at its start and at its end (lab frame, m and beta gamma) and
    /// the times at both (s). It may change @p end.
    using PlaneEvaluator =
            std::function<void(const State& start, State& end, double startTime, double endTime)>;

    /// @throws std::invalid_argument unless dt is finite and nonzero and endTime is finite.
    inline void checkStep(double dt, double endTime) {
        if (!std::isfinite(dt) || dt == 0 || !std::isfinite(endTime))
            throw std::invalid_argument("Invalid TRACK reference step duration/time");
    }

    /** Advance a copy by one Boris step. The field callback receives the midpoint (R,P,t) and
     * returns a material flag. A trial callback must have no output or state side effects. No
     * energy or section projection is applied.
     * @param planes If not empty, called after each half push with the piece of path it took:
     *        from endTime - dt to endTime - dt/2, then, after the kick, to endTime. A change it
     *        makes to the state after the first half push is what the field and the kick see.
     */
    template <class Field>
    State advance(
            State state, double dt, double endTime, double mass, double charge, Field&& field,
            const PlaneEvaluator& planes = {}) {
        checkStep(dt, endTime);
        const BorisPusher pusher;
        const double scale = Physics::c * dt;
        const State before = state;
        state.position /= scale;
        pusher.push(state.position, state.momentum, dt);
        state.position *= scale;
        if (planes) planes(before, state, endTime - dt, endTime - 0.5 * dt);
        Vector_t<double, 3> electric(0), magnetic(0);
        state.hitMaterial =
                field(state.position, state.momentum, endTime - 0.5 * dt, electric, magnetic);
        pusher.kick(state.position, state.momentum, electric, magnetic, dt, mass, charge);
        const State mid = state;
        state.position /= scale;
        pusher.push(state.position, state.momentum, dt);
        state.position *= scale;
        if (planes) planes(mid, state, endTime - 0.5 * dt, endTime);
        return state;
    }

    /**
     * @brief The plane through the start position of a reference particle, normal to its start
     *        momentum. On a RING the reference counts a turn each time it passes the plane
     *        forward.
     * @note The plane is unbounded: an orbit that passes it forward twice per turn counts two
     *       turns.
     */
    struct LaunchPlane {
        Vector_t<double, 3> origin;  ///< Start position (m).
        Vector_t<double, 3> normal;  ///< Unit vector along the start momentum.

        /// @throws std::invalid_argument if @p momentum is zero.
        LaunchPlane(const Vector_t<double, 3>& position, const Vector_t<double, 3>& momentum)
            : origin(position), normal(momentum) {
            const double norm = euclidean_norm(momentum);
            if (!(norm > 0)) throw std::invalid_argument("A launch plane needs a nonzero momentum");
            normal /= norm;
        }

        /// Signed distance (m) of @p r from the plane, positive ahead of it.
        double distance(const Vector_t<double, 3>& r) const {
            const Vector_t<double, 3> offset = r - origin;
            return dot(offset, normal);
        }

        /**
         * @brief Whether a step from @p before to @p after passed the plane forward: it started
         *        behind the plane, ended on or ahead of it, and @p momentumAfter points ahead.
         *        A step that starts on the plane does not count, so a landing on the plane counts
         *        once.
         */
        bool passedForward(
                const Vector_t<double, 3>& before, const Vector_t<double, 3>& after,
                const Vector_t<double, 3>& momentumAfter) const {
            return distance(before) < 0 && distance(after) >= 0 && dot(momentumAfter, normal) > 0;
        }
    };

}  // namespace track_reference
#endif
