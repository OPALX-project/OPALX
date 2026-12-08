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

    /**
     * @brief The straight segment one reference particle took last, the single-particle
     *        form of StraightPath.
     */
    struct Segment {
        /// State at its start (m and beta gamma).
        State start;
        /// Time at its start (s).
        double startTime = 0.0;
        /// Time at its end (s).
        double endTime = 0.0;
        /// Electric field at the particle in the middle of the step, in the units the
        /// FieldEvaluator returns; zero where there is none.
        Vector_t<double, 3> electricField = Vector_t<double, 3>(0.0);
        /// Magnetic field at the particle in the middle of the step, in the units the
        /// FieldEvaluator returns; zero where there is none.
        Vector_t<double, 3> magneticField = Vector_t<double, 3>(0.0);
        /// 0 if the particle's momentum is the one it really has at the start of the segment (the
        /// half drift before the kick), 1 if at its end (the half drift after the kick, and RK4).
        double momentumAt = 0.0;
    };

    /// Plane callback of a reference step: called for each straight segment the particle
    /// has taken, with the segment and the state at its end (lab frame, m and beta gamma). It may
    /// change @p end.
    using PlaneEvaluator = std::function<void(const Segment& segment, State& end)>;

    /// @throws std::invalid_argument unless dt is finite and nonzero and endTime is finite.
    inline void checkStep(double dt, double endTime) {
        if (!std::isfinite(dt) || dt == 0 || !std::isfinite(endTime))
            throw std::invalid_argument("Invalid TRACK reference step duration/time");
    }

    /** Advance a copy by one Boris step. The field callback is called once, at the midpoint
     * (R,P,t) after the first half push, and returns a material flag. A trial callback must have
     * no output or state side effects. No energy or section projection is applied.
     * @param planes If not empty, called after each half push with the segment it took and
     *        the fields the callback returned: from endTime - dt to endTime - dt/2, then, after
     *        the kick, to endTime. The field is taken at the position before the plane elements
     *        act; a change they make to the state after the first half push is what the kick
     *        acts on.
     */
    template <class Field>
    State advance(
            State state, double dt, double endTime, double mass, double charge, Field&& field,
            const PlaneEvaluator& planes = {}) {
        checkStep(dt, endTime);
        const BorisPusher pusher;
        const double scale = Physics::c * dt;
        Segment segment;
        segment.start = state;
        state.position /= scale;
        pusher.push(state.position, state.momentum, dt);
        state.position *= scale;
        Vector_t<double, 3> electric(0), magnetic(0);
        state.hitMaterial =
                field(state.position, state.momentum, endTime - 0.5 * dt, electric, magnetic);
        segment.startTime     = endTime - dt;
        segment.endTime       = endTime - 0.5 * dt;
        segment.electricField = electric;
        segment.magneticField = magnetic;
        segment.momentumAt    = 0.0;
        if (planes) planes(segment, state);
        pusher.kick(state.position, state.momentum, electric, magnetic, dt, mass, charge);
        segment.start = state;
        state.position /= scale;
        pusher.push(state.position, state.momentum, dt);
        state.position *= scale;
        segment.startTime  = endTime - 0.5 * dt;
        segment.endTime    = endTime;
        segment.momentumAt = 1.0;
        if (planes) planes(segment, state);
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
