#ifndef OPALX_COLLECTIVE_RK4_H
#define OPALX_COLLECTIVE_RK4_H

#include "OPALTypes.h"
#include "Physics/Physics.h"

#include <array>
#include <functional>
#include <vector>

namespace collective_rk4 {
    inline constexpr std::array stageTime{0.0, 0.5, 0.5, 1.0};
    inline constexpr std::array stageWeight{1.0 / 6, 1.0 / 3, 1.0 / 3, 1.0 / 6};

    struct State {
        Vector_t<double, 3> position;
        Vector_t<double, 3> momentum;
    };

    /// Position in metres and momentum p/(mc). E is in V/m, B in T, q in e, and mass in eV.
    KOKKOS_INLINE_FUNCTION State
    rate(const State& state, const Vector_t<double, 3>& e, const Vector_t<double, 3>& b,
         double charge, double mass) {
        const auto& p                      = state.momentum;
        const Vector_t<double, 3> velocity = (Physics::c / Kokkos::sqrt(1.0 + dot(p, p))) * p;
        const Vector_t<double, 3> force    = e + cross(velocity, b);
        return {velocity, (charge * Physics::c / mass) * force};
    }

    struct StageState {
        State initial;
        State sum;

        /// Accumulate one stage and construct either the next stage or the accepted endpoint.
        KOKKOS_INLINE_FUNCTION State
        advance(const State& slope, double duration, double weight, double nextFraction,
                bool last) {
            sum.position += weight * slope.position;
            sum.momentum += weight * slope.momentum;
            const double h     = last ? duration : nextFraction * duration;
            const auto& update = last ? sum : slope;
            return {initial.position + h * update.position, initial.momentum + h * update.momentum};
        }
    };

    struct ParticleStep {
        StageState stage;
        Vector_t<double, 3> selfE;
        Vector_t<double, 3> selfB;
    };

    /** Advance a bunch, restoring the initial self-field before each later stage.
     * The caller may refresh that field before adding stage-local external fields.
     * The Boolean selects
     * the first midpoint stage for monitor output. Particle ownership stays fixed during the step.
     */
    class Stepper {
    public:
        void advance(
                PartBunch_t& bunch, const std::function<void(double, bool)>& addExternalFields);

    private:
        std::vector<Kokkos::View<ParticleStep*>> scratch_m;
    };
}  // namespace collective_rk4

#endif
