#include "Steppers/CollectiveRK4.h"

#include "PartBunch/PartBunch.h"

namespace collective_rk4 {
    void Stepper::advance(
            PartBunch_t& bunch, const std::function<void(double, bool)>& addExternalFields) {
        const auto& containers = bunch.getParticleContainers();
        scratch_m.resize(containers.size());
        for (std::size_t ci = 0; ci < containers.size(); ++ci) {
            const auto& pc = containers[ci];
            if (!pc || !bunch.isPcActive(ci)) continue;
            auto& scratch    = scratch_m[ci];
            const auto count = pc->getLocalNum();
            if (scratch.extent(0) < count) {
                Kokkos::realloc(Kokkos::WithoutInitializing, scratch, count);
            }
            const auto steps = scratch;
            const auto r = pc->R.getView(), p = pc->P.getView();
            const auto e = pc->E.getView(), b = pc->B.getView();
            Kokkos::parallel_for(
                    "RK4 store step state", count, KOKKOS_LAMBDA(std::size_t i) {
                        const Vector_t<double, 3> zero(0.0);
                        steps(i) = {{{r(i), p(i)}, {zero, zero}}, e(i), b(i)};
                    });
        }

        for (std::size_t stage = 0; stage < stageTime.size(); ++stage) {
            if (stage != 0) {
                for (std::size_t ci = 0; ci < containers.size(); ++ci) {
                    const auto& pc = containers[ci];
                    if (!pc || !bunch.isPcActive(ci)) continue;
                    const auto steps = scratch_m[ci];
                    const auto e = pc->E.getView(), b = pc->B.getView();
                    Kokkos::parallel_for(
                            "RK4 restore self-field", pc->getLocalNum(),
                            KOKKOS_LAMBDA(std::size_t i) {
                                e(i) = steps(i).selfE;
                                b(i) = steps(i).selfB;
                            });
                }
            }
            addExternalFields(stageTime[stage], stage == 1);

            const bool last           = stage + 1 == stageTime.size();
            const double nextFraction = last ? 0.0 : stageTime[stage + 1];
            const double weight       = stageWeight[stage];
            for (std::size_t ci = 0; ci < containers.size(); ++ci) {
                const auto& pc = containers[ci];
                if (!pc || !bunch.isPcActive(ci)) continue;
                const auto steps = scratch_m[ci];
                const auto r = pc->R.getView(), p = pc->P.getView();
                const auto e = pc->E.getView(), b = pc->B.getView();
                const auto dt         = pc->dt.getView();
                const auto invalid    = pc->InvalidMask.getView();
                const auto& reference = *pc->getReference();
                const double charge = reference.getQ(), mass = reference.getM();
                Kokkos::parallel_for(
                        "RK4 advance stage", pc->getLocalNum(), KOKKOS_LAMBDA(std::size_t i) {
                            if (invalid(i) || dt(i) == 0.0) return;
                            const auto slope = rate({r(i), p(i)}, e(i), b(i), charge, mass);
                            const auto next  = steps(i).stage.advance(
                                    slope, dt(i), weight, nextFraction, last);
                            r(i) = next.position;
                            p(i) = next.momentum;
                        });
            }
            Kokkos::fence();
        }

        for (std::size_t ci = 0; ci < containers.size(); ++ci) {
            if (containers[ci] && bunch.isPcActive(ci)) containers[ci]->dt = bunch.getdT();
        }
    }
}  // namespace collective_rk4
