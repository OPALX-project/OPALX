#include <gtest/gtest.h>

#include "Attributes/Attributes.h"
#include "Ippl.h"
#include "PartBunch/PartBunch.h"
#include "Steppers/CollectiveRK4.h"
#include "Structure/Beam.h"
#include "Utilities/FieldEvaluationTime.h"
#include "Utility/Inform.h"

#include <array>
#include <cmath>
#include <vector>

namespace {
    class CollectiveRK4Test : public ::testing::Test {
    protected:
        static void SetUpTestSuite() {
            int argc    = 0;
            char** argv = nullptr;
            ippl::initialize(argc, argv);
            gmsg = new Inform(nullptr, -1);
        }

        static void TearDownTestSuite() {
            delete gmsg;
            gmsg = nullptr;
            ippl::finalize();
        }
    };

    TEST_F(CollectiveRK4Test, HoldsSelfFieldAndIntegratesOverEachParticlesDuration) {
        using Vector                       = Vector_t<double, 3>;
        constexpr double dt                = 2.0e-12;
        constexpr double selfEx            = 1.0e6;
        constexpr double externalAmplitude = 6.0e6;
        Beam beam;
        Attributes::setPredefinedString(*beam.findAttribute("PARTICLE"), "ELECTRON");
        beam.update();
        PartBunch_t bunch(
                {-2.0e-13}, {Physics::m_e}, {&beam},
                {3 * static_cast<std::size_t>(ippl::Comm->size())}, 1.0, "LF2",
                opalx::spacecharge::CartesianDomainConfig<double, 3>{});
        bunch.setdT(dt);
        bunch.setPcActive(0);
        const auto pc = bunch.getParticleContainer();
        pc->createParticles(3);
        Kokkos::deep_copy(pc->R.getView(), Vector(0.0));
        Kokkos::deep_copy(pc->P.getView(), Vector(0.0));
        Kokkos::deep_copy(pc->E.getView(), Vector(selfEx, 0.0, 0.0));
        Kokkos::deep_copy(pc->B.getView(), Vector(0.0));
        Kokkos::deep_copy(pc->InvalidMask.getView(), false);
        const std::array durations{dt, dt / 4, 0.0};
        auto times = pc->dt.getHostMirror();
        for (std::size_t i = 0; i < durations.size(); ++i)
            times(i) = durations[i];
        Kokkos::deep_copy(pc->dt.getView(), times);

        std::vector<double> sampledFractions;
        std::vector<bool> records;
        collective_rk4::Stepper stepper;
        stepper.advance(bunch, [&](double fraction, bool record) {
            sampledFractions.push_back(fraction);
            records.push_back(record);
            auto fields = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->E.getView());
            const opalx::FieldEvaluationTime time{0.0, dt, fraction, true};
            for (std::size_t i = 0; i < durations.size(); ++i) {
                EXPECT_DOUBLE_EQ(fields(i)[0], selfEx);
                const double s = time.at(durations[i]) / dt;
                fields(i)[0] += externalAmplitude * s * s * s;
            }
            Kokkos::deep_copy(pc->E.getView(), fields);
        });
        EXPECT_EQ(sampledFractions, (std::vector<double>{0.0, 0.5, 0.5, 1.0}));
        EXPECT_EQ(records, (std::vector<bool>{false, true, false, false}));

        const auto p = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->P.getView());
        const auto r = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
        const auto finishedDt =
                Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->dt.getView());
        const auto* ref = pc->getReference();
        // Integrate the cubic drive over the actual subinterval [birth, dt].
        for (std::size_t i = 0; i < durations.size(); ++i) {
            const double birth    = 1.0 - durations[i] / dt;
            const double mean     = (1.0 + birth + birth * birth + birth * birth * birth) / 4.0;
            const double expected = ref->getQ() * Physics::c / ref->getM()
                                    * (selfEx + externalAmplitude * mean) * durations[i];
            EXPECT_NEAR(p(i)[0], expected, 2.0e-14 * std::abs(expected));
            EXPECT_DOUBLE_EQ(finishedDt(i), dt);
        }
        EXPECT_DOUBLE_EQ(r(2)[0], 0.0);
    }
}  // namespace
