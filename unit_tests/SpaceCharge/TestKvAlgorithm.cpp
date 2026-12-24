//
// Tests of FIELDSOLVER TYPE=KV: the field of a long, evenly filled elliptical beam on every
// particle, for a beam that moves in any direction, and the beams it refuses.
//
#include <gtest/gtest.h>

#include "Ippl.h"

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "SpaceCharge/KV/KvGradient.h"
#include "SpaceCharge/SpaceChargeFactory.h"
#include "SpaceCharge/SpaceChargeSolver.h"
#include "Structure/Beam.h"
#include "Utilities/OpalException.h"
#include "VectorMath.h"

#include <cmath>
#include <memory>
#include <random>
#include <string>
#include <vector>

extern Inform* gmsg;

namespace opalx::spacecharge {
    namespace {
        using Vector = Vector_t<double, 3>;

        class KvAlgorithmTest : public ::testing::Test {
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

            /// @p beams beams of @p particle at PC = 0.1 GeV.
            static std::unique_ptr<PartBunch_t> makeBunch(
                    const std::string& particle, const size_t beams = 1, const bool spin = false) {
                const auto beam = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
                Attributes::setPredefinedString(*beam->findAttribute("PARTICLE"), particle);
                Attributes::setReal(*beam->findAttribute("PC"), 0.1);
                if (spin)
                    Attributes::setRealArray(*beam->findAttribute("POLARIZATION"), {0.0, 0.0, 1.0});
                return std::make_unique<PartBunch_t>(
                        std::vector(beams, opalx::test::bunchBeam(*beam, 8)),
                        CartesianDomainConfig3D{});
            }

            /**
             * Fill the first beam with @p count particles, 1e-3 m by 3e-3 m along the axes u and
             * v across the direction n, and let them all move along n. The self fields get wrong
             * values that the solver must replace.
             */
            void fill(PartBunch_t& bunch, const size_t count) {
                auto pc             = bunch.getParticleContainer(0);
                const double p0     = pc->getReference()->getP() / pc->getReference()->getM();
                const Vector centre = {2e-3, -1e-3, 5e-3};
                pc->createParticles(count);
                auto R = Kokkos::create_mirror_view(pc->R.getView());
                auto P = Kokkos::create_mirror_view(pc->P.getView());
                auto E = Kokkos::create_mirror_view(pc->E.getView());
                std::mt19937_64 engine(11);
                std::uniform_real_distribution<double> uniform(-1.0, 1.0);
                positions_m.clear();
                for (size_t i = 0; i < count; ++i) {
                    R(i) = centre + 1e-3 * uniform(engine) * u_m + 3e-3 * uniform(engine) * v_m
                           + 1e-2 * uniform(engine) * n_m;
                    P(i) = p0 * n_m;
                    E(i) = Vector({1.0, 2.0, 3.0});
                    positions_m.push_back(R(i));
                }
                Kokkos::deep_copy(pc->R.getView(), R);
                Kokkos::deep_copy(pc->P.getView(), P);
                Kokkos::deep_copy(pc->E.getView(), E);
                Kokkos::deep_copy(pc->B.getView(), E);
                pc->setRefPartP(Vector({0.0, 0.0, p0}));
                bunch.resetPcActive();
            }

            static void solve(PartBunch_t& bunch, const double current, bool emitting = false) {
                const auto solver = makeSpaceChargeSolver(KvConfig{current}, bunch, nullptr);
                solver->solveStep(bunch, 0, [emitting] {
                    return EmissionProgress{.active = emitting, .fraction = 1.0};
                });
            }

            // The direction n and two directions across it that make an angle with the axes.
            const Vector n_m{0.6, 0.0, 0.8};
            const Vector u_m{0.8 * 0.6, 0.8, -0.6 * 0.6};
            const Vector v_m{-0.8 * 0.8, 0.6, 0.6 * 0.8};
            std::vector<Vector> positions_m;
        };

        TEST_F(KvAlgorithmTest, FieldOfATiltedEllipse) {
            const double current = 3.0;
            for (const std::string particle : {"PROTON", "ELECTRON"}) {
                SCOPED_TRACE(particle);
                const auto bunch = makeBunch(particle);
                fill(*bunch, 50);
                solve(*bunch, current);

                // The covariance across n, and the axes of the ellipse at the angle phi.
                Vector mean(0.0);
                for (const Vector& r : positions_m)
                    mean += r / 50.0;
                double uu = 0.0, uv = 0.0, vv = 0.0;
                for (const Vector& r : positions_m) {
                    const Vector offset = r - mean;
                    const double u = dot(offset, u_m), v = dot(offset, v_m);
                    uu += u * u / 50.0;
                    uv += u * v / 50.0;
                    vv += v * v / 50.0;
                }
                const double phi = 0.5 * std::atan2(2.0 * uv, uu - vv);
                const Vector e1  = std::cos(phi) * u_m + std::sin(phi) * v_m;
                const Vector e2  = -std::sin(phi) * u_m + std::cos(phi) * v_m;
                const double c = std::cos(phi), s = std::sin(phi);
                // Semi-axes a, b = twice the rms sizes. Inside, E1 = I x1 / (pi eps0 beta c
                // gamma^2 a (a + b)) and the same with a and b exchanged.
                const double a = 2.0 * std::sqrt(c * c * uu + 2.0 * c * s * uv + s * s * vv);
                const double b = 2.0 * std::sqrt(s * s * uu - 2.0 * c * s * uv + c * c * vv);
                const PartData& reference = *bunch->getParticleContainer(0)->getReference();
                const double scale        = reference.getQ() * current
                                     / (Physics::pi * Physics::epsilon_0 * reference.getBeta()
                                        * Physics::c * std::pow(reference.getGamma(), 2) * (a + b));

                const auto pc = bunch->getParticleContainer(0);
                EXPECT_TRUE(pc->frame().isReference());
                const auto E =
                        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->E.getView());
                const auto B =
                        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());
                const auto R =
                        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
                for (size_t i = 0; i < positions_m.size(); ++i) {
                    const Vector offset = positions_m[i] - mean;
                    const Vector expected =
                            scale * (dot(offset, e1) / a * e1 + dot(offset, e2) / b * e2);
                    for (unsigned d = 0; d < 3; ++d) {
                        EXPECT_NEAR(E(i)(d), expected(d), 1e-9 * std::abs(scale)) << i << d;
                        EXPECT_EQ(B(i)(d), 0.0) << i << d;
                        EXPECT_NEAR(R(i)(d), positions_m[i](d), 1e-15) << i << d;
                    }
                }
            }
        }

        TEST_F(KvAlgorithmTest, RoundBeam) {
            const double s = 1e-3, betaGamma = 0.3;
            const KvGradient a = kvGradient(2.0, 1.0, betaGamma, s * s, 0.0, s * s);
            // gamma^2 beta = beta gamma * gamma.
            const double expected = 2.0
                                    / (8.0 * Physics::pi * Physics::epsilon_0 * Physics::c
                                       * betaGamma * std::hypot(1.0, betaGamma) * s * s);
            EXPECT_NEAR(a.xx, expected, 1e-12 * expected);
            EXPECT_NEAR(a.yy, expected, 1e-12 * expected);
            EXPECT_EQ(a.xy, 0.0);
        }

        TEST_F(KvAlgorithmTest, NoCurrentNoField) {
            const auto bunch = makeBunch("PROTON");
            fill(*bunch, 2);
            solve(*bunch, 0.0);
            const auto E = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), bunch->getParticleContainer(0)->E.getView());
            const auto B = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), bunch->getParticleContainer(0)->B.getView());
            for (size_t i = 0; i < 2; ++i)
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_EQ(E(i)(d), 0.0);
                    EXPECT_EQ(B(i)(d), 0.0);
                }
        }

        TEST_F(KvAlgorithmTest, RefusesOtherBeams) {
            EXPECT_THROW(
                    (void)makeSpaceChargeSolver(KvConfig{1.0}, *makeBunch("PROTON", 2), nullptr),
                    OpalException);
            EXPECT_THROW(
                    (void)makeSpaceChargeSolver(
                            KvConfig{1.0}, *makeBunch("MUON", 1, true), nullptr),
                    OpalException);
            EXPECT_THROW(
                    (void)makeSpaceChargeSolver(KvConfig{-1.0}, *makeBunch("PROTON"), nullptr),
                    OpalException);
            const auto two = makeBunch("PROTON");
            fill(*two, 2);
            EXPECT_THROW(solve(*two, 1.0), OpalException);
            const auto emitting = makeBunch("PROTON");
            fill(*emitting, 10);
            EXPECT_THROW(solve(*emitting, 1.0, true), OpalException);
            EXPECT_TRUE(emitting->getParticleContainer(0)->frame().isReference());
        }
    }  // namespace
}  // namespace opalx::spacecharge
