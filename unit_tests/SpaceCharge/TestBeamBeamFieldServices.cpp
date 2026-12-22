#include <gtest/gtest.h>

#include "AbstractObjects/OpalData.h"
#include "Algorithms/BeamBeamInteraction.h"
#include "PartBunch/BunchStateHandler.h"
#include "Physics/Physics.h"
#include "SpaceCharge/CartesianPIC3D/CartesianPIC3DAlgorithm.h"
#include "SpaceCharge/CartesianPIC3D/FieldMirror.hpp"
#include "SpaceCharge/SpaceChargeSolver.h"
#include "Structure/DataSink.h"
#include "Utilities/Options.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <vector>

namespace opalx::spacecharge {
    namespace {
        template <typename View>
        auto snapshot(const View& view) {
            auto host = Kokkos::create_mirror(view);
            Kokkos::deep_copy(host, view);
            return host;
        }

        class BeamBeamFieldServicesTest : public ::testing::Test {
        protected:
            static void SetUpTestSuite() {
                int argc    = 0;
                char** argv = nullptr;
                ippl::initialize(argc, argv);
                OpalData::getInstance()->storeInputFn("beambeam_field_services.opal");
                gmsg                = new Inform(nullptr, -1);
                Options::enableHDF5 = false;
            }
            static void TearDownTestSuite() {
                delete gmsg;
                gmsg = nullptr;
                std::remove("beambeam_field_services.stat");
                std::remove("beambeam_field_services.lbal");
                ippl::finalize();
            }
        };

        TEST_F(BeamBeamFieldServicesTest, CopyDoublesEAndCancelsBAtExactOverlap) {
            CartesianDomainConfig3D domainConfig;
            domainConfig.meshSize      = {8, 8, 8};
            domainConfig.decomposition = {true, true, true};
            CartesianDomain<double, 3> domain(domainConfig);
            auto fields     = std::make_unique<CartesianPIC3DFieldStorage<double, 3>>(domain);
            auto state      = std::make_shared<BunchStateHandler>();
            using Container = ::ParticleContainer<double, 3>;
            Container primary(domain.mesh(), domain.layout());
            primary.setBunchStateHandler(state);
            // A finite field scale keeps the absolute roundoff floor well below physical B.
            primary.setQ(1.0e-9);
            primary.setM(Physics::m_e);
            constexpr std::size_t count = 64;
            primary.createParticles(count);
            auto positions = primary.R.getHostMirror();
            auto momenta   = primary.P.getHostMirror();
            auto timeSteps = primary.dt.getHostMirror();
            for (std::size_t pair = 0; pair < count / 2; ++pair) {
                const double phase = static_cast<double>(pair + 1);
                const double x     = 0.36 * std::sin(0.7 * phase);
                const double y     = 0.32 * std::cos(1.1 * phase);
                const double z     = 0.16 * (0.25 + static_cast<double>(pair % 7) / 7.0);
                for (std::size_t side = 0; side < 2; ++side) {
                    const auto index = 2 * pair + side;
                    positions(index) = Vector_t<double, 3>(x, y, side == 0 ? -z : z);
                    momenta(index)   = Vector_t<double, 3>(0.0, 0.0, 2.0);
                    timeSteps(index) = 1.0e-12;
                }
            }
            Kokkos::deep_copy(primary.R.getView(), positions);
            Kokkos::deep_copy(primary.P.getView(), momenta);
            Kokkos::deep_copy(primary.dt.getView(), timeSteps);

            CartesianPIC3DConfig config;
            config.backend                      = PoissonSolverType::Open;
            config.grid.meshSize                = domainConfig.meshSize;
            config.grid.decomposition           = domainConfig.decomposition;
            config.binning                      = BinningConfig{};
            config.binning->maximumBins         = 1;
            config.binning->adaptive            = false;
            config.binning->tablePrintFrequency = 0;
            // BeamBeam must freeze ORB even when the run requests redistribution every step.
            config.repartitionFrequency   = 1;
            config.loadBalancingThreshold = 0.0;
            std::vector<Container*> containers{&primary};
            DataSink sink;
            SpaceChargeSolver solver(
                    std::make_unique<CartesianPIC3DAlgorithm>(
                            config, containers, std::move(fields), &sink, state),
                    1);
            auto& services = solver.beamBeamFields();
            state->setFixedCartesianDomain({-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0});
            SpaceChargeStepState step;
            step.timeStep = 1.0e-12;
            step.mpiSize  = ippl::Comm->size();
            const std::array<std::uint8_t, 1> activity{1};
            SpaceChargeSolveContext context(activity, step);
            // Ordinary fixed-domain solves retain the existing configuration validation.
            EXPECT_THROW(solver.solve(context), OpalException);
            services.configure(BeamBeamSolvePolicy{true, false});
            solver.solve(context);
            EXPECT_EQ(solver.redistributionCount(), 0u);
            ASSERT_TRUE(services.depositedCharge().has_value());
            const double physicalCharge = *services.depositedCharge();
            EXPECT_NEAR(
                    physicalCharge, primary.getTotalCharge(),
                    1.0e-12 * std::abs(primary.getTotalCharge()));
            const auto physicalE        = snapshot(primary.E.getView());
            const auto physicalB        = snapshot(primary.B.getView());
            const auto originalR        = snapshot(primary.R.getView());
            const auto solvesBeforeCopy = solver.backendSolveCount();
            services.configure(BeamBeamSolvePolicy{true, true});
            solver.solve(context);
            EXPECT_EQ(solver.backendSolveCount(), solvesBeforeCopy + 1);
            EXPECT_EQ(solver.redistributionCount(), 0u);
            ASSERT_TRUE(services.depositedCharge().has_value());
            EXPECT_NEAR(
                    *services.depositedCharge(), 2.0 * physicalCharge,
                    1.0e-12 * std::abs(physicalCharge));
            const auto copiedE   = snapshot(primary.E.getView());
            const auto copiedB   = snapshot(primary.B.getView());
            const auto restoredR = snapshot(primary.R.getView());
            double electricScale = 0.0;
            double magneticScale = 0.0;
            for (std::size_t index = 0; index < primary.getLocalNum(); ++index) {
                for (unsigned dimension = 0; dimension < 3; ++dimension) {
                    electricScale = std::max(electricScale, std::abs(physicalE(index)[dimension]));
                    magneticScale = std::max(magneticScale, std::abs(physicalB(index)[dimension]));
                }
            }
            if (primary.getLocalNum() > 0) {
                EXPECT_GT(electricScale, 0.0);
                EXPECT_GT(magneticScale, 1.0e-10);
            }
            const double electricTolerance = std::max(1.0e-12, 1.0e-10 * electricScale);
            const double magneticTolerance = std::max(1.0e-12, 1.0e-10 * magneticScale);
            for (std::size_t index = 0; index < primary.getLocalNum(); ++index) {
                for (unsigned dimension = 0; dimension < 3; ++dimension) {
                    EXPECT_NEAR(
                            copiedE(index)[dimension], 2.0 * physicalE(index)[dimension],
                            electricTolerance);
                    EXPECT_NEAR(copiedB(index)[dimension], 0.0, magneticTolerance);
                    EXPECT_DOUBLE_EQ(restoredR(index)[dimension], originalR(index)[dimension]);
                }
            }

            // Copy-only fields reverse B while retaining E at exact overlap.
            services.configure(BeamBeamSolvePolicy{false, true});
            solver.solve(context);
            const auto onlyCopyE = snapshot(primary.E.getView());
            const auto onlyCopyB = snapshot(primary.B.getView());
            for (std::size_t index = 0; index < primary.getLocalNum(); ++index) {
                for (unsigned dimension = 0; dimension < 3; ++dimension) {
                    EXPECT_NEAR(
                            onlyCopyE(index)[dimension], physicalE(index)[dimension],
                            electricTolerance);
                    EXPECT_NEAR(
                            onlyCopyB(index)[dimension], -physicalB(index)[dimension],
                            magneticTolerance);
                }
            }

            services.configure(BeamBeamSolvePolicy{false, false});
            const auto solvesBeforeEmpty = solver.backendSolveCount();
            solver.solve(context);
            EXPECT_EQ(solver.backendSolveCount(), solvesBeforeEmpty);
            EXPECT_EQ(services.depositedCharge(), std::optional<double>(0.0));
            services.gatherFields(primary);
            const auto emptyE = snapshot(primary.E.getView());
            for (std::size_t index = 0; index < primary.getLocalNum(); ++index) {
                for (unsigned dimension = 0; dimension < 3; ++dimension) {
                    EXPECT_DOUBLE_EQ(emptyE(index)[dimension], 0.0);
                }
            }
            EXPECT_EQ(solver.redistributionCount(), 0u);
            EXPECT_EQ(services.configuration().repartitionFrequency, 1u);
            // A bad particle on only one rank must make every rank reject before
            // gather's halo exchange, including ranks with no offending particle.
            auto savedPositions = snapshot(primary.R.getView());
            auto badPositions   = snapshot(primary.R.getView());
            if (ippl::Comm->rank() == 0 && primary.getLocalNum() > 0) {
                badPositions(0)[0] = 100.0;
            }
            Kokkos::deep_copy(primary.R.getView(), badPositions);
            EXPECT_THROW(services.gatherFields(primary), OpalException);
            Kokkos::deep_copy(primary.R.getView(), savedPositions);
            EXPECT_NO_THROW(services.gatherFields(primary));
            services.configure(std::nullopt);
            EXPECT_THROW(solver.solve(context), OpalException);
        }

        // Use the cutoff fixture's constant mesh fields to test the complete
        // witness -> mesh -> witness round trip, including migration on MPI2.
        void checkRotatedGather(
                BeamBeamFieldServices& services, const ::ParticleContainer<double, 3>& primary,
                const std::shared_ptr<BunchStateHandler>& state, double centre) {
            using Vector = Vector_t<double, 3>;
            auto& domain = services.domain();
            ::ParticleContainer<double, 3> tilted(domain.mesh(), domain.layout());
            tilted.setBunchStateHandler(state);
            tilted.setupBCs(ippl::BC::NO);
            const double q = std::sqrt(0.5);
            // +90 degrees around y: mesh position = (z+0.005, y, centre-x).
            tilted.setToLabTrafo(
                    CoordinateSystemTrafo(Vector(0.005, 0, centre), Quaternion(q, 0, -q, 0))
                            .inverted());
            tilted.createParticles(ippl::Comm->rank() == 0 ? 2 : 0);
            auto r = tilted.R.getHostMirror();
            auto p = tilted.P.getHostMirror();
            for (size_t i = 0; i < tilted.getLocalNum(); ++i) {
                r(i) = Vector(i == 0 ? -0.006 : 0.006, 0.001, -0.004);
                p(i) = Vector(i == 0 ? -1 : 1, 2, 3);
            }
            Kokkos::deep_copy(tilted.R.getView(), r);
            Kokkos::deep_copy(tilted.P.getView(), p);
            const auto frame = BEAMBEAM::detail::witnessToBeamFrame({}, primary, tilted);
            BEAMBEAM::detail::gatherWitnessFields(frame, tilted, services);
            EXPECT_EQ(tilted.getTotalNum(), 2u);
            if (ippl::Comm->size() == 2) EXPECT_EQ(tilted.getLocalNum(), 1u);

            const auto positions = snapshot(tilted.R.getView());
            const auto momenta   = snapshot(tilted.P.getView());
            const auto electric  = snapshot(tilted.E.getView());
            const auto magnetic  = snapshot(tilted.B.getView());
            for (size_t i = 0; i < tilted.getLocalNum(); ++i) {
                EXPECT_EQ(std::abs(momenta(i)[0]), 1.0);
                EXPECT_EQ(momenta(i)[1], 2.0);
                EXPECT_EQ(momenta(i)[2], 3.0);
                const Vector expectedR(0.006 * momenta(i)[0], 0.001, -0.004);
                const Vector expectedE(-3, 2, 1), expectedB(-6, 5, 4);
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_NEAR(positions(i)[d], expectedR[d], 1.0e-15);
                    EXPECT_NEAR(electric(i)[d], expectedE[d], 1.0e-14);
                    EXPECT_NEAR(magnetic(i)[d], expectedB[d], 1.0e-14);
                }
            }
        }

        TEST_F(BeamBeamFieldServicesTest, LongitudinalCutoffRetainsParticlesAndAllowsReentry) {
            using Container = ::ParticleContainer<double, 3>;
            using Vector    = Vector_t<double, 3>;
            CartesianDomainConfig3D domainConfig;
            domainConfig.meshSize      = {8, 8, 8};
            domainConfig.decomposition = {false, false, true};
            CartesianDomain<double, 3> domain(domainConfig);
            auto storage = std::make_unique<CartesianPIC3DFieldStorage<double, 3>>(domain);
            auto* cached = storage.get();
            auto state   = std::make_shared<BunchStateHandler>();
            Container primary(domain.mesh(), domain.layout()),
                    witness(domain.mesh(), domain.layout());
            // Match PartBunch's OPEN policy, not ParticleContainer's legacy
            // PERIODIC constructor default: crossing a mesh face must not wrap R.
            primary.setupBCs(ippl::BC::NO);
            witness.setupBCs(ippl::BC::NO);
            primary.setBunchStateHandler(state);
            witness.setBunchStateHandler(state);
            primary.setQ(1.0e-15);
            primary.setM(Physics::m_e);
            constexpr double centre = 0.125;  // Deliberately not centred at source-frame z=0.
            const double lower = centre - 0.01, upper = centre + 0.01;
            primary.createParticles(8);
            auto r  = primary.R.getHostMirror();
            auto p  = primary.P.getHostMirror();
            auto dt = primary.dt.getHostMirror();
            for (size_t i = 0; i < primary.getLocalNum(); ++i) {
                r(i) =
                        Vector((i & 1 ? 1 : -1) * 0.002, (i & 2 ? 1 : -1) * 0.002,
                               centre + (i & 4 ? 1 : -1) * 0.002);
                p(i)  = Vector(0.0, 0.0, 2.0);
                dt(i) = 1.0e-12;
            }
            Kokkos::deep_copy(primary.R.getView(), r);
            Kokkos::deep_copy(primary.P.getView(), p);
            Kokkos::deep_copy(primary.dt.getView(), dt);
            CartesianPIC3DConfig config;
            config.backend            = PoissonSolverType::Open;
            config.grid.meshSize      = domainConfig.meshSize;
            config.grid.decomposition = domainConfig.decomposition;
            DataSink sink;
            SpaceChargeSolver solver(
                    std::make_unique<CartesianPIC3DAlgorithm>(
                            config, std::vector<Container*>{&primary, &witness}, std::move(storage),
                            &sink, state),
                    2);
            state->setFixedCartesianDomain({-0.02, -0.02, lower}, {0.02, 0.02, upper});
            auto& services = solver.beamBeamFields();
            services.configure(BeamBeamSolvePolicy{true, false});
            SpaceChargeStepState step;
            step.timeStep = 1.0e-12;
            step.mpiSize  = ippl::Comm->size();
            const std::array<std::uint8_t, 2> activity{1, 1};
            solver.solve(SpaceChargeSolveContext(activity, step));
            // Constant cached fields isolate interpolation/selection from Poisson error.
            // Fill owned cells AND physical ghosts, including exact endpoint stencils.
            Kokkos::deep_copy(cached->accumulatedElectricField().getView(), Vector(1.0, 2.0, 3.0));
            Kokkos::deep_copy(cached->accumulatedMagneticField().getView(), Vector(4.0, 5.0, 6.0));
            checkRotatedGather(services, primary, state, centre);
            const std::array<double, 9> z{
                    centre,
                    lower,
                    upper,
                    std::nextafter(lower, -INFINITY),
                    std::nextafter(upper, INFINITY),
                    lower + 0.001,
                    upper - 0.001,
                    lower - 1.0,
                    upper + 1.0};
            witness.createParticles(ippl::Comm->rank() == 0 ? z.size() : 0);
            auto wr                = witness.R.getHostMirror();
            auto wp                = witness.P.getHostMirror();
            const auto originalIds = snapshot(witness.ID.getView());
            std::array<long long, 9> birthIds{};
            for (size_t i = 0; i < witness.getLocalNum(); ++i) {
                // An outside-z witness need not have a valid transverse stencil either.
                wr(i)       = Vector(i == 8 ? 100.0 : 0.001, 0.001, z[i]);
                wp(i)       = Vector(static_cast<double>(i + 1), -2.0, 3.0);
                birthIds[i] = originalIds(i);
            }
            MPI_Bcast(
                    birthIds.data(), birthIds.size(), MPI_LONG_LONG, 0,
                    ippl::Comm->getCommunicator());
            Kokkos::deep_copy(witness.R.getView(), wr);
            Kokkos::deep_copy(witness.P.getView(), wp);
            witness.updateLayout(services.domain().layout(), services.domain().mesh());
            for (int phase = 0; phase < 3; ++phase) {
                if (phase > 0) {
                    auto positions = snapshot(witness.R.getView());
                    for (size_t i = 0; i < witness.getLocalNum(); ++i) {
                        positions(i) = Vector(0.001, 0.001, phase == 1 ? upper + 1.0 : centre);
                    }
                    Kokkos::deep_copy(witness.R.getView(), positions);
                }
                witness.update();  // Includes retained out-of-domain particles and empty-local
                                   // ranks.
                const auto before = snapshot(witness.R.getView());
                Kokkos::deep_copy(witness.E.getView(), Vector(99.0));
                Kokkos::deep_copy(witness.B.getView(), Vector(99.0));
                services.gatherFields(witness);
                EXPECT_EQ(witness.getTotalNum(), z.size());
                const auto positions = snapshot(witness.R.getView());
                const auto momenta   = snapshot(witness.P.getView());
                const auto ids       = snapshot(witness.ID.getView());
                const auto e = snapshot(witness.E.getView()), b = snapshot(witness.B.getView());
                int localSeen[9]{}, globalSeen[9]{};
                for (size_t i = 0; i < witness.getLocalNum(); ++i) {
                    const auto row = static_cast<size_t>(momenta(i)[0] - 1);
                    EXPECT_LT(row, z.size());
                    if (row >= z.size()) continue;
                    ++localSeen[row];
                    EXPECT_EQ(ids(i), birthIds[row]);
                    EXPECT_EQ(momenta(i)[1], -2.0);
                    EXPECT_EQ(momenta(i)[2], 3.0);
                    const bool inside = positions(i)[2] >= lower && positions(i)[2] <= upper;
                    for (unsigned d = 0; d < 3; ++d) {
                        EXPECT_EQ(positions(i)[d], before(i)[d]);
                        if (phase == 0) {
                            EXPECT_EQ(
                                    positions(i)[d], d == 0 ? (row == 8 ? 100.0 : 0.001)
                                                            : (d == 1 ? 0.001 : z[row]));
                        }
                        if (inside) {
                            // Eight-term CIC sum; this bound covers only double roundoff.
                            EXPECT_NEAR(e(i)[d], 1.0 + d, 1.0e-14);
                            EXPECT_NEAR(b(i)[d], 4.0 + d, 1.0e-14);
                        } else {
                            EXPECT_EQ(e(i)[d], 0.0);
                            EXPECT_EQ(b(i)[d], 0.0);
                        }
                    }
                }
                MPI_Allreduce(
                        localSeen, globalSeen, 9, MPI_INT, MPI_SUM, ippl::Comm->getCommunicator());
                for (int count : globalSeen)
                    EXPECT_EQ(count, 1);
                if (phase == 0) {
                    // A nonuniform cached field must give the same CIC result
                    // in the mixed masked path as IPPL gives to inside-only probes.
                    auto eg          = cached->accumulatedElectricField().getHostMirror();
                    auto bg          = cached->accumulatedMagneticField().getHostMirror();
                    const auto first = cached->layout().getLocalNDIndex().first();
                    const int ghost  = cached->accumulatedElectricField().getNghost();
                    for (size_t x = 0; x < eg.extent(0); ++x) {
                        for (size_t y = 0; y < eg.extent(1); ++y) {
                            for (size_t zIndex = 0; zIndex < eg.extent(2); ++zIndex) {
                                const double value =
                                        1 + (static_cast<int>(x) + first[0] - ghost)
                                        + 2 * (static_cast<int>(y) + first[1] - ghost)
                                        + 3 * (static_cast<int>(zIndex) + first[2] - ghost);
                                eg(x, y, zIndex) = Vector(value, -2 * value, 3 * value);
                                bg(x, y, zIndex) = Vector(4 * value, 5 * value, -6 * value);
                            }
                        }
                    }
                    Kokkos::deep_copy(cached->accumulatedElectricField().getView(), eg);
                    Kokkos::deep_copy(cached->accumulatedMagneticField().getView(), bg);
                    size_t insideCount = 0;
                    for (size_t i = 0; i < witness.getLocalNum(); ++i) {
                        insideCount += positions(i)[2] >= lower && positions(i)[2] <= upper;
                    }
                    Container probes(domain.mesh(), domain.layout());
                    probes.setBunchStateHandler(state);
                    probes.setupBCs(ippl::BC::NO);
                    probes.createParticles(insideCount);
                    auto pr         = probes.R.getHostMirror();
                    size_t selected = 0;
                    for (size_t i = 0; i < witness.getLocalNum(); ++i) {
                        if (positions(i)[2] >= lower && positions(i)[2] <= upper)
                            pr(selected++) = positions(i);
                    }
                    // These are already owned local coordinates: no migration is needed.
                    Kokkos::deep_copy(probes.R.getView(), pr);
                    services.gatherFields(probes);   // Ordinary IPPL path, all probes inside.
                    services.gatherFields(witness);  // Mixed masked path with outside particles.
                    const auto referenceE = snapshot(probes.E.getView()),
                               referenceB = snapshot(probes.B.getView());
                    const auto mixedE     = snapshot(witness.E.getView()),
                               mixedB     = snapshot(witness.B.getView());
                    selected              = 0;
                    for (size_t i = 0; i < witness.getLocalNum(); ++i) {
                        if (positions(i)[2] < lower || positions(i)[2] > upper) continue;
                        for (unsigned d = 0; d < 3; ++d) {
                            EXPECT_DOUBLE_EQ(mixedE(i)[d], referenceE(selected)[d]);
                            EXPECT_DOUBLE_EQ(mixedB(i)[d], referenceB(selected)[d]);
                        }
                        ++selected;
                    }
                    Kokkos::deep_copy(
                            cached->accumulatedElectricField().getView(), Vector(1.0, 2.0, 3.0));
                    Kokkos::deep_copy(
                            cached->accumulatedMagneticField().getView(), Vector(4.0, 5.0, 6.0));
                }
            }
            // Nonfinite coordinates are not silently hidden by the outside-z branch.
            auto bad = snapshot(witness.R.getView());
            // Guarantee the offending rank has a particle after the re-entry migration.
            const int localOwner = witness.getLocalNum() ? ippl::Comm->rank() : -1;
            int owner            = -1;
            MPI_Allreduce(&localOwner, &owner, 1, MPI_INT, MPI_MAX, ippl::Comm->getCommunicator());
            if (ippl::Comm->rank() == owner) {
                bad(0) = Vector(std::numeric_limits<double>::quiet_NaN(), 0.0, upper + 1.0);
            }
            Kokkos::deep_copy(witness.R.getView(), bad);
            EXPECT_THROW(services.gatherFields(witness), OpalException);
        }

        // Deterministic tensor-product Gaussian quadrature: no RNG, files or HDF5.
        // The rest-frame spherical Gaussian has sigma=1 mm and Q=1 pC.
        // Lab z is contracted by gamma=2; E_perp=gamma E'_perp,
        // E_z=E'_z and B=beta zhat x E/c. A 3% bound covers PIC quadrature,
        // finite mesh and interpolation errors, not cross-backend roundoff.
        TEST_F(BeamBeamFieldServicesTest, GaussianFieldsAndPassiveWitnessGather) {
            using Container        = ::ParticleContainer<double, 3>;
            const bool diagnostics = std::getenv("OPALX_BEAMBEAM_DIAGNOSTICS") != nullptr;
            // Logging only: do not add fences/barriers that could mask the asynchronous fault.
            // An "after" marker means the host call returned, not that GPU work completed.
            const auto phase = [diagnostics](const char* name) {
                if (diagnostics) {
                    std::fprintf(stderr, "[Gaussian rank %d] %s\n", ippl::Comm->rank(), name);
                    std::fflush(stderr);
                }
            };
            phase("begin");
            if (diagnostics) {
                char version[MPI_MAX_LIBRARY_VERSION_STRING];
                int length = 0;
                MPI_Get_library_version(version, &length);
                std::fprintf(
                        stderr, "[Gaussian rank %d] MPI: %.*s\n", ippl::Comm->rank(), length,
                        version);
                for (const char* name :
                     {"MPICH_GPU_SUPPORT_ENABLED", "MPICH_GPU_IPC_ENABLED", "HSA_XNACK",
                      "ROCR_VISIBLE_DEVICES", "HIP_VISIBLE_DEVICES", "SLURM_LOCALID",
                      "KOKKOS_DEVICE_ID"}) {
                    const char* value = std::getenv(name);
                    std::fprintf(
                            stderr, "[Gaussian rank %d] %s=%s\n", ippl::Comm->rank(), name,
                            value ? value : "<unset>");
                }
                Kokkos::DefaultExecutionSpace().print_configuration(std::cerr, true);
#ifdef KOKKOS_ENABLE_HIP
                std::fprintf(
                        stderr, "[Gaussian rank %d] HIP device=%d\n", ippl::Comm->rank(),
                        Kokkos::HIP().hip_device());
#endif
                std::fflush(stderr);
            }
#ifdef OPALX_DEVICE_COMPILATION
            constexpr unsigned samples = 32, meshCells = 48;
            constexpr double halfWidth = 0.008;
#else
            // Keep CPU Debug regression cost small: 8x fewer mesh cells at the
            // original spacing, with fewer quadrature particles. The box contains
            // every quadrature node and witness; it does not clip or renormalize charge.
            constexpr unsigned samples = 24, meshCells = 24;
            constexpr double halfWidth = 0.004;
#endif
            constexpr std::size_t count = samples * samples * samples;
            constexpr double sigma = 1.0e-3, charge = 1.0e-12, gamma = 2.0;
            const double beta = std::sqrt(1.0 - 1.0 / (gamma * gamma));
            CartesianDomainConfig3D domainConfig;
            domainConfig.meshSize      = {meshCells, meshCells, meshCells};
            domainConfig.decomposition = {true, true, true};
            phase("before domain/storage/containers");
            CartesianDomain<double, 3> domain(domainConfig);
            auto storage = std::make_unique<CartesianPIC3DFieldStorage<double, 3>>(domain);
            auto state   = std::make_shared<BunchStateHandler>();
            Container primary(domain.mesh(), domain.layout());
            Container witness(domain.mesh(), domain.layout());
            primary.setBunchStateHandler(state);
            witness.setBunchStateHandler(state);
            primary.setQ(charge / count);
            primary.setM(Physics::m_e);
            // Deliberately large witness charge: it must never enter deposition.
            witness.setQ(100.0 * charge);
            witness.setM(Physics::m_e);
            const std::size_t rank = ippl::Comm->rank(), ranks = ippl::Comm->size();
            const std::size_t begin = count * rank / ranks, end = count * (rank + 1) / ranks;
            phase("before primary allocation");
            primary.createParticles(end - begin);
            phase("after primary allocation");
            std::array<double, samples> nodes{};
            for (unsigned i = 0; i < samples; ++i) {
                const double probability = (i + 0.5) / samples;
                double lo = -8.0, hi = 8.0;
                for (unsigned iteration = 0; iteration < 60; ++iteration) {
                    const double mid = 0.5 * (lo + hi);
                    if (0.5 * (1.0 + std::erf(mid / std::sqrt(2.0))) < probability)
                        lo = mid;
                    else
                        hi = mid;
                }
                nodes[i] = sigma * 0.5 * (lo + hi);
            }
            auto r  = primary.R.getHostMirror();
            auto p  = primary.P.getHostMirror();
            auto dt = primary.dt.getHostMirror();
            for (std::size_t global = begin; global < end; ++global) {
                const auto i = global - begin;
                r(i)         = Vector_t<double, 3>(
                        nodes[global % samples], nodes[(global / samples) % samples],
                        nodes[global / (samples * samples)] / gamma);
                p(i)  = Vector_t<double, 3>(0.0, 0.0, gamma * beta);
                dt(i) = 1.0e-12;
            }
            phase("before primary upload");
            Kokkos::deep_copy(primary.R.getView(), r);
            Kokkos::deep_copy(primary.P.getView(), p);
            Kokkos::deep_copy(primary.dt.getView(), dt);
            phase("after primary upload");

            CartesianPIC3DConfig config;
            config.backend                      = PoissonSolverType::Open;
            config.grid.meshSize                = domainConfig.meshSize;
            config.grid.decomposition           = domainConfig.decomposition;
            config.binning                      = BinningConfig{};
            config.binning->maximumBins         = 1;
            config.binning->adaptive            = false;
            config.binning->tablePrintFrequency = 0;
            DataSink sink;
            phase("before solver construction/FFT warmup");
            SpaceChargeSolver solver(
                    std::make_unique<CartesianPIC3DAlgorithm>(
                            config, std::vector<Container*>{&primary, &witness}, std::move(storage),
                            &sink, state),
                    2);
            phase("after solver construction/FFT warmup");
            state->setFixedCartesianDomain(
                    {-halfWidth, -halfWidth, -halfWidth / gamma},
                    {halfWidth, halfWidth, halfWidth / gamma});
            SpaceChargeStepState step;
            step.timeStep = 1.0e-12;
            step.mpiSize  = ranks;
            const std::array<std::uint8_t, 2> activity{1, 1};
            SpaceChargeSolveContext context(activity, step);
            auto& services = solver.beamBeamFields();
            services.configure(BeamBeamSolvePolicy{true, false});
            phase("before first solve");
            solver.solve(context);

            phase("after first solve");

            // Birth after the solve, initially on rank zero only. All ranks must
            // migrate/gather even if they own no witnesses before or after migration.
            constexpr unsigned probes = 8;
            phase("before witness allocation");
            witness.createParticles(rank == 0 ? probes : 0);
            phase("after witness allocation");
            auto wr = witness.R.getHostMirror();
            for (unsigned i = 0; i < witness.getLocalNum(); ++i) {
                wr(i) = Vector_t<double, 3>(
                        (i & 1 ? 1 : -1) * 2.5e-3, (i & 2 ? 1 : -1) * 1.5e-3,
                        (i & 4 ? 1 : -1) * 0.5e-3);
            }
            phase("before witness upload/layout");
            Kokkos::deep_copy(witness.R.getView(), wr);
            Kokkos::deep_copy(witness.P.getView(), Vector_t<double, 3>(0.0));
            witness.updateLayout(services.domain().layout(), services.domain().mesh());
            phase("before witness migration");
            witness.update();
            phase("after witness migration / before first gather");
            services.gatherFields(witness);
            phase("after first gather");
            EXPECT_EQ(witness.getTotalNum(), probes);
            ASSERT_TRUE(services.depositedCharge().has_value());
            EXPECT_NEAR(*services.depositedCharge(), charge, charge * 1.0e-12);

            // A second solve with populated, charged witnesses still deposits only c0.
            phase("before second solve");
            solver.solve(context);
            phase("after second solve");
            EXPECT_NEAR(*services.depositedCharge(), charge, charge * 1.0e-12);
            phase("before second gather");
            services.gatherFields(witness);
            phase("after second gather / before host snapshots");
            const auto positions = snapshot(witness.R.getView());
            const auto electric  = snapshot(witness.E.getView());
            const auto magnetic  = snapshot(witness.B.getView());
            phase("after host snapshots");
            double errorE = 0.0, normE = 0.0, errorB = 0.0, normB = 0.0;
            for (std::size_t i = 0; i < witness.getLocalNum(); ++i) {
                auto rest = positions(i);
                rest[2] *= gamma;
                const double radius = std::sqrt(dot(rest, rest));
                const double u      = radius / (std::sqrt(2.0) * sigma);
                const double enclosed =
                        std::erf(u) - 2.0 * u * std::exp(-u * u) / std::sqrt(Physics::pi);
                Vector_t<double, 3> expectedE =
                        rest
                        * (charge * enclosed
                           / (4.0 * Physics::pi * Physics::epsilon_0 * radius * radius * radius));
                expectedE[0] *= gamma;
                expectedE[1] *= gamma;
                const Vector_t<double, 3> expectedB(
                        -beta * expectedE[1] / Physics::c, beta * expectedE[0] / Physics::c, 0.0);
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_TRUE(std::isfinite(electric(i)[d]));
                    EXPECT_TRUE(std::isfinite(magnetic(i)[d]));
                    errorE += std::pow(electric(i)[d] - expectedE[d], 2);
                    normE += expectedE[d] * expectedE[d];
                    errorB += std::pow(magnetic(i)[d] - expectedB[d], 2);
                    normB += expectedB[d] * expectedB[d];
                }
            }
            std::array<double, 4> local{errorE, normE, errorB, normB}, global{};
            phase("before error reduction");
            ippl::Comm->allreduce(local.data(), global.data(), global.size(), std::plus<double>());
            phase("after error reduction");
            ASSERT_GT(global[1], 0.0);
            ASSERT_GT(global[3], 0.0);
            RecordProperty("relative_l2_E", std::sqrt(global[0] / global[1]));
            RecordProperty("relative_l2_B", std::sqrt(global[2] / global[3]));
            EXPECT_LT(std::sqrt(global[0] / global[1]), 0.03);
            EXPECT_LT(std::sqrt(global[2] / global[3]), 0.03);
            phase("checks complete / before teardown");
        }

        TEST_F(BeamBeamFieldServicesTest, MirrorFieldZHandlesNonSlab3DDecomposition) {
            if (ippl::Comm->size() != 4) {
                GTEST_SKIP() << "This mirror-field decomposition check is defined for 4 MPI ranks.";
            }
            constexpr unsigned Dim = 3;
            ippl::NDIndex<Dim> domain;
            for (unsigned axis = 0; axis < Dim; ++axis) {
                domain[axis] = ippl::Index(8);
            }
            std::array<bool, Dim> decomposition{true, true, true};
            Vector_t<double, Dim> spacing(1.0), origin(0.0);
            FieldLayout_t<Dim> layout(MPI_COMM_WORLD, domain, decomposition, false);
            Mesh_t<Dim> mesh(domain, spacing, origin);
            std::vector<ippl::NDIndex<Dim>> domains(4);
            domains[0][0] = ippl::Index(0, 3);
            domains[0][1] = ippl::Index(0, 7);
            domains[0][2] = ippl::Index(0, 3);
            domains[1][0] = ippl::Index(4, 7);
            domains[1][1] = ippl::Index(0, 7);
            domains[1][2] = ippl::Index(0, 3);
            domains[2][0] = ippl::Index(0, 7);
            domains[2][1] = ippl::Index(0, 3);
            domains[2][2] = ippl::Index(4, 7);
            domains[3][0] = ippl::Index(0, 7);
            domains[3][1] = ippl::Index(4, 7);
            domains[3][2] = ippl::Index(4, 7);
            layout.updateLayout(domains);
            VField_t<double, Dim> source, destination;
            source.initialize(mesh, layout);
            destination.initialize(mesh, layout);
            source            = 0.0;
            const auto& local = layout.getLocalNDIndex();
            const int ghost   = source.getNghost();
            auto values       = source.getHostMirror();
            Kokkos::deep_copy(values, source.getView());
            for (int i = local[0].first(); i <= local[0].last(); ++i) {
                for (int j = local[1].first(); j <= local[1].last(); ++j) {
                    for (int k = local[2].first(); k <= local[2].last(); ++k) {
                        const double base = i + 10 * j + 100 * k;
                        values(i - local[0].first() + ghost, j - local[1].first() + ghost,
                               k - local[2].first() + ghost) =
                                Vector_t<double, 3>(base, 1000.0 + base, 2000.0 + base);
                    }
                }
            }
            Kokkos::deep_copy(source.getView(), values);
            opalx::detail::mirrorField(source, destination, 2);
            const auto mirrored =
                    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), destination.getView());
            for (int i = local[0].first(); i <= local[0].last(); ++i) {
                for (int j = local[1].first(); j <= local[1].last(); ++j) {
                    for (int k = local[2].first(); k <= local[2].last(); ++k) {
                        const double base = i + 10 * j + 100 * (7 - k);
                        for (unsigned dimension = 0; dimension < 3; ++dimension) {
                            EXPECT_DOUBLE_EQ(
                                    mirrored(
                                            i - local[0].first() + ghost,
                                            j - local[1].first() + ghost,
                                            k - local[2].first() + ghost)[dimension],
                                    1000.0 * dimension + base);
                        }
                    }
                }
            }
        }
    }  // namespace
}  // namespace opalx::spacecharge
