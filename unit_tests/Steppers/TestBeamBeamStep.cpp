/**
 * @file TestBeamBeamStep.cpp
 * @brief Boris steps of a bunch through a BEAMBEAM element with the CartesianPIC3D solver: the
 *        mirror plane of a bunch whose momentum is tilted against the element axis, COPY_TIME
 *        reached while the bunch is in the element, and BBRIGID.
 *
 * The source (container 0) is a uniform ball of radius 1.5 mm at the lab origin, every particle
 * with the momentum 0.5 n (beta gamma), n tilted against the element axis. The element is placed
 * away from the origin and rotated differently. The witnesses (container 1) are at rest on the
 * plane through the IP normal to n, the mirror plane of the solve.
 */
#include <gtest/gtest.h>

#include "Ippl.h"

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "../TemporaryDirectory.h"
#include "AbsBeamline/BeamBeam.h"
#include "AbsBeamline/ElementRegions.h"
#include "Algorithms/Quaternion.hpp"
#include "Distribution/EmittingSamplers.h"
#include "Elements/OpalBeamline.h"
#include "PartBunch/PartBunch.h"
#include "SpaceCharge/SpaceChargeFactory.h"
#include "SpaceCharge/SpaceChargeSolver.h"
#include "Steppers/NumericalIntegrator.h"
#include "Structure/Beam.h"
#include "Structure/DataSink.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <random>
#include <string>
#include <utility>
#include <vector>

extern Inform* gmsg;

namespace {
    using namespace opalx::spacecharge;
    using Vector = Vector_t<double, 3>;

    Vector unit(const Vector& v) { return v / std::sqrt(dot(v, v)); }

    Vector cross(const Vector& a, const Vector& b) {
        return Vector(
                a(1) * b(2) - a(2) * b(1), a(2) * b(0) - a(0) * b(2), a(0) * b(1) - a(1) * b(0));
    }

    /// E and B of the particles of one container after a step.
    using Fields = std::vector<std::array<Vector, 2>>;

    class BeamBeamStepTest : public ::testing::Test {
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

        void SetUp() override { directory_m.create("opalx-beambeam-step"); }

        /// Everything one step needs; the line, the solver and the bunch live together.
        struct Run {
            std::unique_ptr<PartBunch_t> bunch;
            std::unique_ptr<DataSink> sink;
            OpalBeamline beamline;
            std::unique_ptr<SpaceChargeSolver> solver;
            EmittingSamplers samplers{EmittingSamplers::PerContainer(2)};
            std::unique_ptr<NumericalIntegrator> integrator;
        };

        /// The source, the witnesses on the mirror plane and the element with @p settings; the
        /// data sink with @p sinkOptions writes into the test directory, without H5 phase space.
        std::unique_ptr<Run> makeRun(
                BeamBeam::Settings settings, const DataSinkOptions& sinkOptions = {}) const {
            auto run        = std::make_unique<Run>();
            const auto beam = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
            CartesianPIC3DConfig config;
            config.backend                      = PoissonSolverType::Open;
            config.grid.meshSize                = {32, 32, 32};
            config.binning                      = BinningConfig{};
            config.binning->maximumBins         = 1;
            config.binning->adaptive            = false;
            config.binning->tablePrintFrequency = 0;
            run->bunch                          = std::make_unique<PartBunch_t>(
                    std::vector(2, opalx::test::bunchBeam(*beam, 4096, 1e-15, 0.938)),
                    makeCartesianDomainConfig(SpaceChargeConfig(config)));
            add(*run->bunch, 0, sourcePositions(), 0.5 * n_m);
            add(*run->bunch, 1, witnesses(), Vector(0.0));
            run->bunch->resetPcActive();
            run->bunch->setTimeStep(dt_m);
            run->bunch->setT(t0_m);
            run->sink = std::make_unique<DataSink>(
                    sinkOptions, std::vector<H5PartWrapper*>{}, 2,
                    (directory_m.path() / "sink").string(), "test.in");

            auto element = std::make_shared<BeamBeam>("IP1", std::move(settings));
            element->getGeometry().setElementLength(length_m);
            element->setCSTrafoGlobal2Local(placement_m);
            element->fixPosition();
            run->beamline.addElement(element, *run->bunch);
            run->beamline.placeElements();
            run->beamline.buildElementMapping(defaultElementMappingGrid, defaultElementReach);

            run->solver     = makeSpaceChargeSolver(config, *run->bunch, run->sink.get());
            run->integrator = makeNumericalIntegrator(
                    "BORIS", {*run->bunch, run->beamline, *run->solver, run->samplers,
                              DirichletPlaneConfig{}, 0, /*aggressiveStateSync=*/false});
            return run;
        }

        /// The IP in the lab: the middle of the element.
        Vector ip() const { return placement_m.transformFrom(Vector(0.0, 0.0, 0.5 * length_m)); }

        /// The element with its middle 3 mm from the source centre along n and about 0.2 mm off
        /// that axis, its own axis 6 degrees from the lab z axis.
        static CoordinateSystemTrafo placement(const Vector& n, double length) {
            const Quaternion rotation =
                    getQuaternion(unit(Vector(-0.1, 0.05, 1.0)), Vector(0.0, 0.0, 1.0));
            const Vector axis =
                    CoordinateSystemTrafo(Vector(0.0), rotation).rotateFrom(Vector(0.0, 0.0, 1.0));
            const Vector middle = 3e-3 * n + Vector(0.2e-3, -0.1e-3, 0.0);
            return CoordinateSystemTrafo(middle - 0.5 * length * axis, rotation);
        }

        /// 4000 points uniform in a ball of radius 1.5 mm at the origin, from a fixed seed.
        static std::vector<Vector> sourcePositions() {
            std::mt19937 generator(20261217u);
            const auto uniform = [&generator] {
                return 2.0 * (static_cast<double>(generator()) / 4294967296.0) - 1.0;
            };
            std::vector<Vector> positions;
            while (positions.size() < 4000) {
                const Vector p(uniform(), uniform(), uniform());
                if (dot(p, p) <= 1.0) positions.push_back(1.5e-3 * p);
            }
            return positions;
        }

        /// The IP and six points around it on the plane through the IP normal to n.
        std::vector<Vector> witnesses() const {
            const Vector u = unit(cross(n_m, Vector(0.0, 1.0, 0.0)));
            const Vector v = cross(n_m, u);
            std::vector<Vector> points{ip()};
            for (const double radius : {0.6e-3, 1.2e-3}) {
                for (const double angle : {0.3, 2.4, 4.5}) {
                    points.push_back(ip() + radius * (std::cos(angle) * u + std::sin(angle) * v));
                }
            }
            return points;
        }

        /// Append particles at @p positions with momentum @p momentum to container @p container.
        static void add(
                PartBunch_t& bunch, std::size_t container, const std::vector<Vector>& positions,
                const Vector& momentum) {
            auto& pc = *bunch.getParticleContainer(container);
            pc.createParticles(positions.size());
            auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.R.getView());
            auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.P.getView());
            for (std::size_t i = 0; i < positions.size(); ++i) {
                R(i) = positions[i];
                P(i) = momentum;
            }
            Kokkos::deep_copy(pc.R.getView(), R);
            Kokkos::deep_copy(pc.P.getView(), P);
        }

        /// E and B of every particle of container @p container, in the order of the positions.
        static Fields fields(const PartBunch_t& bunch, std::size_t container) {
            const auto& pc = *bunch.getParticleContainer(container);
            auto E = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.E.getView());
            auto B = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.B.getView());
            Fields result(pc.getLocalNum());
            for (std::size_t i = 0; i < result.size(); ++i)
                result[i] = {E(i), B(i)};
            return result;
        }

        static BeamBeam::Settings settings(double copyTime, bool rigidSource = false) {
            BeamBeam::Settings settings;
            settings.copyTime    = copyTime;
            settings.rigidSource = rigidSource;
            settings.witnesses   = {1};
            return settings;
        }

        const double dt_m     = 1e-12;
        const double t0_m     = 1e-12;
        const double length_m = 0.02;
        /// Direction of the source momentum, 17 degrees from the lab z axis.
        const Vector n_m                        = unit(Vector(0.25, -0.15, 1.0));
        const CoordinateSystemTrafo placement_m = placement(n_m, length_m);
        opalx::test::TemporaryDirectory directory_m;
    };

    // Review focus 2. The mirror plane follows the source momentum through the IP, not the
    // element axis. On that plane the mirror's field is the source's reflected: E along n
    // cancels, E across n doubles and B cancels. The step does not throw and solves twice.
    TEST_F(BeamBeamStepTest, TiltedSourceMirrorsAboutThePlaneThroughTheIp) {
        const auto direct = makeRun(settings(1.0));
        direct->integrator->advance();
        EXPECT_EQ(direct->solver->backendSolveCount(), 1u);
        const auto mirrored = makeRun(settings(1e-15));
        ASSERT_NO_THROW(mirrored->integrator->advance());
        EXPECT_EQ(mirrored->solver->backendSolveCount(), 2u);

        // The element axis is not n: the plane is not normal to the element.
        EXPECT_LT(dot(placement_m.rotateFrom(Vector(0.0, 0.0, 1.0)), n_m), 0.95);

        const Fields without = fields(*direct->bunch, 1);
        const Fields with    = fields(*mirrored->bunch, 1);
        ASSERT_EQ(without.size(), witnesses().size());
        ASSERT_EQ(with.size(), without.size());
        // Measured on this mesh: E along n below 7e-3 of |E0|, the error across n below 3e-5 of
        // |E0|, B below 1.3e-4 of the direct B.
        for (std::size_t i = 0; i < with.size(); ++i) {
            const Vector& E0         = without[i][0];
            const Vector& E          = with[i][0];
            const double scale       = std::sqrt(dot(E0, E0));
            const Vector across0     = E0 - dot(E0, n_m) * n_m;
            const Vector across      = E - dot(E, n_m) * n_m;
            const Vector acrossError = across - 2.0 * across0;
            const double B0          = std::sqrt(dot(without[i][1], without[i][1]));
            const double B           = std::sqrt(dot(with[i][1], with[i][1]));
            // The direct field points away from the source, mostly along n.
            EXPECT_GT(dot(E0, n_m), 0.5 * scale) << i;
            EXPECT_LT(std::abs(dot(E, n_m)), 0.02 * scale) << i;
            EXPECT_LT(std::sqrt(dot(acrossError, acrossError)), 1e-3 * scale) << i;
            EXPECT_LT(B, 1e-3 * B0) << i;
        }
        // On the outer ring the field across n is a sizeable part of the direct field.
        const Vector outer = without.back()[0] - dot(without.back()[0], n_m) * n_m;
        EXPECT_GT(
                std::sqrt(dot(outer, outer)),
                0.2 * std::sqrt(dot(without.back()[0], without.back()[0])));
    }

    // Review focus 3. COPY_TIME falls between two steps of the overlap: one backend solve per step
    // before it, two from the first step that starts at or after it.
    TEST_F(BeamBeamStepTest, CopyTimeInTheOverlapTurnsTheMirrorOn) {
        const auto run = makeRun(settings(t0_m + 1.5 * dt_m));
        std::vector<std::size_t> solves;
        for (int step = 0; step < 4; ++step) {
            run->integrator->advance();
            solves.push_back(run->solver->backendSolveCount());
            run->bunch->setT(run->bunch->getT() + dt_m);
        }
        EXPECT_EQ(solves, (std::vector<std::size_t>{1, 2, 4, 6}));
    }

    // Over four steps in the element, with COPY_TIME reached in the third, the source's charge
    // density is written once with ASCIIDUMP, in the third step, with the step and the mirror
    // plane in the solve frame. Without ASCIIDUMP and HDF5 the same steps write none.
    TEST_F(BeamBeamStepTest, ChargeDensitySnapshotOnceInTheFirstMirrorStep) {
        const auto snapshotsAfterFourSteps = [this](const DataSinkOptions& sinkOptions) {
            const auto run = makeRun(settings(t0_m + 1.5 * dt_m), sinkOptions);
            run->bunch->setGlobalTrackStep(5);
            for (int step = 0; step < 4; ++step) {
                run->integrator->advance();
                run->bunch->setT(run->bunch->getT() + dt_m);
                run->bunch->incTrackSteps();
            }
            std::vector<std::filesystem::path> snapshots;
            for (const auto& entry : std::filesystem::directory_iterator(directory_m.path())) {
                if (entry.path().filename().string().find("RHO_scalar") != std::string::npos)
                    snapshots.push_back(entry.path());
            }
            return snapshots;
        };
        EXPECT_TRUE(snapshotsAfterFourSteps({}).empty());
        const auto snapshots = snapshotsAfterFourSteps({.asciiDump = true});
        ASSERT_EQ(snapshots.size(), 1u);
        EXPECT_EQ(snapshots[0].filename().string(), "sink-RHO_scalar-collwin_vis-000007.dat");

        std::ifstream in(snapshots[0]);
        std::map<std::string, std::string> header;
        for (std::string line; std::getline(in, line) && line.rfind("# ", 0) == 0;) {
            const auto equals = line.find('=');
            if (equals != std::string::npos)
                header[line.substr(2, equals - 2)] = line.substr(equals + 1);
        }
        EXPECT_EQ(header["snapshot_kind"], "interaction_start");
        EXPECT_EQ(header["global_step"], "7");
        EXPECT_EQ(header["coordinate_frame"], "solve_centroid");
        EXPECT_EQ(header["particle_total_num"], "4000");
        // The source centre is 3 mm from the IP along n at the start; the mirror plane lies
        // about that far ahead of the centroid in the solve frame.
        ASSERT_EQ(header.count("interaction_point_local_z"), 1u);
        EXPECT_NEAR(std::stod(header["interaction_point_local_z"]), 3e-3, 0.5e-3);
    }

    // BBRIGID: the source deposits, so the witnesses get a field, but the source gets none.
    TEST_F(BeamBeamStepTest, RigidSourceReceivesNoField) {
        const auto run = makeRun(settings(1e-15, true));
        run->integrator->advance();
        EXPECT_EQ(run->solver->backendSolveCount(), 2u);
        for (const auto& [E, B] : fields(*run->bunch, 0)) {
            for (unsigned d = 0; d < 3; ++d) {
                ASSERT_EQ(E(d), 0.0);
                ASSERT_EQ(B(d), 0.0);
            }
        }
        for (const auto& [E, B] : fields(*run->bunch, 1))
            EXPECT_GT(std::sqrt(dot(E, E)), 0.0);

        const auto receiving = makeRun(settings(1e-15));
        receiving->integrator->advance();
        const Fields source = fields(*receiving->bunch, 0);
        EXPECT_GT(std::sqrt(dot(source[0][0], source[0][0])), 0.0);
    }
}  // namespace
