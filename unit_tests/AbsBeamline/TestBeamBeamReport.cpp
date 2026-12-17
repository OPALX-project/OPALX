/**
 * @file TestBeamBeamReport.cpp
 * @brief The report of a BEAMBEAM element: a BB-DIAG line when the reported state changes, one
 *        closing line, the snapshot asked for once per run, and with VISUALIZE the extent of the
 *        source in the element frame and the frames of the animation.
 */
#include <gtest/gtest.h>

#include "Ippl.h"

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "AbsBeamline/BeamBeamReport.h"
#include "AbsBeamline/ElementBase.h"
#include "Algorithms/Quaternion.hpp"
#include "PartBunch/PartBunch.h"
#include "SpaceCharge/SelfFieldRequest.h"
#include "Structure/Beam.h"
#include "Utilities/BeamBeamWindowAnimation.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

extern Inform* gmsg;

namespace {
    using opalx::spacecharge::MirrorSource;
    using opalx::spacecharge::SelfFieldRequest;
    using Vector = Vector_t<double, 3>;

    constexpr double length = 0.016;

    /// The query of step @p step at time @p t for an element whose frame is the lab.
    SelfFieldQuery at(double t, double dt, long long step) {
        return {StepTime{t, dt, step}, CoordinateSystemTrafo()};
    }

    Vector unit(const Vector& v) { return v / std::sqrt(dot(v, v)); }

    /// Put the first particles of @p pc at @p positions.
    void place(ParticleContainer_t& pc, const std::vector<Vector>& positions) {
        auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.R.getView());
        for (std::size_t i = 0; i < positions.size(); ++i)
            R(i) = positions[i];
        Kokkos::deep_copy(pc.R.getView(), R);
    }

    std::string contentOf(const std::filesystem::path& file) {
        std::ifstream input(file);
        return {std::istreambuf_iterator<char>(input), {}};
    }

    /// Collects what is written to std::cout while it lives.
    class CapturedOutput {
    public:
        CapturedOutput() : previous_m(std::cout.rdbuf(text_m.rdbuf())) {}
        ~CapturedOutput() { std::cout.rdbuf(previous_m); }
        CapturedOutput(const CapturedOutput&)            = delete;
        CapturedOutput& operator=(const CapturedOutput&) = delete;

        /// The lines written so far that contain "BB-DIAG".
        std::vector<std::string> lines() const {
            std::istringstream in(text_m.str());
            std::vector<std::string> result;
            for (std::string line; std::getline(in, line);)
                if (line.find("BB-DIAG") != std::string::npos) result.push_back(line);
            return result;
        }

    private:
        std::ostringstream text_m;
        std::streambuf* previous_m;
    };

    class BeamBeamReportTest : public ::testing::Test {
    protected:
        static void SetUpTestSuite() {
            int argc    = 0;
            char** argv = nullptr;
            ippl::initialize(argc, argv);
            gmsg = new Inform(nullptr, -1);
            // BB-DIAG lines are printed at level 1.
            ippl::Info->setOutputLevel(1);
        }
        static void TearDownTestSuite() {
            delete gmsg;
            gmsg = nullptr;
            ippl::finalize();
        }

        /// The source, an emitting witness container 1 and an empty witness container 2.
        void SetUp() override {
            const auto beam = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
            bunch_m         = std::make_unique<PartBunch_t>(
                    std::vector(3, opalx::test::bunchBeam(*beam, 16)),
                    opalx::spacecharge::CartesianDomainConfig3D{});
            bunch_m->getParticleContainer(0)->createParticles(8);
            bunch_m->getParticleContainer(1)->createParticles(3);
            bunch_m->resetPcActive();
        }

        static SelfFieldRequest request(bool mirror, bool sourceReceives) {
            SelfFieldRequest result;
            if (mirror) result.mirror = MirrorSource{};
            result.sourceReceives = sourceReceives;
            result.witnesses      = {1, 2};
            return result;
        }

        std::unique_ptr<PartBunch_t> bunch_m;
    };

    TEST_F(BeamBeamReportTest, LinesWhenTheStateChangesAndOneClosingLine) {
        if (ippl::Comm->size() != 1) GTEST_SKIP() << "one rank only";
        BeamBeamReport report;
        report.start(bunch_m.get(), false);
        CapturedOutput output;
        report.record(at(0.0, 1e-12, 10), length, request(false, true));
        report.record(at(1e-12, 1e-12, 11), length, request(false, true));
        // Emission into the second witness container switches it on.
        bunch_m->getParticleContainer(2)->createParticles(2);
        bunch_m->setPcActive(2);
        report.record(at(2e-12, 1e-12, 12), length, request(false, true));
        report.record(at(3e-12, 1e-12, 13), length, request(true, true));
        report.record(at(4e-12, 1e-12, 14), length, request(true, true));
        report.record(at(5e-12, 1e-12, 15), length, request(true, false));
        report.finish();
        report.finish();

        const std::vector<std::string> expected{
                "step=10 t=0.000000e+00 mirror=FALSE source_receives=TRUE "
                "witness_states=c1:active:n=3,c2:inactive:n=0",
                "step=12 t=2.000000e-12 mirror=FALSE source_receives=TRUE "
                "witness_states=c1:active:n=3,c2:active:n=2",
                "step=13 t=3.000000e-12 mirror=TRUE source_receives=TRUE "
                "witness_states=c1:active:n=3,c2:active:n=2",
                "step=15 t=5.000000e-12 mirror=TRUE source_receives=FALSE "
                "witness_states=c1:active:n=3,c2:active:n=2",
                "end steps_asked=6 steps_with_mirror=3"};
        const auto lines = output.lines();
        ASSERT_EQ(lines.size(), expected.size());
        for (std::size_t n = 0; n < lines.size(); ++n) {
            EXPECT_EQ(lines[n], "BB-DIAG> " + expected[n]) << n;
        }
    }

    // The snapshot is asked for in the first asked step of each run; start() begins a new run.
    TEST_F(BeamBeamReportTest, SnapshotOncePerRun) {
        BeamBeamReport report;
        report.start(bunch_m.get(), false);
        EXPECT_TRUE(report.askSnapshot());
        EXPECT_FALSE(report.askSnapshot());
        report.start(bunch_m.get(), false);
        EXPECT_TRUE(report.askSnapshot());
    }

    // Without a bunch the witness states name the containers only; no request lists witnesses
    // as NONE.
    TEST_F(BeamBeamReportTest, WithoutBunchOrWitnesses) {
        if (ippl::Comm->size() != 1) GTEST_SKIP() << "one rank only";
        BeamBeamReport report;
        CapturedOutput output;
        report.record(at(0.0, 1e-12, 0), length, request(false, true));
        SelfFieldRequest none;
        report.record(at(1e-12, 1e-12, 1), length, none);
        const auto lines = output.lines();
        ASSERT_EQ(lines.size(), 2u);
        EXPECT_NE(lines[0].find("witness_states=c1,c2"), std::string::npos) << lines[0];
        EXPECT_NE(lines[1].find("witness_states=NONE"), std::string::npos) << lines[1];
    }

}  // namespace

// The extent is taken from the reference frame of the container through the lab into the element
// frame; both frames are rotated and shifted. An empty container has none.
TEST_F(BeamBeamReportTest, LongitudinalExtentInTheElementFrame) {
    auto& pc = *bunch_m->getParticleContainer(0);
    const std::vector<Vector> positions{
            {1e-3, 0.0, 2e-3},    {-2e-3, 1e-3, -1e-3}, {0.0, 0.0, 0.0},     {3e-3, -1e-3, 4e-3},
            {0.5e-3, 2e-3, 1e-3}, {-1e-3, -2e-3, 3e-3}, {2e-3, 2e-3, -2e-3}, {0.0, 1e-3, 5e-3}};
    place(pc, positions);
    const CoordinateSystemTrafo toLab(
            Vector(0.1, -0.2, 1.0), getQuaternion(unit(Vector(0.1, 0.2, 1.0)), Vector(0, 0, 1)));
    pc.setToLabTrafo(toLab);
    const CoordinateSystemTrafo labToElement(
            Vector(0.05, -0.25, 0.98),
            getQuaternion(unit(Vector(-0.2, 0.1, 1.0)), Vector(0, 0, 1)));

    double tail = 1e300, head = -1e300;
    for (const Vector& r : positions) {
        const double z = labToElement.transformTo(toLab.transformTo(r))[2];
        tail           = std::min(tail, z);
        head           = std::max(head, z);
    }
    const auto extent = BeamBeamReport::longitudinalExtent(pc, labToElement);
    ASSERT_TRUE(extent);
    EXPECT_NEAR(extent->tail, tail, 1e-15);
    EXPECT_NEAR(extent->head, head, 1e-15);
    // The element frame is not the reference frame.
    EXPECT_GT(std::abs(extent->tail - (-2e-3)), 1e-4);

    EXPECT_FALSE(
            BeamBeamReport::longitudinalExtent(*bunch_m->getParticleContainer(2), labToElement));
}

// With VISUALIZE a frame is drawn for each step in which the source overlaps the element: the
// source from 3 to 5 mm of a 16 mm element gives the frame BeamBeamWindowAnimation draws for that
// extent, with and without the mirror; a source behind the element gives none. Without
// VISUALIZE nothing is drawn.
TEST_F(BeamBeamReportTest, AnimationFramesOfAKnownExtent) {
    if (ippl::Comm->size() != 1) GTEST_SKIP() << "one rank only";
    char pattern[]   = "beambeam-report-XXXXXX";
    const char* made = mkdtemp(pattern);
    ASSERT_NE(made, nullptr);
    const auto previous  = std::filesystem::current_path();
    const auto directory = previous / made;
    struct Cleanup {
        std::filesystem::path previous, directory;
        ~Cleanup() {
            std::error_code error;
            std::filesystem::current_path(previous, error);
            std::filesystem::remove_all(directory, error);
        }
    } cleanup{previous, directory};
    std::filesystem::current_path(directory);

    auto& pc = *bunch_m->getParticleContainer(0);
    std::vector<Vector> inside(pc.getLocalNum());
    for (std::size_t i = 0; i < inside.size(); ++i)
        inside[i] = Vector(1e-4 * i, 0.0, 3e-3 + 2e-3 * i / (inside.size() - 1.0));
    place(pc, inside);

    std::ostringstream terminal;
    std::streambuf* const cout = std::cout.rdbuf(terminal.rdbuf());
    BeamBeamReport off;
    off.start(bunch_m.get(), false);
    off.record(at(0.0, 1e-12, 0), length, request(true, true));
    EXPECT_FALSE(std::filesystem::exists("data/collision_ascii_frames.txt"));

    BeamBeamReport report;
    report.start(bunch_m.get(), true);
    report.record(at(0.0, 1e-12, 0), length, request(true, true));
    report.record(at(1e-12, 1e-12, 1), length, request(false, true));
    std::vector<Vector> behind = inside;
    for (Vector& r : behind)
        r[2] += 17e-3;
    place(pc, behind);
    report.record(at(2e-12, 1e-12, 2), length, request(false, true));

    {
        BeamBeamWindowAnimation expected("expected.txt");
        expected.render(4e-3, 3e-3, 5e-3, 0.0, length, 0.5 * length, true, false);
        expected.render(4e-3, 3e-3, 5e-3, 0.0, length, 0.5 * length, false, false);
    }
    std::cout.rdbuf(cout);
    const std::string frames = contentOf("data/collision_ascii_frames.txt");
    EXPECT_EQ(frames, contentOf("expected.txt"));
    EXPECT_EQ(frames.find("FRAME 2"), std::string::npos);
    EXPECT_NE(frames.find('+'), std::string::npos);
}
