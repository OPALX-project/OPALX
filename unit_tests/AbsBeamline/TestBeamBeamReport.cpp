/**
 * @file TestBeamBeamReport.cpp
 * @brief The BB-DIAG lines of a BEAMBEAM element: a line when the reported state changes, one
 *        closing line, and the snapshot asked for once per run.
 */
#include <gtest/gtest.h>

#include "Ippl.h"

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "AbsBeamline/BeamBeamReport.h"
#include "AbsBeamline/ElementBase.h"
#include "PartBunch/PartBunch.h"
#include "SpaceCharge/SelfFieldRequest.h"
#include "Structure/Beam.h"

#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

extern Inform* gmsg;

namespace {
    using opalx::spacecharge::MirrorSource;
    using opalx::spacecharge::SelfFieldRequest;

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
        if (ippl::Comm->rank() != 0) GTEST_SKIP() << "rank 0 prints";
        BeamBeamReport report;
        report.start(bunch_m.get());
        CapturedOutput output;
        report.record(StepTime{0.0, 1e-12, 10}, request(false, true));
        report.record(StepTime{1e-12, 1e-12, 11}, request(false, true));
        // Emission into the second witness container switches it on.
        bunch_m->getParticleContainer(2)->createParticles(2);
        bunch_m->setPcActive(2);
        report.record(StepTime{2e-12, 1e-12, 12}, request(false, true));
        report.record(StepTime{3e-12, 1e-12, 13}, request(true, true));
        report.record(StepTime{4e-12, 1e-12, 14}, request(true, true));
        report.record(StepTime{5e-12, 1e-12, 15}, request(true, false));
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
        report.start(bunch_m.get());
        EXPECT_TRUE(report.askSnapshot());
        EXPECT_FALSE(report.askSnapshot());
        report.start(bunch_m.get());
        EXPECT_TRUE(report.askSnapshot());
    }

    // Without a bunch the witness states name the containers only; no request lists witnesses
    // as NONE.
    TEST_F(BeamBeamReportTest, WithoutBunchOrWitnesses) {
        if (ippl::Comm->rank() != 0) GTEST_SKIP() << "rank 0 prints";
        BeamBeamReport report;
        CapturedOutput output;
        report.record(StepTime{0.0, 1e-12, 0}, request(false, true));
        SelfFieldRequest none;
        report.record(StepTime{1e-12, 1e-12, 1}, none);
        const auto lines = output.lines();
        ASSERT_EQ(lines.size(), 2u);
        EXPECT_NE(lines[0].find("witness_states=c1,c2"), std::string::npos) << lines[0];
        EXPECT_NE(lines[1].find("witness_states=NONE"), std::string::npos) << lines[1];
    }

}  // namespace
