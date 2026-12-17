/**
 * @file TestBeamBeam.cpp
 * @brief Unit tests of the BEAMBEAM element: its self-field request for each setting, the IP and
 *        the witness region in the lab, and the WITNESS_CONTAINERS list.
 */

#include <gtest/gtest.h>

#include "Ippl.h"

#include "AbsBeamline/BeamBeam.h"
#include "Algorithms/Quaternion.hpp"
#include "SpaceCharge/SelfFieldRequest.h"
#include "Utilities/OpalException.h"

#include <cmath>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace {
    using Vector = Vector_t<double, 3>;

    constexpr double length = 0.016;

    Vector unit(const Vector& v) { return v / std::sqrt(dot(v, v)); }

    BeamBeam makeElement(
            double copyTime = 0.0, bool rigidSource = false,
            std::vector<std::size_t> witnesses = {}) {
        BeamBeam::Settings settings;
        settings.copyTime    = copyTime;
        settings.rigidSource = rigidSource;
        settings.witnesses   = std::move(witnesses);
        BeamBeam element("IP1", std::move(settings));
        element.getGeometry().setElementLength(length);
        return element;
    }

    /// The query OpalBeamline makes for an element placed away from the origin and rotated.
    SelfFieldQuery queryAt(double t) {
        return {StepTime{t, 1e-12, 4, 0.5},
                CoordinateSystemTrafo(
                        Vector({0.03, -0.02, 1.5}),
                        getQuaternion(unit(Vector({0.2, -0.1, 1.0})), Vector({0, 0, 1})))};
    }

    void expectNear(const Vector& actual, const Vector& expected, double tolerance) {
        for (unsigned d = 0; d < 3; ++d)
            EXPECT_NEAR(actual(d), expected(d), tolerance) << d;
    }

    /// The witness region is the box |x| <= halfX, |y| <= halfY, 0 <= z <= L of the element frame
    /// of @p query.
    void expectRegion(
            const opalx::spacecharge::SelfFieldRequest& request, const SelfFieldQuery& query,
            double halfX, double halfY) {
        ASSERT_TRUE(request.witnessRegion);
        const auto& region = *request.witnessRegion;
        expectNear(
                region.centre, query.labToElement.transformFrom(Vector({0, 0, 0.5 * length})),
                1e-15);
        for (unsigned k = 0; k < 3; ++k) {
            Vector axis(0.0);
            axis(k) = 1.0;
            expectNear(region.axes[k], query.labToElement.rotateFrom(axis), 1e-15);
        }
        EXPECT_EQ(region.half(0), halfX);
        EXPECT_EQ(region.half(1), halfY);
        EXPECT_EQ(region.half(2), 0.5 * length);
    }

}  // namespace

// The element prints its BB-DIAG lines through Inform, which needs IPPL.
class BeamBeamTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        int argc    = 0;
        char** argv = nullptr;
        ippl::initialize(argc, argv);
    }
    static void TearDownTestSuite() { ippl::finalize(); }
};

// COPY_TIME reached while the source overlaps the element: every step gets a request, without a
// mirror before COPY_TIME and with one from the first step that starts at or after it. The
// answer depends only on the query, apart from the snapshot label of the first mirror step.
TEST_F(BeamBeamTest, MirrorIsOnFromTheFirstStepAtCopyTime) {
    BeamBeam element = makeElement(2e-12);
    const std::vector<std::pair<double, bool>> steps{
            {0.0, false}, {1e-12, false}, {1.999e-12, false}, {2e-12, true}, {3e-12, true}};
    for (const auto& [t, mirror] : steps) {
        const auto request = element.selfFieldRequest(queryAt(t));
        ASSERT_TRUE(request) << t;
        EXPECT_EQ(request->mirror.has_value(), mirror) << t;
        EXPECT_TRUE(request->witnessRegion) << t;
    }
    const auto first  = element.selfFieldRequest(queryAt(1e-12));
    const auto second = element.selfFieldRequest(queryAt(1e-12));
    EXPECT_EQ(first->mirror.has_value(), second->mirror.has_value());
    EXPECT_EQ(first->witnessRegion->centre(2), second->witnessRegion->centre(2));
}

// The first request of a run with the mirror asks for the interaction_start snapshot, no
// request before or after it does; initialise() starts a new run. With COPY_TIME = 0 no request
// asks for one.
TEST_F(BeamBeamTest, FirstMirrorRequestOfARunAsksForTheSnapshot) {
    const std::vector<double> times{0.0, 1e-12, 2e-12, 3e-12};
    const auto labelsOf = [&times](BeamBeam& element) {
        element.initialise(nullptr);
        std::vector<std::string> labels;
        for (const double t : times)
            labels.push_back(element.selfFieldRequest(queryAt(t))->snapshotLabel);
        return labels;
    };
    BeamBeam element = makeElement(2e-12);
    for (int run = 0; run < 2; ++run) {
        EXPECT_EQ(labelsOf(element), (std::vector<std::string>{"", "", "interaction_start", ""}))
                << run;
    }
    BeamBeam never = makeElement(0.0);
    EXPECT_EQ(labelsOf(never), std::vector<std::string>(times.size()));
}

// COPY_TIME = 0, the default, never turns the mirror on.
TEST_F(BeamBeamTest, ZeroCopyTimeMeansNoMirror) {
    BeamBeam element = makeElement();
    for (const double t : {0.0, 1e-12, 1.0}) {
        const auto request = element.selfFieldRequest(queryAt(t));
        ASSERT_TRUE(request);
        EXPECT_FALSE(request->mirror) << t;
        EXPECT_TRUE(request->sourceReceives);
        EXPECT_TRUE(request->witnesses.empty());
    }
}

// The mirror has the charge of the source and its plane passes through the middle of the element,
// taken to the lab with the query's map.
TEST_F(BeamBeamTest, MirrorPointIsTheMiddleOfTheElementInTheLab) {
    BeamBeam element       = makeElement(1e-12);
    const SelfFieldQuery q = queryAt(1e-12);
    const auto request     = element.selfFieldRequest(q);
    ASSERT_TRUE(request && request->mirror);
    EXPECT_EQ(request->mirror->chargeSign, 1);
    expectNear(
            request->mirror->pointLab, q.labToElement.transformFrom(Vector({0, 0, 0.5 * length})),
            1e-15);
    // The element is placed away from the lab origin and rotated.
    EXPECT_GT(std::abs(request->mirror->pointLab(0)), 0.03);
}

TEST_F(BeamBeamTest, RigidSourceAndWitnessesReachTheRequest) {
    BeamBeam element   = makeElement(0.0, true, {2, 1});
    const auto request = element.selfFieldRequest(queryAt(0.0));
    ASSERT_TRUE(request);
    EXPECT_FALSE(request->sourceReceives);
    EXPECT_EQ(request->witnesses, (std::vector<std::size_t>{2, 1}));
}

// Without APERTURE the region is the element's support box: the reach across, [0, L] along z.
TEST_F(BeamBeamTest, RegionWithoutApertureIsTheSupportBox) {
    BeamBeam element = makeElement(0.0, false, {1});
    for (const double reach : {0.2, 0.7}) {
        element.setReach(reach);
        const SelfFieldQuery q = queryAt(0.0);
        const auto request     = element.selfFieldRequest(q);
        ASSERT_TRUE(request);
        expectRegion(*request, q, reach, reach);

        const auto [lower, upper] = element.getLocalSupportBox(reach).getCorners();
        EXPECT_EQ(upper(0), reach);
        EXPECT_EQ(lower(1), -reach);
        EXPECT_EQ(lower(2), 0.0);
        EXPECT_EQ(upper(2), length);
    }
}

// With APERTURE the region is its bounding box, also when the reach is wider; an ellipse gives the
// same box as a rectangle.
TEST_F(BeamBeamTest, RegionWithApertureIsItsBoundingBox) {
    for (const ApertureType type : {ApertureType::RECTANGULAR, ApertureType::ELLIPTICAL}) {
        BeamBeam element = makeElement(0.0, false, {1});
        element.setReach(0.2);
        element.setAperture(type, {0.02, 0.01});
        const SelfFieldQuery q = queryAt(0.0);
        const auto request     = element.selfFieldRequest(q);
        ASSERT_TRUE(request);
        expectRegion(*request, q, 0.02, 0.01);
    }
}

TEST_F(BeamBeamTest, WitnessListsThatParse) {
    using List = std::vector<std::size_t>;
    EXPECT_EQ(BeamBeam::parseWitnesses("NONE"), List{});
    EXPECT_EQ(BeamBeam::parseWitnesses(" none "), List{});
    EXPECT_EQ(BeamBeam::parseWitnesses("1"), List{1});
    EXPECT_EQ(BeamBeam::parseWitnesses("1,2"), (List{1, 2}));
    EXPECT_EQ(BeamBeam::parseWitnesses(" 3 , 1 "), (List{3, 1}));
}

// Every malformed list is refused with a message that names WITNESS_CONTAINERS and the reason.
TEST_F(BeamBeamTest, MalformedWitnessListsAreRefused) {
    const std::vector<std::pair<std::string, std::string>> cases{
            {"", "give NONE or a comma-separated list"},
            {"  ", "give NONE or a comma-separated list"},
            {"1,,2", "an entry is empty"},
            {"1,", "an entry is empty"},
            {",1", "an entry is empty"},
            {"1,a", "\"a\" is not a beam index"},
            {"1 2", "\"1 2\" is not a beam index"},
            {"-1", "\"-1\" is not a beam index"},
            {"1.5", "\"1.5\" is not a beam index"},
            {"NONE,1", "\"NONE\" is not a beam index"},
            {"0", "beam 0 is the source"},
            {"2,0", "beam 0 is the source"},
            {"1,2,1", "beam 1 is named twice"},
            {"99999999999999999999999", "is too large"},
    };
    for (const auto& [value, reason] : cases) {
        std::string message;
        try {
            BeamBeam::parseWitnesses(value);
        } catch (const OpalException& error) {
            message = error.what();
        }
        EXPECT_EQ(message.rfind("WITNESS_CONTAINERS = \"" + value + "\": ", 0), 0u)
                << value << ": " << message;
        EXPECT_NE(message.find(reason), std::string::npos) << value << ": " << message;
    }
}
