#include "../BunchBeam.h"
#include "gtest/gtest.h"

#include "AbsBeamline/Multipole.h"
#include "AbstractObjects/OpalData.h"
#include "Algorithms/PartData.h"
#include "Algorithms/ReferenceTracer.h"
#include "BeamlineGeometry/Geometry.h"
#include "Elements/OpalBeamline.h"
#include "Physics/Physics.h"
#include "Structure/Beam.h"
#include "Structure/FieldSolverCmd.h"
#include "Utilities/OpalException.h"
#include "Utilities/Options.h"
#include "Utilities/Util.h"
#include "Utility/Inform.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <optional>
#include <string>

extern Inform* gmsg;

namespace {
    /// Zero body length, finite field extent: the length check must use the field extent.
    class FieldSupportOnlyComponent final : public ElementBase {
    public:
        FieldSupportOnlyComponent(const std::string& name, const double fieldLength)
            : ElementBase(name), fieldLength_m(fieldLength) {
            getGeometry() = Geometry::makeNull();
        }

        void apply(const std::shared_ptr<ParticleContainer_t>&, const StepTime& /*time*/) override {
        }
        void initialise(PartBunch_t*) override {}
        void getFieldExtent(double& zBegin, double& zEnd) const override {
            zBegin = 0.0;
            zEnd   = fieldLength_m;
        }
        ElementType getType() const override { return ElementType::ANY; }

    private:
        double fieldLength_m;
    };

    /// A uniform magnetic field along y in lab x, y and z from -1 m to 1 m.
    class UniformMagneticField final : public ElementBase {
    public:
        explicit UniformMagneticField(double field) : ElementBase("B"), field_m(field) {
            getGeometry().setElementLength(2.0);
            setReach(1.0);
            setCSTrafoGlobal2Local(
                    CoordinateSystemTrafo(Vector_t<double, 3>(0.0, 0.0, -1.0), Quaternion()));
            fixPosition();
        }
        void initialise(PartBunch_t*) override {}
        void getFieldExtent(double& zBegin, double& zEnd) const override {
            zBegin = 0.0;
            zEnd   = 2.0;
        }
        void applyOnHost(
                const Vector_t<double, 3>&, double, Vector_t<double, 3>&,
                Vector_t<double, 3>& magnetic) override {
            magnetic(1) += field_m;
        }
        ElementType getType() const override { return ElementType::ANY; }

    private:
        double field_m;
    };
}  // namespace

class ReferenceTracerTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        int argc    = 0;
        char** argv = nullptr;
        ippl::initialize(argc, argv);
        gmsg                = new Inform(nullptr, -1);
        Options::enableHDF5 = false;
    }

    static void TearDownTestSuite() {
        delete gmsg;
        gmsg = nullptr;
        ippl::finalize();
    }

    void SetUp() override {
        OpalData::getInstance()->storeInputFn("TestReferenceTracer.opal");
        std::filesystem::create_directories(OpalData::getInstance()->getAuxiliaryOutputDirectory());
        bunch_m = makeBunch();
    }

    class TestableFieldSolverCmd : public FieldSolverCmd {
    public:
        void setType(const std::string& t) {
            Attributes::setPredefinedString(this->itsAttr[FIELDSOLVER::TYPE], t);
        }
        void enableParallelDecomposition() {
            Attributes::setBool(this->itsAttr[FIELDSOLVER::PARFFTX], true);
            Attributes::setBool(this->itsAttr[FIELDSOLVER::PARFFTY], true);
            Attributes::setBool(this->itsAttr[FIELDSOLVER::PARFFTZ], true);
        }
        void setBC(const std::string& bc) {
            Attributes::setPredefinedString(this->itsAttr[FIELDSOLVER::BCFFTX], bc);
            Attributes::setPredefinedString(this->itsAttr[FIELDSOLVER::BCFFTY], bc);
            Attributes::setPredefinedString(this->itsAttr[FIELDSOLVER::BCFFTZ], bc);
        }
    };

    std::shared_ptr<PartBunch_t> makeBunch() {
        const auto fsCmd = std::make_shared<TestableFieldSolverCmd>();
        fsCmd_m          = fsCmd;
        fsCmd->setType("NONE");
        fsCmd->enableParallelDecomposition();
        fsCmd->setNX(8);
        fsCmd->setNY(8);
        fsCmd->setNZ(8);
        fsCmd->setBC("PERIODIC");

        auto beam = std::make_shared<Beam>();
        Beam::defineBuiltins();
        Beam* opBeam = Beam::find("UNNAMED_BEAM");
        EXPECT_NE(opBeam, nullptr);
        auto bunch = std::make_shared<PartBunch_t>(
                std::vector{opalx::test::bunchBeam(*opBeam, 0)},
                opalx::spacecharge::CartesianDomainConfig3D{.periodicParticleBoundary = true});
        return bunch;
    }

    static std::shared_ptr<Multipole> makeQuadrupole(
            const std::string& name, const double x, const double length) {
        auto quadrupole = std::make_shared<Multipole>(name);
        quadrupole->getGeometry().setElementLength(length);
        quadrupole->setCSTrafoGlobal2Local(
                CoordinateSystemTrafo(Vector_t<double, 3>(x, 0.0, 0.0), Quaternion()));
        quadrupole->fixPosition();
        return quadrupole;
    }

    void add(OpalBeamline& beamline, std::shared_ptr<ElementBase> element) {
        beamline.addElement(std::move(element), *bunch_m);
    }

    static ReferenceTracer::RayState launch() {
        ReferenceTracer::RayState start;
        start.momentum = Vector_t<double, 3>(0.0, 0.0, 1.0);
        return start;
    }

    static StepSizeConfig schedule(const double dt, const double zStop, const unsigned long steps) {
        StepSizeConfig stepSizes;
        stepSizes.push_back(dt, zStop, steps);
        stepSizes.resetIterator();
        return stepSizes;
    }

    PartData reference_m{1.0, 9.382720813e8, 1.0e6};
    std::shared_ptr<PartBunch_t> bunch_m;
    std::shared_ptr<FieldSolverCmd> fsCmd_m;
};

TEST_F(ReferenceTracerTest, LengthCheckUsesTheFieldExtent) {
    OpalBeamline beamline;
    auto component = std::make_shared<FieldSupportOnlyComponent>("TW_LIKE", 0.1);
    component->setCSTrafoGlobal2Local(
            CoordinateSystemTrafo(Vector_t<double, 3>(0.0), Quaternion()));
    component->fixPosition();
    add(beamline, component);
    beamline.placeElements();
    beamline.buildElementMapping(defaultElementMappingGrid, defaultElementReach);

    // About 0.2 mm per step at beta gamma = 1: ten steps fit into the 0.1 m field extent.
    ReferenceTracer fine(
            reference_m, beamline, schedule(1.0e-12, 0.2, 1000), 1.0e-12, /*autoPhase=*/0);
    EXPECT_NO_THROW(fine.execute(launch(), 0.0));

    // About 2.1 cm per step: ten steps do not fit.
    ReferenceTracer coarse(
            reference_m, beamline, schedule(1.0e-10, 0.2, 10), 1.0e-10, /*autoPhase=*/0);
    EXPECT_THROW(coarse.execute(launch(), 0.0), OpalException);
}

TEST_F(ReferenceTracerTest, ReachCheckStopsWhenAParallelBranchWouldDeleteTheReference) {
    const auto traceWith = [this](const double branchReach) {
        OpalBeamline beamline;
        add(beamline, makeQuadrupole("Q_HERE", 0.0, 0.5));
        auto branch = makeQuadrupole("Q_BRANCH", 0.3, 0.5);
        branch->setAperture(ApertureType::RECTANGULAR, {0.05, 0.05});
        if (branchReach > 0.0) branch->setReach(branchReach);
        add(beamline, branch);
        beamline.placeElements();
        beamline.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
        ReferenceTracer tracer(
                reference_m, beamline, schedule(1.0e-11, 0.7, 512), 1.0e-11, /*autoPhase=*/0);
        tracer.execute(launch(), 0.0);
    };

    EXPECT_THROW(traceWith(0.0), OpalException);
    EXPECT_NO_THROW(traceWith(0.2));
}

TEST_F(ReferenceTracerTest, EndsWhenTheReferenceLeavesTheLattice) {
    OpalBeamline beamline;
    add(beamline, makeQuadrupole("Q", 0.0, 0.5));
    beamline.placeElements();
    beamline.buildElementMapping(defaultElementMappingGrid, defaultElementReach);

    // Without ZSTOP and with a large step budget the pass still ends just after the element.
    ReferenceTracer tracer(
            reference_m, beamline, schedule(1.0e-11, 1.0e6, 1000000), 1.0e-11, /*autoPhase=*/0);
    const auto end = tracer.execute(launch(), 0.0);
    EXPECT_GT(end.pathLength, 0.5);
    EXPECT_LT(end.pathLength, 0.52);
}

TEST_F(ReferenceTracerTest, ClosedLinePassEndsWhereTheReferenceReturns) {
    // beta gamma = 0.2 in 2 T along y: a circle of radius about 0.31 m, 500 steps per turn.
    OpalBeamline beamline;
    add(beamline, std::make_shared<UniformMagneticField>(2.0));
    beamline.placeElements();
    beamline.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
    const double betaGamma = 0.2, gamma = std::sqrt(1.0 + betaGamma * betaGamma);
    const double radius = betaGamma * reference_m.getM() / (Physics::c * 2.0);
    const double period =
            Physics::two_pi * gamma * reference_m.getM() / (Physics::c * Physics::c * 2.0);
    const double dt         = period / 500;
    const double stepLength = betaGamma / gamma * Physics::c * dt;

    ReferenceTracer::RayState start;
    start.momentum = Vector_t<double, 3>(0.0, 0.0, betaGamma);
    const track_reference::LaunchPlane plane(start.position, start.momentum);
    const auto passOnce = [&](const ReferenceTracer::RayState& launch, double bunchTail,
                              const std::optional<track_reference::LaunchPlane>& launchPlane) {
        ReferenceTracer tracer(
                reference_m, beamline, schedule(dt, 1.0e6, 2000), dt, /*autoPhase=*/0);
        return tracer.execute(launch, bunchTail, launchPlane);
    };

    // With the plane the pass ends at the first step on or past the start.
    const auto turn = passOnce(start, 0.0, plane);
    EXPECT_GE(turn.pathLength, Physics::two_pi * radius - stepLength);
    EXPECT_LE(turn.pathLength, Physics::two_pi * radius + stepLength);
    EXPECT_GE(plane.distance(turn.position), 0.0);
    EXPECT_LT(plane.distance(turn.position), stepLength);

    // Without it the pass uses the whole step budget.
    const auto budget = passOnce(start, 0.0, std::nullopt);
    EXPECT_NEAR(budget.pathLength, 2000 * stepLength, 1e-9);

    // Starting at path length 5 m, the pass first steps back 5 cm behind the plane; it then
    // passes the launch point and ends at the return.
    ReferenceTracer::RayState later = start;
    later.pathLength                = 5.0;
    const auto turnWithTail         = passOnce(later, 0.05, plane);
    EXPECT_GE(turnWithTail.pathLength - 5.0, Physics::two_pi * radius - stepLength);
    EXPECT_LE(turnWithTail.pathLength - 5.0, Physics::two_pi * radius + stepLength);
}

TEST(ReferenceTracerRay, HitsBoxOnlyAhead) {
    const BoundingBox box = BoundingBox::getBoundingBox(
            {Vector_t<double, 3>(0.0, 0.0, 0.0), Vector_t<double, 3>(1.0, 1.0, 1.0)});
    const Vector_t<double, 3> before(-1.0, 0.5, 0.5);
    EXPECT_TRUE(ReferenceTracer::rayHitsBox(box, before, Vector_t<double, 3>(1.0, 0.0, 0.0)));
    EXPECT_FALSE(ReferenceTracer::rayHitsBox(box, before, Vector_t<double, 3>(-1.0, 0.0, 0.0)));
    EXPECT_FALSE(ReferenceTracer::rayHitsBox(box, before, Vector_t<double, 3>(0.0, 1.0, 0.0)));
    EXPECT_TRUE(
            ReferenceTracer::rayHitsBox(
                    box, Vector_t<double, 3>(0.5, 0.5, 0.5), Vector_t<double, 3>(0.0, 0.0, -1.0)));
    EXPECT_FALSE(
            ReferenceTracer::rayHitsBox(
                    BoundingBox(), Vector_t<double, 3>(0.5), Vector_t<double, 3>(1.0, 0.0, 0.0)));
}
