/**
 * \file TestTravelingWave.cpp
 * \brief Unit tests for TravelingWave component.
 *
 * This test suite validates the core behavior of TravelingWave using:
 *  - a minimal concrete implementation (TestTravelingWave)
 *  - a controlled fake fieldmap (FakeTWFieldmap)
 *
 * ---------------------------------------------------------------------------
 * Coverage
 * ---------------------------------------------------------------------------
 *
 * 1. Basic API
 *    - getType()
 *    - amplitude / frequency / phase setters and getters
 *
 * 2. Geometry
 *    - getFieldExtent()
 *    - getGeometry().getEdgeToBegin()
 *    - getGeometry().getEdgeToEnd()
 *
 * 3. Spatial behavior
 *    - apply() in entry region
 *    - apply() in core region
 *    - apply() in exit region
 *    - apply() outside the element
 *
 * 4. Traveling-wave phase behavior
 *    - setPhasem() updates internal phaseCore1_m / phaseCore2_m / phaseExit_m
 *
 * 5. Field superposition
 *    - core region accumulates two field contributions
 *
 * 6. Scaling behavior
 *    - entry / core / exit scales act correctly
 *
 * 7. Fieldmap interaction / edge cases
 *    - correct handling of out-of-bounds fieldmap queries
 *    - isInside()
 *
 * ---------------------------------------------------------------------------
 * Notes
 * ---------------------------------------------------------------------------
 *
 * - The FakeTWFieldmap provides a simple, deterministic field:
 *      E = (1, 0, 0), B = (0, 1, 0)
 *   allowing direct verification of cos/sin modulation and accumulation.
 *
 * - Tests focus on physics/logic correctness of TravelingWave region handling.
 */

#include <gtest/gtest.h>

#define private public
#include "AbsBeamline/TravelingWave.h"
#undef private

#include "AbsBeamline/ElementBase.h"
#include "BeamlineCore/TravelingWaveRep.h"
#include "Channels/Channel.h"
#include "Fields/AstraTW.h"
#include "Fields/Fieldmap.h"
#include "PartBunch/PartBunch.h"
#include "Structure/Beam.h"
#include "Utilities/FieldEvaluationTime.h"
#include "Utilities/Options.h"

#include "../TemporaryDirectory.h"

#include <array>
#include <cmath>
#include <fstream>
#include <memory>

// ---------------------------------------------------------------------------
// Fake fieldmap for deterministic tests
// ---------------------------------------------------------------------------
class FakeTWFieldmap : public Fieldmap {
public:
    FakeTWFieldmap() : Fieldmap("dummy"), outOfBounds_(false) {}

    void setOutOfBounds(bool v) { outOfBounds_ = v; }

    bool getFieldstrength(
            const Vector_t<double, 3>&, Vector_t<double, 3>& E,
            Vector_t<double, 3>& B) const override {
        if (outOfBounds_) return true;

        E = {1.0, 0.0, 0.0};
        B = {0.0, 1.0, 0.0};
        return false;
    }

    void getFieldDimensions(double& zBegin, double& zEnd) const override {
        zBegin = 0.0;
        zEnd   = 2.0;
    }

    void getFieldDimensions(
            double& xIni, double& xFinal, double& yIni, double& yFinal, double& zIni,
            double& zFinal) const override {
        xIni = yIni = 0.0;
        xFinal = yFinal = 0.0;
        zIni            = 0.0;
        zFinal          = 2.0;
    }

    bool isInside(const Vector_t<double, 3>&) const override { return !outOfBounds_; }

    // --- required no-op implementations ---
    void applyField(std::shared_ptr<ParticleContainer_t>, double = 1.0, double = 1.0) override {}
    bool getFieldDerivative(
            const Vector_t<double, 3>&, Vector_t<double, 3>&, Vector_t<double, 3>&,
            const DiffDirection&) const override {
        return false;
    }

    void swap() override {}
    void getInfo(Inform*) override {}
    double getFrequency() const override { return 1.0; }
    void setFrequency(double) override {}
    void readMap() override {}
    void freeMap() override {}
    void getOnaxisEz(std::vector<std::pair<double, double>>& F) override {
        F.clear();
        F.push_back({0.0, 1.0});
        F.push_back({1.0, 1.0});
        F.push_back({2.0, 1.0});
    }

private:
    bool outOfBounds_;
};

// ---------------------------------------------------------------------------
// ---------------------------------------------------------------------------
// Minimal concrete TravelingWave
// ---------------------------------------------------------------------------
class TestTravelingWave : public TravelingWave {
public:
    TestTravelingWave() : TravelingWave("test_tw") {}

    double getAmplitude() const override { return amplitude_; }
    double getFrequency() const override { return frequency_; }
    double getPhase() const override { return phase_; }

    ElementBase* clone() const override { return new TestTravelingWave(*this); }

    void setTestElementLength(double v) { geom_.setElementLength(v); }

    Geometry& getGeometry() override { return geom_; }
    const Geometry& getGeometry() const override { return geom_; }

    void setAmplitude(double v) { amplitude_ = v; }
    void setFrequency(double v) { frequency_ = v; }
    void setPhase(double v) { phase_ = v; }

    void setScale(double v) { scale_m = v; }
    void setScaleError(double v) { scaleError_m = v; }
    void setScaleCore(double v) { scaleCore_m = v; }
    void setScaleCoreError(double v) { scaleCoreError_m = v; }

    void setFrequencyInternal(double v) { frequency_m = v; }
    void setPhaseInternal(double v) { phase_m = v; }
    // void setPhaseErrorInternal(double v) { phaseError_m = v; }

    void setFieldmap(Fieldmap* fmap) { fieldmap_m = fmap; }
    void setStartField(double v) { startField_m = v; }
    void setEndField(double v) { endField_m = v; }

private:
    double amplitude_ = 0.0;
    double frequency_ = 0.0;
    double phase_     = 0.0;

    Geometry geom_;
};

// ---------------------------------------------------------------------------
// Fixture
// ---------------------------------------------------------------------------
class TravelingWaveTest : public ::testing::Test {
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

    static std::string nativeMap(const opalx::test::TemporaryDirectory& directory) {
        const auto path = (directory.path() / "native.dat").string();
        std::ofstream(path) << "0.125 0.5 1 3\n0 0\n0.125 2\n0.1875 4\n0.25 0\n"
                               "0.375 -2\n0.5 2\n0.625 0\n";
        return path;
    }

    static void initialiseNativeWave(TravelingWaveRep& wave, PartBunch_t& bunch, double omega) {
        // Remove the source file on return. Retuning must use the loaded map.
        const opalx::test::TemporaryDirectory directory("opalx-tw");
        wave.getGeometry().setElementLength(.75);
        wave.setFieldMapFN(nativeMap(directory));
        wave.setAstraReconstruction(true, 0);
        wave.setLinearRadialExpansion(true);
        wave.setMode(1. / 3.);
        wave.setNumCells(7);
        wave.setFrequency(omega);
        wave.setAmplitude(2.);
        wave.setPhase(0.);
        wave.initialise(&bunch);
        wave.goOnline(0.);
    }

    void SetUp() override {
        tw_   = std::make_unique<TestTravelingWave>();
        fmap_ = std::make_unique<FakeTWFieldmap>();

        tw_->setFieldmap(fmap_.get());

        // Stable default TW geometry for tests
        tw_->periodLength_m = 2.0;
        tw_->cellLength_m   = 1.0;
        tw_->numCells_m     = 3;
        tw_->mode_m         = 0.5;

        tw_->setStartField(-1.0);
        tw_->setEndField(3.0);
        tw_->startCoreField_m       = 1.0;
        tw_->startExitField_m       = 3.0;
        tw_->mappedStartExitField_m = 1.0;

        tw_->setTestElementLength(4.0);

        // Stable RF defaults
        tw_->setScale(1.0);
        tw_->setScaleError(0.0);
        tw_->setScaleCore(1.0);
        tw_->setScaleCoreError(0.0);
        tw_->setFrequencyInternal(1.0);
        tw_->setPhaseInternal(0.0);
        tw_->setPhaseError(0.0);

        // Set internal TW phases explicitly
        tw_->phaseCore1_m = 0.0;
        tw_->phaseCore2_m = 0.0;
        tw_->phaseExit_m  = 0.0;
    }

    std::unique_ptr<TestTravelingWave> tw_;
    std::unique_ptr<FakeTWFieldmap> fmap_;
};

// ---------------------------------------------------------------------------
// Basic API
// ---------------------------------------------------------------------------
TEST_F(TravelingWaveTest, GetType) { EXPECT_EQ(tw_->getType(), ElementType::TRAVELINGWAVE); }

TEST_F(TravelingWaveTest, ConfiguredCellCountIsAvailableForDisplay) {
    EXPECT_EQ(tw_->getNumCells(), 3);
    tw_->setNumCells(26);
    EXPECT_EQ(tw_->getNumCells(), 26);
}

TEST_F(TravelingWaveTest, RepresentationCopyAndClonePreserveGeometry) {
    TravelingWaveRep original("CLICG");
    original.getGeometry() = Geometry::makeStraight(.233284666);
    original.getGeometry().setStartZ(-.0124973928);
    original.setAperture(ApertureType::ELLIPTICAL, {.05, .05});
    original.setAmplitude(60.);
    original.setNumCells(26);
    TravelingWaveRep copied(original);
    const std::unique_ptr<ElementBase> cloned(original.clone());
    for (const ElementBase* element : {static_cast<ElementBase*>(&copied), cloned.get()}) {
        EXPECT_EQ(element->getGeometry().kind(), GeometryKind::Straight);
        EXPECT_DOUBLE_EQ(element->getGeometry().getElementLength(), .233284666);
        EXPECT_DOUBLE_EQ(element->getGeometry().getArcLength(), .233284666);
        EXPECT_DOUBLE_EQ(element->getGeometry().getStartZ(), -.0124973928);
        EXPECT_EQ(element->getAperture(), original.getAperture());
        EXPECT_EQ(static_cast<const TravelingWave*>(element)->getNumCells(), 26);
    }
    EXPECT_DOUBLE_EQ(copied.getAmplitude(), original.getAmplitude());
    copied.getGeometry().setElementLength(.5);
    EXPECT_DOUBLE_EQ(original.getGeometry().getElementLength(), .233284666);
    EXPECT_DOUBLE_EQ(cloned->getGeometry().getElementLength(), .233284666);
}

TEST_F(TravelingWaveTest, GetSetAmplitudeFrequencyPhase) {
    tw_->setAmplitude(5.0);
    tw_->setFrequency(2.0);
    tw_->setPhase(0.5);

    EXPECT_DOUBLE_EQ(tw_->getAmplitude(), 5.0);
    EXPECT_DOUBLE_EQ(tw_->getFrequency(), 2.0);
    EXPECT_DOUBLE_EQ(tw_->getPhase(), 0.5);
}

// ---------------------------------------------------------------------------
// Geometry
// ---------------------------------------------------------------------------
TEST_F(TravelingWaveTest, GetDimensions) {
    double zBegin = 0.0, zEnd = 0.0;
    tw_->getFieldExtent(zBegin, zEnd);

    EXPECT_DOUBLE_EQ(zBegin, -1.0);  // -0.5 * periodLength
    EXPECT_DOUBLE_EQ(zEnd, 3.0);     // zBegin + elementLength
}

TEST_F(TravelingWaveTest, GetElementDimensions) {
    double begin = 0.0, end = 0.0;
    begin = 0.0;
    end   = tw_->getGeometry().getElementLength();

    EXPECT_DOUBLE_EQ(begin, 0.0);
    EXPECT_DOUBLE_EQ(end, 4.0);
}

TEST_F(TravelingWaveTest, EdgeTransforms) {
    auto beg = tw_->getGeometry().getEdgeToBegin();
    auto end = tw_->getGeometry().getEdgeToEnd();

    EXPECT_DOUBLE_EQ(beg.getOrigin()(2), 0.0);
    EXPECT_DOUBLE_EQ(end.getOrigin()(2), 4.0);
}

// ---------------------------------------------------------------------------
// setPhasem updates internal TW phases
// ---------------------------------------------------------------------------
TEST_F(TravelingWaveTest, SetPhasemUpdatesInternalPhases) {
    tw_->mode_m     = 0.5;
    tw_->numCells_m = 3;

    tw_->setPhasem(0.2);

    EXPECT_NEAR(tw_->getPhasem(), 0.2, 1e-12);
    EXPECT_NEAR(tw_->phaseCore1_m, 0.2 + Physics::pi * 0.5 / 2.0, 1e-12);
    EXPECT_NEAR(tw_->phaseCore2_m, 0.2 + Physics::pi * 0.5 * 1.5, 1e-12);

    const double expectedExit = 0.2 - Physics::two_pi * ((3 - 1) * 0.5 - std::floor((3 - 1) * 0.5));
    EXPECT_NEAR(tw_->phaseExit_m, expectedExit, 1e-12);
}

// ---------------------------------------------------------------------------
// apply(): entry/core/exit/outside
// ---------------------------------------------------------------------------
TEST_F(TravelingWaveTest, ApplyEntryRegion) {
    // Entry: tmpR(2) = R(2) + 1.0 < startCoreField_m (=1.0)
    Vector_t<double, 3> R = {0.0, 0.0, -0.5};
    Vector_t<double, 3> P = {0.0, 0.0, 1.0};
    Vector_t<double, 3> E = {0.0, 0.0, 0.0};
    Vector_t<double, 3> B = {0.0, 0.0, 0.0};

    tw_->apply(R, P, 0.0, E, B);

    // entry scale = 1, phase = 0 => cos = 1, sin = 0
    EXPECT_DOUBLE_EQ(E(0), 1.0);
    EXPECT_DOUBLE_EQ(E(1), 0.0);
    EXPECT_DOUBLE_EQ(E(2), 0.0);

    EXPECT_DOUBLE_EQ(B(0), 0.0);
    EXPECT_DOUBLE_EQ(B(1), 0.0);
    EXPECT_DOUBLE_EQ(B(2), 0.0);
}

TEST_F(TravelingWaveTest, ApplyCoreRegionAccumulatesTwoContributions) {
    // Core: tmpR(2) = R(2) + 1.0 in [1.0, 3.0)
    Vector_t<double, 3> R = {0.0, 0.0, 0.5};
    Vector_t<double, 3> P = {0.0, 0.0, 1.0};
    Vector_t<double, 3> E = {0.0, 0.0, 0.0};
    Vector_t<double, 3> B = {0.0, 0.0, 0.0};

    tw_->setScaleCore(1.0);
    tw_->phaseCore1_m = 0.0;
    tw_->phaseCore2_m = 0.0;

    tw_->apply(R, P, 0.0, E, B);

    // Fake fieldmap returns E=(1,0,0) each time, applied twice
    EXPECT_DOUBLE_EQ(E(0), 2.0);
    EXPECT_DOUBLE_EQ(E(1), 0.0);
    EXPECT_DOUBLE_EQ(E(2), 0.0);

    EXPECT_DOUBLE_EQ(B(0), 0.0);
    EXPECT_DOUBLE_EQ(B(1), 0.0);
    EXPECT_DOUBLE_EQ(B(2), 0.0);
}

TEST_F(TravelingWaveTest, ApplyExitRegion) {
    // Exit: tmpR(2) = R(2) + 1.0 >= startExitField_m (=3.0)
    Vector_t<double, 3> R = {0.0, 0.0, 2.2};
    Vector_t<double, 3> P = {0.0, 0.0, 1.0};
    Vector_t<double, 3> E = {0.0, 0.0, 0.0};
    Vector_t<double, 3> B = {0.0, 0.0, 0.0};

    tw_->phaseExit_m = 0.0;

    tw_->apply(R, P, 0.0, E, B);

    EXPECT_DOUBLE_EQ(E(0), 1.0);
    EXPECT_DOUBLE_EQ(E(1), 0.0);
    EXPECT_DOUBLE_EQ(E(2), 0.0);
}

TEST_F(TravelingWaveTest, ApplyOutsideBefore) {
    Vector_t<double, 3> R = {0.0, 0.0, -1.1};
    Vector_t<double, 3> P = {0.0, 0.0, 1.0};
    Vector_t<double, 3> E = {1.0, 2.0, 3.0};
    Vector_t<double, 3> B = {4.0, 5.0, 6.0};

    tw_->apply(R, P, 0.0, E, B);

    EXPECT_DOUBLE_EQ(E(0), 1.0);
    EXPECT_DOUBLE_EQ(E(1), 2.0);
    EXPECT_DOUBLE_EQ(E(2), 3.0);
    EXPECT_DOUBLE_EQ(B(0), 4.0);
    EXPECT_DOUBLE_EQ(B(1), 5.0);
    EXPECT_DOUBLE_EQ(B(2), 6.0);
}

TEST_F(TravelingWaveTest, ApplyOutsideAfter) {
    Vector_t<double, 3> R = {0.0, 0.0, 3.0};
    Vector_t<double, 3> P = {0.0, 0.0, 1.0};
    Vector_t<double, 3> E = {1.0, 2.0, 3.0};
    Vector_t<double, 3> B = {4.0, 5.0, 6.0};

    tw_->apply(R, P, 0.0, E, B);

    EXPECT_DOUBLE_EQ(E(0), 1.0);
    EXPECT_DOUBLE_EQ(E(1), 2.0);
    EXPECT_DOUBLE_EQ(E(2), 3.0);
    EXPECT_DOUBLE_EQ(B(0), 4.0);
    EXPECT_DOUBLE_EQ(B(1), 5.0);
    EXPECT_DOUBLE_EQ(B(2), 6.0);
}

// ---------------------------------------------------------------------------
// RF phase behavior
// ---------------------------------------------------------------------------
TEST_F(TravelingWaveTest, ApplyPhasePiOverTwoGivesMagneticField) {
    Vector_t<double, 3> R = {0.0, 0.0, -0.5};  // entry region
    Vector_t<double, 3> P = {0.0, 0.0, 1.0};
    Vector_t<double, 3> E = {0.0, 0.0, 0.0};
    Vector_t<double, 3> B = {0.0, 0.0, 0.0};

    tw_->setPhasem(Physics::pi / 2.0);
    tw_->phaseCore1_m = Physics::pi / 2.0;
    tw_->phaseCore2_m = Physics::pi / 2.0;
    tw_->phaseExit_m  = Physics::pi / 2.0;

    tw_->apply(R, P, 0.0, E, B);

    EXPECT_NEAR(E(0), 0.0, 1e-12);
    EXPECT_DOUBLE_EQ(B(1), -1.0);
}

// ---------------------------------------------------------------------------
// applyToReferenceParticle
// ---------------------------------------------------------------------------
TEST_F(TravelingWaveTest, ApplyToReferenceParticleEntry) {
    Vector_t<double, 3> R = {0.0, 0.0, -0.5};
    Vector_t<double, 3> P = {0.0, 0.0, 1.0};
    Vector_t<double, 3> E = {0.0, 0.0, 0.0};
    Vector_t<double, 3> B = {0.0, 0.0, 0.0};

    tw_->applyToReferenceParticle(R, P, 0.0, E, B);

    EXPECT_DOUBLE_EQ(E(0), 1.0);
}

// ---------------------------------------------------------------------------
// Fieldmap interaction / edge cases
// ---------------------------------------------------------------------------
TEST_F(TravelingWaveTest, FieldmapOutOfBounds) {
    fmap_->setOutOfBounds(true);

    Vector_t<double, 3> R = {0.0, 0.0, -0.5};
    Vector_t<double, 3> P = {0.0, 0.0, 1.0};
    Vector_t<double, 3> E = {0.0, 0.0, 0.0};
    Vector_t<double, 3> B = {0.0, 0.0, 0.0};

    tw_->apply(R, P, 0.0, E, B);

    // Out-of-bounds: no field is applied.
    EXPECT_DOUBLE_EQ(E(0), 0.0);
    EXPECT_DOUBLE_EQ(E(1), 0.0);
    EXPECT_DOUBLE_EQ(E(2), 0.0);
    EXPECT_TRUE(tw_->applyToReferenceParticle(R, P, 0.0, E, B));
}

TEST_F(TravelingWaveTest, IsInside) {
    EXPECT_TRUE(tw_->isInside({0.0, 0.0, 0.0}));
    EXPECT_TRUE(tw_->isInside({0.0, 0.0, 2.5}));
    EXPECT_FALSE(tw_->isInside({0.0, 0.0, -1.1}));
    EXPECT_FALSE(tw_->isInside({0.0, 0.0, 3.0}));
}

TEST_F(TravelingWaveTest, RadialExpansionIsLocalAndSurvivesCloning) {
    TravelingWaveRep wave("wave");
    EXPECT_FALSE(wave.usesLinearRadialExpansion());
    wave.setLinearRadialExpansion(true);
    TravelingWaveRep copy(wave);
    wave.setLinearRadialExpansion(false);
    EXPECT_TRUE(copy.usesLinearRadialExpansion());
    EXPECT_FALSE(wave.usesLinearRadialExpansion());
}

TEST_F(TravelingWaveTest, NativeAstraNonuniformKnotsAndRepeatedBody) {
    EXPECT_FALSE(tw_->astraReconstruction_m);
    const opalx::test::TemporaryDirectory directory("opalx-tw");
    const auto path = nativeMap(directory);
    // Two periods. Choose a quarter-turn transit per cell to isolate the shifted term.
    const double omega = 4 * std::acos(-1.) * Physics::c;
    const opalx::AstraTW map(path, omega, 7, 1. / 3., 0);
    using Vec = Vector_t<double, 3>;
    for (double z : {0., .375}) {
        Vec r({.002, -.004, z}), e(0.), b(0.);
        map.domain.add(map.host, r, e, b, 1., 0.);
        // Mean of left and right secants at the body entry is (4+8)/2 per metre.
        EXPECT_DOUBLE_EQ(e(2), .5);
        EXPECT_DOUBLE_EQ(e(0), -.006);
        EXPECT_DOUBLE_EQ(e(1), .012);
        EXPECT_NEAR(b(1), 0., 1.e-24);
        e = Vec(0.);
        b = Vec(0.);
        map.domain.add(map.host, r, e, b, 0., 1.);
        // One cell ahead, the field vanishes and the slope is (-16-4)/2.
        EXPECT_NEAR(e(2), 0., 1.e-14);
        EXPECT_NEAR(e(0), .010, 1.e-15);
        EXPECT_NEAR(b(1), .0005 * omega / (Physics::c * Physics::c), 1.e-24);
    }
    for (double z : {-.0625, .8125, .875}) {
        Vec r({0., 0., z}), e(0.), b(0.);
        map.domain.add(map.host, r, e, b, 1., 1.);
        EXPECT_DOUBLE_EQ(e(2), z == .875 ? 0. : .25);
    }
    const opalx::AstraTW filtered(path, omega, 7, 1. / 3., 1);
    EXPECT_NEAR(filtered.host(2).f, 1. / (8. / 3.), 1.e-15);
    EXPECT_DOUBLE_EQ(map.host(2).f, 1.);
    EXPECT_THROW(opalx::AstraTW(path, omega, 6, 1. / 3., 0), GeneralOpalException);
    EXPECT_THROW(opalx::AstraTW(path, omega, 7, .5, 0), GeneralOpalException);
}

TEST_F(TravelingWaveTest, NativeAstraRejectsOverflowInEndpointFit) {
    const opalx::test::TemporaryDirectory directory("opalx-tw");
    const auto path = (directory.path() / "overflow.dat").string();
    // The samples are finite and strictly increasing, but scaling by the first
    // interval makes the fourth moment of the endpoint fit overflow.
    std::ofstream(path) << "0.125 0.5 1 3\n0 0\n1e-100 1\n0.125 2\n0.25 0\n0.5 2\n0.625 0\n";
    EXPECT_THROW(
            opalx::AstraTW(path, 4 * Physics::pi * Physics::c, 7, 1. / 3., 0),
            GeneralOpalException);
}

TEST_F(TravelingWaveTest, NativeAstraElementAppliesParticleStageTimes) {
    using Vec = Vector_t<double, 3>;
    const std::array<Vec, 3> points{
            Vec{.002, -.004, 0.}, Vec{.002, -.004, .375}, Vec{.002, -.004, .875}};
    Beam beam;
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {points.size()}, 1., "RK4",
            opalx::spacecharge::CartesianDomainConfig3D{});
    const auto pc = bunch.getParticleContainer();
    pc->createParticles(points.size());
    const double omega = 4 * Physics::pi * Physics::c;
    TravelingWaveRep wave("NATIVE");
    initialiseNativeWave(wave, bunch, omega);

    // At stage one, the second particle is born a quarter RF cycle late.
    // It samples the same knot in the second period, in quadrature.
    const double dt = Physics::pi / omega;
    auto r          = Kokkos::create_mirror_view(pc->R.getView());
    auto h          = Kokkos::create_mirror_view(pc->dt.getView());
    for (std::size_t i = 0; i < points.size(); ++i) {
        r(i) = points[i];
        h(i) = i == 1 ? dt / 2 : dt;
    }
    Kokkos::deep_copy(pc->R.getView(), r);
    Kokkos::deep_copy(pc->dt.getView(), h);
    const Vec seedE{1., 2., 3.}, seedB{1.e-6, 2.e-6, 3.e-6};
    Kokkos::deep_copy(pc->E.getView(), seedE);
    Kokkos::deep_copy(pc->B.getView(), seedB);
    wave.applyAtTime(pc, {0., dt, 0., true});
    const auto e = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->E.getView());
    const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());

    // Normalized axial field 1/2, slopes 6 and -10 per metre, amplitude 2 MV/m.
    // The third point is on the excluded downstream boundary.
    const double bt       = -0.25 * 2.e6 * omega / (Physics::c * Physics::c);
    const Vec expectedE[] = {Vec{-12000., 24000., 1.e6}, Vec{-20000., 40000., 0.}, Vec(0.)};
    const Vec expectedB[] = {Vec(0.), Vec{.004 * bt, .002 * bt, 0.}, Vec(0.)};
    for (std::size_t i = 0; i < points.size(); ++i) {
        Vec refE(seedE), refB(seedB);
        EXPECT_FALSE(wave.applyToReferenceParticle(points[i], {}, dt - h(i), refE, refB));
        for (int j = 0; j < 3; ++j) {
            EXPECT_NEAR(e(i)[j], seedE[j] + expectedE[i][j], 1.e-8);
            EXPECT_NEAR(b(i)[j], seedB[j] + expectedB[i][j], 1.e-17);
            EXPECT_NEAR(refE[j], e(i)[j], 1.e-8);
            EXPECT_NEAR(refB[j], b(i)[j], 1.e-17);
        }
    }
    wave.goOffline();
}

TEST_F(TravelingWaveTest, NativeAstraRespectsApertureInBodyAndFringes) {
    using Vec = Vector_t<double, 3>;
    // The first point is on the aperture edge. The next two miss the ellipse
    // in the fringes. All three longitudinal positions have nonzero fields.
    const std::array<Vec, 4> points{
            Vec{.01, 0., 0.}, Vec{.008, .004, -.0625}, Vec{0., .006, .8125},
            Vec{.002, .001, -.0625}};
    Beam beam;
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {points.size()}, 1., "RK4",
            opalx::spacecharge::CartesianDomainConfig3D{});
    const auto pc = bunch.getParticleContainer();
    pc->createParticles(points.size());
    TravelingWaveRep wave("NATIVE");
    initialiseNativeWave(wave, bunch, 4 * Physics::pi * Physics::c);
    wave.setAperture(ApertureType::ELLIPTICAL, {.01, .005});
    wave.setPhase(Physics::pi / 4);
    const Vec seedE{1., 2., 3.}, seedB{1.e-6, 2.e-6, 3.e-6};
    auto r = Kokkos::create_mirror_view(pc->R.getView());
    for (std::size_t i = 0; i < points.size(); ++i)
        r(i) = points[i];
    Kokkos::deep_copy(pc->R.getView(), r);
    Kokkos::deep_copy(pc->E.getView(), seedE);
    Kokkos::deep_copy(pc->B.getView(), seedB);
    wave.applyAtTime(pc, {0.});
    const auto e = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->E.getView());
    const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());
    for (std::size_t i = 0; i < points.size(); ++i) {
        SCOPED_TRACE(i);
        EXPECT_EQ(wave.isInside(points[i]), i == 3);
        Vec scalarE(seedE), scalarB(seedB), refE(seedE), refB(seedB);
        wave.apply(points[i], {}, 0., scalarE, scalarB);
        // Only the geometric body can intercept the reference particle.
        EXPECT_EQ(wave.applyToReferenceParticle(points[i], {}, 0., refE, refB), i == 0);
        for (int j = 0; j < 3; ++j) {
            if (i != 3) {
                EXPECT_DOUBLE_EQ(e(i)[j], seedE[j]);
                EXPECT_DOUBLE_EQ(b(i)[j], seedB[j]);
            }
            EXPECT_NEAR(scalarE[j], e(i)[j], 1.e-8);
            EXPECT_NEAR(scalarB[j], b(i)[j], 1.e-17);
            EXPECT_NEAR(refE[j], e(i)[j], 1.e-8);
            EXPECT_NEAR(refB[j], b(i)[j], 1.e-17);
        }
    }
    EXPECT_NEAR(e(3)[2], seedE[2] + 5.e5 / std::sqrt(2.), 1.e-8);
    EXPECT_NE(b(3)[1], seedB[1]);
}

TEST_F(TravelingWaveTest, NativeAstraRetunesBothQuadraturesAndMagneticField) {
    using Vec = Vector_t<double, 3>;
    Beam beam;
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {2}, 1., "RK4", opalx::spacecharge::CartesianDomainConfig3D{});
    const auto pc = bunch.getParticleContainer();
    pc->createParticles(2);
    const double omega = 4 * Physics::pi * Physics::c;
    TravelingWaveRep original("NATIVE");
    initialiseNativeWave(original, bunch, omega);
    TravelingWaveRep wave(original);
    std::unique_ptr<Channel> channel(wave.getChannel("FREQUENCY"));
    ASSERT_TRUE(channel);
    const double tuned = omega / 2;
    ASSERT_TRUE(channel->set(tuned));
    const double t = Physics::pi / (2 * tuned);
    auto r         = Kokkos::create_mirror_view(pc->R.getView());
    r(0)           = Vec{.002, 0., -.0625};
    r(1)           = Vec{.002, 0., 0.};
    Kokkos::deep_copy(pc->R.getView(), r);
    Kokkos::deep_copy(pc->E.getView(), Vec(0.));
    Kokkos::deep_copy(pc->B.getView(), Vec(0.));
    wave.applyAtTime(pc, {t});
    const auto e = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->E.getView());
    const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());

    // At the body entrance the cell transit phase is now pi/4. The shifted
    // knot has f=0, d=-10/m, so q=-1/2 and dq=-(10 sqrt(2)+6)/m.
    const double fringeBy = -.002 * 2.e6 * .25 * tuned / (2 * Physics::c * Physics::c);
    EXPECT_NEAR(b(0)[1], fringeBy, 1.e-17);
    EXPECT_NEAR(e(1)[2], 1.e6, 1.e-8);
    EXPECT_NEAR(e(1)[0], -2000. * (10 * std::sqrt(2.) + 6.), 1.e-8);
    for (int i = 0; i < 2; ++i) {
        Vec scalarE(0.), scalarB(0.), refE(0.), refB(0.);
        wave.apply(r(i), {}, t, scalarE, scalarB);
        EXPECT_FALSE(wave.applyToReferenceParticle(r(i), {}, t, refE, refB));
        for (int j = 0; j < 3; ++j) {
            EXPECT_NEAR(scalarE[j], e(i)[j], 1.e-8);
            EXPECT_NEAR(scalarB[j], b(i)[j], 1.e-17);
            EXPECT_NEAR(refE[j], e(i)[j], 1.e-8);
            EXPECT_NEAR(refB[j], b(i)[j], 1.e-17);
        }
    }

    // A nonpositive frequency or a singular cell phase must preserve the last tuning.
    EXPECT_THROW(wave.setFrequency(-tuned), GeneralOpalException);
    EXPECT_THROW(wave.setFrequency(2 * omega), GeneralOpalException);
    EXPECT_DOUBLE_EQ(wave.getFrequency(), tuned);
    Vec electric(0.), magnetic(0.);
    wave.apply(r(0), {}, t, electric, magnetic);
    EXPECT_NEAR(magnetic[1], fringeBy, 1.e-17);
    magnetic = 0.;
    original.apply(r(0), {}, t / 2, electric, magnetic);
    EXPECT_NEAR(magnetic[1], 2 * fringeBy, 1.e-17);
    static_cast<RFCavity&>(wave).setFrequency(omega);
    magnetic = 0.;
    wave.apply(r(0), {}, t / 2, electric, magnetic);
    EXPECT_NEAR(magnetic[1], 2 * fringeBy, 1.e-17);
}
