#include "AbsBeamline/Solenoid.h"
#include "AbstractObjects/OpalData.h"
#include "Algorithms/DefaultVisitor.h"
#include "Algorithms/IndexMap.h"
#include "Algorithms/OrbitThreader.h"
#include "Algorithms/PartData.h"
#include "Algorithms/StepSizeConfig.h"
#include "BeamlineCore/DriftRep.h"
#include "BeamlineCore/MarkerRep.h"
#include "BeamlineCore/MultipoleRep.h"
#include "BeamlineCore/RBendRep.h"
#include "BeamlineCore/RFCavityRep.h"
#include "BeamlineCore/SBendRep.h"
#include "BeamlineCore/SolenoidRep.h"
#include "BeamlineCore/TravelingWaveRep.h"
#include "BeamlineGeometry/Geometry.h"
#include "Beamlines/Beamline.h"
#include "Elements/OpalBeamline.h"
#include "Elements/OpalSolenoid.h"
#include "Fields/Fieldmap.h"
#include "Physics/Units.h"
#include "Structure/Beam.h"
#include "Structure/DataSink.h"
#include "Structure/FieldSolverCmd.h"
#include "Structure/MeshGenerator.h"
#include "Utilities/GeneralOpalException.h"
#include "Utilities/Options.h"
#include "ValueDefinitions/RealVariable.h"

#include "gtest/gtest.h"

#include "../TemporaryDirectory.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

class SolenoidPlacementTest : public ::testing::Test {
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
        oldInputFn_                       = OpalData::getInstance()->getInputFn();
        Options::enableLinearTransferMaps = false;
        directory_.create("opalx-solenoid");
        const auto* info = ::testing::UnitTest::GetInstance()->current_test_info();
        // Give diagnostic writers an absolute stem so their files stay in this directory.
        testStem_ = (directory_.path() / (std::string("solenoid_") + info->name())).string();
        OpalData::getInstance()->storeInputFn(testStem_ + ".opal");
        OpalData::getInstance()->setOpenMode(OpalData::OpenMode::WRITE);
    }

    void TearDown() override {
        Options::enableLinearTransferMaps = false;
        Fieldmap::freeMap(fieldmapFile_.string());
        dataSink_m.reset();
        fsCmdBase_m.reset();
        OpalData::getInstance()->storeInputFn(oldInputFn_);
        directory_.reset();
    }

    class TestableFieldSolverCmd : public FieldSolverCmd {
    public:
        void setType(const std::string& t) {
            Attributes::setPredefinedString(this->itsAttr[FIELDSOLVER::TYPE], t);
        }

        void setBCX(const std::string& bc) {
            Attributes::setPredefinedString(this->itsAttr[FIELDSOLVER::BCFFTX], bc);
        }

        void setBCY(const std::string& bc) {
            Attributes::setPredefinedString(this->itsAttr[FIELDSOLVER::BCFFTY], bc);
        }

        void setBCZ(const std::string& bc) {
            Attributes::setPredefinedString(this->itsAttr[FIELDSOLVER::BCFFTZ], bc);
        }
    };

    std::shared_ptr<PartBunch_t> makeBunch(const size_t numParticles) {
        dataSink_m       = std::make_shared<DataSink>();
        const auto fsCmd = std::make_shared<TestableFieldSolverCmd>();
        fsCmdBase_m      = fsCmd;
        fsCmd->setType("NONE");
        fsCmd->setNX(8);
        fsCmd->setNY(8);
        fsCmd->setNZ(8);
        fsCmd->setBCX("PERIODIC");
        fsCmd->setBCY("PERIODIC");
        fsCmd->setBCZ("PERIODIC");

        auto beam    = std::make_shared<Beam>();
        Beam* opBeam = Beam::find("UNNAMED_BEAM");
        EXPECT_NE(opBeam, nullptr);

        auto bunch = std::make_shared<PartBunch_t>(
                /*qi=*/std::vector{1.0}, /*mi=*/std::vector{1.0},
                /*beams=*/std::vector<Beam*>{opBeam},
                /*totalParticlesPerBeam=*/std::vector<size_t>{numParticles},
                /*lbt=*/1.0, /*integration_method=*/"LF2",
                opalx::spacecharge::CartesianDomainConfig3D{.periodicParticleBoundary = true});
        bunch->getParticleContainer()->createParticles(numParticles);
        return bunch;
    }

    std::filesystem::path writeXZFieldmap(
            const std::string& filename, double zBeginCm, double zEndCm, int nz, double rBeginCm,
            double rEndCm, int nr, double bzValue = 1.0, double brValue = 0.0) {
        fieldmapFile_ = directory_.path() / filename;
        std::ofstream out(fieldmapFile_);
        out << "2DMagnetoStatic XZ\n";
        out << zBeginCm << " " << zEndCm << " " << nz - 1 << "\n";
        out << rBeginCm << " " << rEndCm << " " << nr - 1 << "\n";
        for (int ir = 0; ir < nr; ++ir) {
            for (int iz = 0; iz < nz; ++iz) {
                out << bzValue << " " << brValue << "\n";
            }
        }
        return fieldmapFile_;
    }

    std::filesystem::path outputPath(const std::string& suffix) const { return testStem_ + suffix; }

    static std::tuple<double, double, double> parsePositionLine(const std::string& line) {
        const auto quote = line.rfind('"');
        EXPECT_NE(quote, std::string::npos);
        std::istringstream values(line.substr(quote + 1));
        double z = 0.0, x = 0.0, y = 0.0;
        values >> z >> x >> y;
        return {z, x, y};
    }

    static std::vector<std::string> splitWhitespace(const std::string& line) {
        std::vector<std::string> tokens;
        std::istringstream in(line);
        std::string token;
        while (in >> token) {
            tokens.push_back(token);
        }
        return tokens;
    }

    opalx::test::TemporaryDirectory directory_;
    std::string oldInputFn_;
    std::string testStem_;
    std::filesystem::path fieldmapFile_;
    std::shared_ptr<FieldSolverCmd> fsCmdBase_m;
    std::shared_ptr<DataSink> dataSink_m;
};

class DummyBeamline final : public Beamline {
public:
    DummyBeamline() : Beamline("dummy") {}

    ElementType getType() const override { return ElementType::BEAMLINE; }
    Geometry& getGeometry() override { return geometry_; }
    const Geometry& getGeometry() const override { return geometry_; }
    void accept(BeamlineVisitor& visitor) const override { visitor.visitBeamline(*this); }
    ElementBase* clone() const override { return new DummyBeamline(*this); }
    void iterate(BeamlineVisitor&, bool) const override {}

private:
    Geometry geometry_{Geometry::makeNull()};
};

TEST_F(SolenoidPlacementTest, FieldMapEdgesAndSupportEnvelopeFollowFieldMap) {
    const auto mapFile = writeXZFieldmap("solenoid_edges.map", -5.0, 15.0, 4, 0.0, 3.0, 3);

    SolenoidRep solenoid("SOL1");
    solenoid.getGeometry().setElementLength(1.0);
    solenoid.setFieldMapFN(mapFile.string());
    solenoid.setElementPosition(1.0);

    try {
        solenoid.initialise(nullptr);
    } catch (const OpalException& ex) {
        FAIL() << ex.where() << ": " << ex.what();
    } catch (...) {
        FAIL() << "non-OPAL exception";
    }

    double fieldBegin = 0.0, fieldEnd = 0.0;
    solenoid.getFieldExtent(fieldBegin, fieldEnd);

    double bodyBegin = 0.0, bodyEnd = 0.0;
    bodyBegin = 0.0;
    bodyEnd   = solenoid.getGeometry().getElementLength();

    EXPECT_NEAR(solenoid.getGeometry().getElementLength(), 1.0, 1e-12);
    EXPECT_NEAR(fieldBegin, -0.05, 1e-12);
    EXPECT_NEAR(fieldEnd, 0.15, 1e-12);
    EXPECT_NEAR(bodyBegin, 0.0, 1e-12);
    EXPECT_NEAR(bodyEnd, 1.0, 1e-12);
    EXPECT_NEAR(solenoid.getGeometry().getEdgeToBegin().getOrigin()(2), 0.0, 1e-12);
    EXPECT_NEAR(solenoid.getGeometry().getEdgeToEnd().getOrigin()(2), 1.0, 1e-12);
    EXPECT_TRUE(solenoid.isInside({0.0, 0.0, 0.00}));
    EXPECT_TRUE(solenoid.isInside({0.0, 0.0, 0.14}));
    EXPECT_FALSE(solenoid.isInside({0.0, 0.0, 0.20}));

    double horizontalRadius = 0.0;
    double verticalRadius   = 0.0;
    ASSERT_NO_THROW({
        const bool hasSupport = solenoid.getSupportEnvelope(horizontalRadius, verticalRadius);
        ASSERT_TRUE(hasSupport);
    });
    EXPECT_NEAR(horizontalRadius, 0.03, 1e-12);
    EXPECT_NEAR(verticalRadius, 0.03, 1e-12);
}

TEST_F(SolenoidPlacementTest, NodalModeRequiresAstraMagnetostaticMap) {
    // The REAL exemplar registers P0, which OpalSolenoid::update() needs for scaling.
    static RealVariable variables;
    OpalSolenoid input;
    auto& choice = input.itsAttr[OpalSolenoid::RECONSTRUCTION];
    EXPECT_EQ(Attributes::getString(choice), "FOURIER");
    Attributes::setPredefinedString(choice, "ASTRA");
    const auto file = writeXZFieldmap("xz.map", 0., 10., 4, 0., 3., 3);
    Attributes::setString(input.itsAttr[OpalSolenoid::FMAPFN], file.string());
    input.update();
    auto* solenoid = dynamic_cast<SolenoidRep*>(input.getElement());
    ASSERT_NE(solenoid, nullptr);
    EXPECT_THROW(solenoid->initialise(nullptr), GeneralOpalException);
}

TEST_F(SolenoidPlacementTest, NodalAndFourierElementsShareMapWithoutChangingDefault) {
    // The single Fourier coefficient is 0.6 after normalization. The nodal
    // profile is (96 + i³) / 160 at z = i/8 m, with a nonzero cubic Br term.
    fieldmapFile_ = directory_.path() / "solenoid_cubic.map";
    {
        std::ofstream out(fieldmapFile_);
        out << "AstraMagnetoStatic 1 TRUE\n";
        for (int i = -4; i <= 4; ++i)
            out << i / 8. << " " << 96 + i * i * i << "\n";
    }
    const std::vector<Vector_t<double, 3>> points{
            {0., 0., -.5}, {.03, -.04, .25 / 8}, {.01, .02, .5}};
    auto bunch = makeBunch(points.size());
    SolenoidRep fourier("FOURIER"), prototype("ASTRA");
    fourier.setFieldMapFN(fieldmapFile_.string());
    fourier.initialise(bunch.get());
    fourier.goOnline(0.);
    prototype.setFieldMapFN(fieldmapFile_.string());
    prototype.setAstraReconstruction(true);
    prototype.setKS(2.);
    prototype.setDKS(-.25);
    SolenoidRep nodal(prototype);
    nodal.initialise(bunch.get());
    nodal.goOnline(0.);

    const auto pc = bunch->getParticleContainer();
    auto coords   = Kokkos::create_mirror_view(pc->R.getView());
    for (size_t i = 0; i < points.size(); ++i)
        coords(i) = points[i];
    Kokkos::deep_copy(pc->R.getView(), coords);
    const Vector_t<double, 3> initial{1., 2., 3.};
    Kokkos::deep_copy(pc->B.getView(), initial);
    nodal.apply(pc);
    const auto device = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());

    // Centered differences of i³ give 3i²+1, 6i, 6. Interpolate each at i=1/4.
    const double d = 1.75 * 8 / 160, dd = 1.5 * 64 / 160, ddd = 6. * 512 / 160;
    const double brOverR                 = -d / 2 + .0025 * ddd / 16;
    const Vector_t<double, 3> expected[] = {
            {0., 0., .2},
            {.03 * brOverR, -.04 * brOverR, 96.25 / 160 - .0025 * dd / 4},
            {0., 0., 0.}};
    for (size_t i = 0; i < points.size(); ++i) {
        Vector_t<double, 3> e(0.), b(initial), ref(initial);
        nodal.apply(points[i], {}, 0., e, b);
        EXPECT_FALSE(nodal.applyToReferenceParticle(points[i], {}, 0., e, ref));
        for (int j = 0; j < 3; ++j) {
            const double unit = expected[i](j);
            EXPECT_NEAR(b(j), initial(j) + 1.75 * unit, 1e-13);
            EXPECT_NEAR(device(i)[j], initial(j) + 1.75 * unit, 1e-13);
            EXPECT_NEAR(ref(j), initial(j) + 2. * unit, 1e-13);
        }
    }
    Vector_t<double, 3> e(0.), b(0.);
    fourier.apply(points[1], {}, 0., e, b);
    EXPECT_DOUBLE_EQ(b(0), 0.);
    EXPECT_DOUBLE_EQ(b(1), 0.);
    EXPECT_NEAR(b(2), .6, 1e-14);
    nodal.goOffline();
}

TEST_F(SolenoidPlacementTest, LatticeExportsUseFieldMapEdgesAndSolenoidMeshType) {
    const auto mapFile = writeXZFieldmap("solenoid_lattice.map", -5.0, 15.0, 4, 0.0, 3.0, 3);

    SolenoidRep solenoid("SOL1");
    solenoid.getGeometry().setElementLength(1.0);
    solenoid.setFieldMapFN(mapFile.string());
    solenoid.setElementPosition(1.0);

    auto bunch = makeBunch(0);
    DummyBeamline beamlineForVisitor;
    DefaultVisitor visitor(beamlineForVisitor, false, false);
    OpalBeamline beamline;
    try {
        beamline.visit(solenoid, visitor, *bunch);
    } catch (const OpalException& ex) {
        FAIL() << ex.where() << ": " << ex.what();
    } catch (...) {
        FAIL() << "non-OPAL exception";
    }
    ASSERT_NO_THROW(beamline.compute3DLattice());

    const auto elements = beamline.getElements();
    ASSERT_EQ(elements.size(), 1u);
    const auto& placedComponent = *elements.begin();
    EXPECT_NEAR(beamline.getNominalEntryTransform(placedComponent).getOrigin()(2), 1.0, 1e-12);
    EXPECT_NEAR(beamline.getNominalExitTransform(placedComponent).getOrigin()(2), 2.0, 1e-12);
    EXPECT_EQ(beamline.getElements(Vector_t<double, 3>(0.0, 0.0, 1.10)).size(), 1u);
    EXPECT_TRUE(beamline.getElements(Vector_t<double, 3>(0.0, 0.0, 1.30)).empty());

    ASSERT_NO_THROW(beamline.save3DLattice());

    std::ifstream txt(outputPath("_ElementPositions.txt"));
    ASSERT_TRUE(txt.is_open());

    std::string textLine;
    bool foundBegin = false;
    bool foundEnd   = false;
    while (std::getline(txt, textLine)) {
        if (textLine.find("\"BEGIN: SOL1\"") != std::string::npos) {
            const auto [z, x, y] = parsePositionLine(textLine);
            const auto entry     = beamline.getNominalEntryTransform(placedComponent).getOrigin();
            EXPECT_NEAR(z, entry(2), 1e-12);
            EXPECT_NEAR(x, entry(0), 1e-12);
            EXPECT_NEAR(y, entry(1), 1e-12);
            foundBegin = true;
        } else if (textLine.find("\"END: SOL1\"") != std::string::npos) {
            const auto [z, x, y] = parsePositionLine(textLine);
            const auto exit      = beamline.getNominalExitTransform(placedComponent).getOrigin();
            EXPECT_NEAR(z, exit(2), 1e-12);
            EXPECT_NEAR(x, exit(0), 1e-12);
            EXPECT_NEAR(y, exit(1), 1e-12);
            foundEnd = true;
        }
    }
    EXPECT_TRUE(foundBegin);
    EXPECT_TRUE(foundEnd);

    std::ifstream py(outputPath("_ElementPositions.py"));
    ASSERT_TRUE(py.is_open());
    const std::string script(
            (std::istreambuf_iterator<char>(py)), std::istreambuf_iterator<char>());
    EXPECT_NE(script.find("color = [5]"), std::string::npos);
    EXPECT_NE(script.find("numVertices = [432]"), std::string::npos);
    EXPECT_NE(
            script.find("os.path.getmtime(script_file) > os.path.getmtime(vtk_file)"),
            std::string::npos);
}

TEST_F(SolenoidPlacementTest, LinearTransferMapUsesTabulatedFieldMap) {
    const auto mapFile = writeXZFieldmap("solenoid_transfer.map", 0.0, 20.0, 21, 0.0, 3.0, 4, 0.1);

    auto bunch = makeBunch(0);
    DummyBeamline beamlineForVisitor;
    DefaultVisitor visitor(beamlineForVisitor, false, false);

    SolenoidRep solenoid("SOL_MAP");
    solenoid.getGeometry().setElementLength(0.2);
    solenoid.setFieldMapFN(mapFile.string());
    solenoid.setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector_t<double, 3>(0.0), Quaternion()));
    solenoid.fixPosition();

    OpalBeamline beamline;
    beamline.visit(solenoid, visitor, *bunch);
    beamline.prepareSections();
    beamline.activateElements();

    StepSizeConfig stepSizes;
    stepSizes.push_back(1.0e-11, 0.25, 128);
    stepSizes.resetIterator();

    Options::enableLinearTransferMaps = true;
    PartData reference(1.0, 9.382720813e8, 1.0e6);
    OrbitThreader threader(
            reference, Vector_t<double, 3>(0.0), Vector_t<double, 3>(0.0, 0.0, 1.0), 0.0, 0.0, 0.0,
            1.0e-11, stepSizes, beamline, /*isDesignBeam=*/true);
    ASSERT_NO_THROW(threader.execute());

    const auto elements = beamline.getElements();
    ASSERT_EQ(elements.size(), 1u);
    const auto& maps = (*elements.begin())->getLinearTransferMaps();
    ASSERT_EQ(maps.size(), 1u);
    EXPECT_NEAR(
            maps.front().map->metadata().exit.pathLength
                    - maps.front().map->metadata().entrance.pathLength,
            0.2, 2.0e-5);
    double transverseCoupling = 0.0;
    for (int row = 0; row < 4; ++row) {
        for (int column = 0; column < 4; ++column) {
            ASSERT_TRUE(std::isfinite(maps.front().map->matrix()(row, column)));
            if ((row < 2) != (column < 2)) {
                transverseCoupling += std::abs(maps.front().map->matrix()(row, column));
            }
        }
    }
    EXPECT_GT(transverseCoupling, 1.0e-8);
}

TEST_F(SolenoidPlacementTest, ElementPositionsSDDSMarksSolenoidColumn) {
    auto solenoid = std::make_shared<SolenoidRep>("SOL1");

    IndexMap map;
    IndexMap::value_t elements;
    elements.insert(solenoid);
    map.add(1.0, 2.0, elements);
    map.saveSDDS(0.0);

    std::ifstream sdds(outputPath("_ElementPositions.sdds"));
    ASSERT_TRUE(sdds.is_open());

    std::string line;
    bool foundSolenoidRow = false;
    while (std::getline(sdds, line)) {
        if (line.find("\"SOL1\"") == std::string::npos) {
            continue;
        }

        const auto tokens = splitWhitespace(line);
        ASSERT_GE(tokens.size(), 12u);
        EXPECT_EQ(tokens[7], "1");
        EXPECT_EQ(tokens[10], "0");
        foundSolenoidRow = true;
    }
    EXPECT_TRUE(foundSolenoidRow);
}

TEST_F(SolenoidPlacementTest, SBendMeshesAsCurvedDipole) {
    SBendRep bend("B1");
    bend.getGeometry() = Geometry::makeSBend(1.0, Physics::pi / 2.0);
    bend.setAperture(ApertureType::RECTANGULAR, {0.2, 0.1, 1.0});

    MeshGenerator mesh;
    mesh.add(bend);
    mesh.write(testStem_);

    std::ifstream py(outputPath("_ElementPositions.py"));
    ASSERT_TRUE(py.is_open());
    const std::string script(
            (std::istreambuf_iterator<char>(py)), std::istreambuf_iterator<char>());
    EXPECT_NE(script.find("color = [1]"), std::string::npos);
    EXPECT_NE(script.find("numVertices = [76]"), std::string::npos);
    EXPECT_EQ(script.find("triangles = []]"), std::string::npos);
}

TEST_F(SolenoidPlacementTest, DefaultUnboundedApertureIsNotADriftMeshReference) {
    MarkerRep marker("M1");
    double minor = 0.0;
    double major = 0.0;
    EXPECT_FALSE(MeshGenerator::getTransverseSupport(marker, minor, major));

    SBendRep bend("B1");
    bend.setAperture(ApertureType::RECTANGULAR, {2.0, 1.0, 1.0});
    ASSERT_TRUE(MeshGenerator::getTransverseSupport(bend, minor, major));
    EXPECT_DOUBLE_EQ(minor, 2.0);
    EXPECT_DOUBLE_EQ(major, 1.0);

    MeshGenerator mesh;
    mesh.add(marker);
    mesh.write(testStem_);

    std::ifstream py(outputPath("_ElementPositions.py"));
    ASSERT_TRUE(py.is_open());
    const std::string script(
            (std::istreambuf_iterator<char>(py)), std::istreambuf_iterator<char>());
    EXPECT_NE(script.find("numVertices = [0]"), std::string::npos);
    EXPECT_NE(script.find("triangles = [[ ]]"), std::string::npos);
}

TEST_F(SolenoidPlacementTest, EmptyMeshSerializesAsValidPython) {
    RBendRep bend("RB1");

    MeshGenerator mesh;
    mesh.add(bend);
    mesh.write(testStem_);

    std::ifstream py(outputPath("_ElementPositions.py"));
    ASSERT_TRUE(py.is_open());
    const std::string script(
            (std::istreambuf_iterator<char>(py)), std::istreambuf_iterator<char>());
    EXPECT_NE(script.find("numVertices = [0]"), std::string::npos);
    EXPECT_NE(script.find("triangles = [[ ]]"), std::string::npos);
}

TEST_F(SolenoidPlacementTest, DriftMeshesAsBlueCylinderUsingFirstNonDriftReference) {
    const auto mapFile = writeXZFieldmap("solenoid_drift_mesh.map", -5.0, 15.0, 4, 0.0, 3.0, 3);

    DriftRep drift("DR1");
    drift.getGeometry().setElementLength(0.5);
    drift.setElementPosition(0.0);

    SolenoidRep solenoid("SOL1");
    solenoid.getGeometry().setElementLength(1.0);
    solenoid.setFieldMapFN(mapFile.string());
    solenoid.setElementPosition(0.5);

    auto bunch = makeBunch(0);
    DummyBeamline beamlineForVisitor;
    DefaultVisitor visitor(beamlineForVisitor, false, false);
    OpalBeamline beamline;
    beamline.visit(drift, visitor, *bunch);
    beamline.visit(solenoid, visitor, *bunch);
    beamline.compute3DLattice();
    beamline.save3DLattice();

    std::ifstream py(outputPath("_ElementPositions.py"));
    ASSERT_TRUE(py.is_open());
    const std::string script(
            (std::istreambuf_iterator<char>(py)), std::istreambuf_iterator<char>());
    EXPECT_NE(script.find("color = [8, 5]"), std::string::npos);
    EXPECT_NE(script.find("numVertices = [144, 432]"), std::string::npos);
}

TEST_F(SolenoidPlacementTest, QuadrupoleMeshesAsPoleBodyRatherThanGenericCylinder) {
    MultipoleRep quadrupole("Q1");
    quadrupole.getGeometry().setElementLength(0.4);
    quadrupole.setElementPosition(0.0);
    quadrupole.setAperture(ApertureType::ELLIPTICAL, std::vector<double>{0.02, 0.03, 1.0});
    quadrupole.setNormalComponent(1, 1.0);

    auto bunch = makeBunch(0);
    DummyBeamline beamlineForVisitor;
    DefaultVisitor visitor(beamlineForVisitor, false, false);
    OpalBeamline beamline;
    beamline.visit(quadrupole, visitor, *bunch);
    beamline.compute3DLattice();
    beamline.save3DLattice();

    std::ifstream py(outputPath("_ElementPositions.py"));
    ASSERT_TRUE(py.is_open());
    const std::string script(
            (std::istreambuf_iterator<char>(py)), std::istreambuf_iterator<char>());
    EXPECT_NE(script.find("color = [2]"), std::string::npos);
    EXPECT_NE(script.find("numVertices = [32]"), std::string::npos);
}

TEST_F(SolenoidPlacementTest, RFCavityMeshesAsBulgedCellStructure) {
    RFCavityRep cavity("RFC1");
    cavity.getGeometry().setElementLength(0.7);
    cavity.setElementPosition(0.0);
    cavity.setAperture(ApertureType::ELLIPTICAL, std::vector<double>{0.02, 0.03, 1.0});

    MeshGenerator mesh;
    mesh.add(cavity);
    mesh.write(testStem_);

    std::ifstream py(outputPath("_ElementPositions.py"));
    ASSERT_TRUE(py.is_open());
    const std::string script(
            (std::istreambuf_iterator<char>(py)), std::istreambuf_iterator<char>());
    EXPECT_NE(script.find("color = [6]"), std::string::npos);
    EXPECT_NE(script.find("numVertices = [1008]"), std::string::npos);
}

TEST_F(SolenoidPlacementTest, TravelingWaveExportUsesConfiguredCellCount) {
    TravelingWaveRep travelingWave("TW1");
    travelingWave.getGeometry().setElementLength(0.8);
    travelingWave.setElementPosition(0.0);
    travelingWave.setAperture(ApertureType::ELLIPTICAL, std::vector<double>{0.02, 0.03, 1.0});

    for (const auto& [cells, vertices] : std::vector<std::pair<int, int>>{{2, 1548}, {26, 15372}}) {
        SCOPED_TRACE(cells);
        travelingWave.setNumCells(cells);
        MeshGenerator mesh;
        mesh.add(travelingWave);
        mesh.write(testStem_);

        std::ifstream py(outputPath("_ElementPositions.py"));
        ASSERT_TRUE(py.is_open());
        const std::string script(
                (std::istreambuf_iterator<char>(py)), std::istreambuf_iterator<char>());
        EXPECT_NE(script.find("color = [7]"), std::string::npos);
        EXPECT_NE(
                script.find("numVertices = [" + std::to_string(vertices) + "]"), std::string::npos);
    }
}
