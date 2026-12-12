/** @file TestCyclotronMapCells.cpp
 * @brief Bilinear interpolation events inside one sector; C++ fixtures, no input runs.
 */
#include <gtest/gtest.h>
#include <array>
#include <bit>
#include <cmath>
#include <fstream>
#include <memory>
#include "../TemporaryDirectory.h"
#include "AbsBeamline/CyclotronSector.h"
#include "AbstractObjects/OpalData.h"
#include "Algorithms/ClosedOrbitInitialState.h"
#include "Algorithms/DefaultVisitor.h"
#include "Algorithms/ExternalFieldRayTracker.h"
#include "Algorithms/OrbitThreaderDiagnostics.h"
#include "BeamlineGeometry/Geometry.h"
#include "Beamlines/Beamline.h"
#include "Beamlines/FlaggedBeamline.h"
#include "Elements/OpalBeamline.h"
#include "Ippl.h"
#include "PartBunch/PartBunch.h"
#include "Structure/Beam.h"
#include "Utilities/Options.h"
#include "Utility/Inform.h"
extern Inform* gmsg;
namespace {
    using State         = ExternalFieldRayTracker::State;
    using Method        = ExternalFieldRayTracker::IntegrationMethod;
    constexpr double dt = 1e-10, mass = 938272088.16;
    class Line : public Beamline {
    public:
        Line() : Beamline("cell fixture") {}
        ElementType getType() const override { return ElementType::BEAMLINE; }
        Geometry& getGeometry() override { return geometry; }
        const Geometry& getGeometry() const override { return geometry; }
        void accept(BeamlineVisitor& v) const override { v.visitBeamline(*this); }
        ElementBase* clone() const override { return new Line(*this); }
        void iterate(BeamlineVisitor&, bool) const override {}
        Geometry geometry{Geometry::makeNull()};
    };
    double difference(const State& a, const State& b) {
        // Numerical fixture units: positions/path scaled by 1 m, momentum by 1 mc.
        double error = 0;
        for (unsigned k = 0; k < 3; ++k) {
            error = std::hypot(
                    error, (a.position[k] - b.position[k])
                                   - (a.positionCorrection[k] - b.positionCorrection[k]));
            error = std::hypot(error, a.momentum[k] - b.momentum[k]);
        }
        return error;
    }
    std::array<double, 13> values(const State& a) {
        return {a.position[0],
                a.position[1],
                a.position[2],
                a.momentum[0],
                a.momentum[1],
                a.momentum[2],
                a.time,
                a.pathLength,
                a.positionCorrection[0],
                a.positionCorrection[1],
                a.positionCorrection[2],
                a.timeCorrection,
                a.pathLengthCorrection};
    }
    void expectSame(const State& a, const State& b) {
        const auto x = values(a), y = values(b);
        for (unsigned k = 0; k < x.size(); ++k)
            EXPECT_EQ(std::bit_cast<std::uint64_t>(x[k]), std::bit_cast<std::uint64_t>(y[k])) << k;
    }
    class CyclotronMapCellsTest : public ::testing::Test {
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
            oldInput = OpalData::getInstance()->getInputFn();
            directory.create("opalx-cyclotron-cells", ippl::Comm->getCommunicator());
            OpalData::getInstance()->storeInputFn((directory.path() / "cells.opal").string());
            const auto file =
                    (directory.path() / ("map-" + std::to_string(ippl::Comm->rank()) + ".dat"))
                            .string();
            std::ofstream out(file);
            out << "1000 100 0 5.625\n";
            for (int i = 0; i < 13; ++i)
                out << "header ";
            out << "5 8 a b c d e 2 a b c d 0.100000000E+01-0.100000000E+01 a b c d e f LREC= a b "
                   "c d e\n";
            constexpr double angular[]{1., 1.25, .8, 1.45, .9, 1.1, .7, 1.35};
            for (unsigned i = 0; i < 5; ++i) {
                if (i) out << "a b c d e f\n";
                for (unsigned channel = 0; channel < 4; ++channel)
                    for (unsigned j = 0; j < 8; ++j)
                        out << (channel == 0 ? 10 * (1 + 0.1 * i) * angular[j] : 0) << ' ';
                out << '\n';
            }
            out.close();
            map   = CyclotronSectorFieldMap::read(file);
            beam  = std::make_unique<Beam>();
            bunch = std::make_unique<PartBunch_t>(
                    std::vector<double>{1}, std::vector<double>{beam->getMass()},
                    std::vector<Beam*>{Beam::find("UNNAMED_BEAM")}, std::vector<std::size_t>{0}, 1,
                    "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
            Line line;
            DefaultVisitor visitor(line, false, false);
            CyclotronSector sector("one sector");
            sector.configure(map, 8, -.05, .05, 1, {});
            sector.setCSTrafoGlobal2Local(CoordinateSystemTrafo());
            sector.fixPosition();
            lattice.visit(sector, visitor, *bunch);
            lattice.prepareSections();
        }
        void TearDown() override {
            OpalData::getInstance()->storeInputFn(oldInput);
            ippl::Comm->barrier();
            directory.reset();
        }
        State initial(bool radial = false) const {
            const double phi = .02, r = radial ? 1.18 : 1.25;
            State a;
            a.position = {r * std::cos(phi) - 1.2, .005, r * std::sin(phi)};
            a.momentum = {-.4 * std::sin(phi), 0, .4 * std::cos(phi)};
            if (radial)
                a.momentum += Vector_t<double, 3>(.2 * std::cos(phi), 0, .2 * std::sin(phi));
            return a;
        }
        State fixed(const State& start, unsigned steps, Method method, double duration) {
            ExternalFieldRayTracker tracker(lattice, species, method);
            State state = start;
            for (unsigned i = 0; i < steps; ++i)
                state = tracker.step(state, duration / steps,
                                     [&](const State& s, auto& e, auto& b) {
                                         return lattice.getFieldAt(
                                                        s.position, s.momentum, s.time, e, b)
                                                != 0;
                                     })
                                .end;
            return state;
        }
        State refined(const State& start, Method method, unsigned steps = 20) {
            ExternalFieldRayTracker tracker(lattice, species, method);
            State state = start;
            for (unsigned i = 0; i < steps; ++i)
                state = tracker.advance(state, dt);
            return state;
        }
        opalx::test::TemporaryDirectory directory;
        std::string oldInput;
        std::shared_ptr<const CyclotronSectorFieldMap> map;
        std::unique_ptr<Beam> beam;
        std::unique_ptr<PartBunch_t> bunch;
        OpalBeamline lattice;
        PartData species{1, mass, .4 * mass};
    };
}  // namespace
TEST_F(CyclotronMapCellsTest, CellIndicesUseTheInterpolationUpperEndpointConvention) {
    const auto first = CyclotronSectorFieldMap::interpolationCell(0, 0, 5, 8);
    const auto last  = CyclotronSectorFieldMap::interpolationCell(4, 8, 5, 8);
    EXPECT_EQ(first[0], 0);
    EXPECT_EQ(first[1], 0);
    EXPECT_EQ(last[0], 3);
    EXPECT_EQ(last[1], 7);
    const auto* sector = dynamic_cast<CyclotronSector*>(lattice.getElements().begin()->get());
    const auto cell    = sector->interpolationCell(initial().position);
    EXPECT_EQ(cell[0], 2);
    EXPECT_EQ(cell[1], 0);
}
TEST_F(CyclotronMapCellsTest, GridCrossingsRecoverAccurateRkTransportWithoutChangingFieldSupport) {
    for (bool radial : {false, true})
        for (Method method : {Method::RK4, Method::DOP853}) {
            SCOPED_TRACE(radial);
            SCOPED_TRACE(static_cast<int>(method));
            const auto start     = initial(radial);
            const auto reference = fixed(start, 16384, Method::RK4, 20 * dt);
            const auto finer     = fixed(start, 32768, Method::RK4, 20 * dt);
            // Independent uniform RK4 refinement bounds reference integration error;
            // this budget is much smaller than the unresolved-cell error below.
            EXPECT_LT(difference(reference, finer), 1e-10);
            orbit_threader_diagnostics::Report report;
            State result;
            {
                orbit_threader_diagnostics::Session session(report);
                orbit_threader_diagnostics::TimedPhase phase(orbit_threader_diagnostics::reference);
                result = refined(start, method);
            }
            const double error    = difference(result, finer);
            const auto unresolved = fixed(start, 20, method, 20 * dt);
            EXPECT_LT(error, 5e-10);
            EXPECT_GT(difference(unresolved, finer), 50 * error);
            EXPECT_GT(difference(unresolved, finer), 1e-9);
            EXPECT_GT(report.work[orbit_threader_diagnostics::reference].interpolationSplits, 0u);
            EXPECT_EQ(report.work[orbit_threader_diagnostics::reference].supportSplits, 0u);
            EXPECT_EQ(lattice.getElements(start.position), lattice.getElements(result.position));
        }
}
TEST_F(CyclotronMapCellsTest, SmoothCellAndBorisStepsRemainBitwiseUnchanged) {
    for (Method method : {Method::BORIS, Method::RK4, Method::DOP853}) {
        const auto start = initial(method == Method::BORIS);
        ExternalFieldRayTracker tracker(lattice, species, method);
        const double h = method == Method::BORIS ? 5 * dt : 1e-12;
        const auto expected =
                tracker.step(start, h,
                             [&](const State& s, auto& e, auto& b) {
                                 return lattice.getFieldAt(s.position, s.momentum, s.time, e, b)
                                        != 0;
                             })
                        .end;
        expectSame(tracker.advance(start, h), expected);
    }
}
TEST_F(CyclotronMapCellsTest, FiniteDifferenceRaysResolveInternalGridCrossings) {
    const double h = 1e-5;
    auto plus = initial(true), minus = plus;
    plus.position[0] += h;
    minus.position[0] -= h;
    const auto derivative = [&](const State& p, const State& m) {
        std::array<double, 6> column{};
        for (unsigned k = 0; k < 3; ++k) {
            column[2 * k] = ((p.position[k] - m.position[k])
                             - (p.positionCorrection[k] - m.positionCorrection[k]))
                            / (2 * h);
            column[2 * k + 1] = (p.momentum[k] - m.momentum[k]) / (2 * h);
        }
        return column;
    };
    const auto reference = derivative(
            fixed(plus, 32768, Method::RK4, 20 * dt), fixed(minus, 32768, Method::RK4, 20 * dt));
    const auto error = [&](const auto& column) {
        double norm = 0;
        for (unsigned k = 0; k < column.size(); ++k)
            norm = std::hypot(norm, column[k] - reference[k]);
        return norm;
    };
    for (Method method : {Method::RK4, Method::DOP853}) {
        SCOPED_TRACE(static_cast<int>(method));
        const double resolved   = error(derivative(refined(plus, method), refined(minus, method)));
        const double unresolved = error(
                derivative(fixed(plus, 20, method, 20 * dt), fixed(minus, 20, method, 20 * dt)));
        // A one-metre/one-mc input scaling makes this a dimensionless map-column norm.
        // The independent fine RK4 oracle uses the same centred finite difference.
        EXPECT_LT(resolved, 5e-6);
        EXPECT_GT(unresolved, 20 * resolved);
    }
}
TEST_F(CyclotronMapCellsTest, ReverseTransportAndMpiRanksAgree) {
    const auto start = initial(true);
    const auto end   = refined(start, Method::DOP853);
    ExternalFieldRayTracker tracker(lattice, species, Method::DOP853);
    auto reverse = end;
    for (unsigned k = 0; k < 20; ++k)
        reverse = tracker.advance(reverse, -dt);
    EXPECT_LT(difference(reverse, start), 5e-11);
    const auto local = values(end);
    std::array<double, 13> minimum{}, maximum{};
    MPI_Allreduce(local.data(), minimum.data(), local.size(), MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(local.data(), maximum.data(), local.size(), MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    EXPECT_EQ(minimum, maximum);
}

TEST_F(CyclotronMapCellsTest, CofHandoffRejectsChangedScaleAndTrimCoilsButAcceptsClones) {
    FlaggedBeamline line("R");
    auto sector = std::make_shared<CyclotronSector>("S");
    sector->configure(map, 8, -.05, .05, 1, {});
    line.push_back(FlaggedElmPtr(ElmPtr(sector)));
    ClosedOrbitInitialState snapshot;
    snapshot.captureLattice(line);
    line.front().setElement(sector->clone());
    EXPECT_NO_THROW(snapshot.validateLattice(line));
    auto* live = dynamic_cast<CyclotronSector*>(line.front().getElement());
    live->configure(map, 8, -.05, .05, 1.01, {});
    EXPECT_THROW(snapshot.validateLattice(line), OpalException);
    live->configure(map, 8, -.05, .05, 1, {});
    EXPECT_NO_THROW(snapshot.validateLattice(line));
    live->configure(map, 8, -.05, .05, 1, {{1.1, 1.3, .01, 20.}});
    EXPECT_THROW(snapshot.validateLattice(line), OpalException);
    snapshot.captureLattice(line);
    EXPECT_NO_THROW(snapshot.validateLattice(line));
}

TEST_F(CyclotronMapCellsTest, CofMapIdentitySurvivesReloadWithoutPinningDeviceStorage) {
    const auto source = directory.path() / ("map-" + std::to_string(ippl::Comm->rank()) + ".dat");
    const auto reload =
            directory.path() / ("reload-" + std::to_string(ippl::Comm->rank()) + ".dat");
    std::filesystem::copy_file(source, reload);
    FlaggedBeamline line("R");
    ClosedOrbitInitialState snapshot;
    std::weak_ptr<const CyclotronSectorFieldMap> previous;
    {
        const auto loaded = CyclotronSectorFieldMap::read(reload.string());
        previous          = loaded;
        auto sector       = std::make_shared<CyclotronSector>("S");
        sector->configure(loaded, 8, -.05, .05, 1, {});
        line.push_back(FlaggedElmPtr(ElmPtr(sector)));
        snapshot.captureLattice(line);
    }
    line.clear();
    EXPECT_TRUE(previous.expired());  // Value snapshots retain no Kokkos grid.
    auto sector = std::make_shared<CyclotronSector>("S");
    sector->configure(CyclotronSectorFieldMap::read(reload.string()), 8, -.05, .05, 1, {});
    line.push_back(FlaggedElmPtr(ElmPtr(sector)));
    // A new load needs a fresh COF even if its allocator reuses an old address.
    EXPECT_THROW(snapshot.validateLattice(line), OpalException);
    snapshot.captureLattice(line);
    EXPECT_NO_THROW(snapshot.validateLattice(line));
}
