/**
 * @file TestDbaKvSpaceCharge.cpp
 * @brief Independent coasting-KV oracle for 3D TPS kicks and actual DBA half-maps.
 *
 * No input files or field maps are read. One of the six identical 250 MeV electron
 * DBA cells is constructed below. Analytic Hill maps and scalar KV envelope ODEs
 * supply independent transverse references; they never call a production tensor,
 * covariance transporter, map builder or splitting routine.
 */
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <vector>

#include "../TemporaryDirectory.h"
#include "AbstractObjects/OpalData.h"
#include "Algorithms/DefaultVisitor.h"
#include "Algorithms/PartData.h"
#include "Algorithms/TransverseKvMatcher.h"
#include "BeamlineCore/DriftRep.h"
#include "BeamlineCore/MultipoleRep.h"
#include "BeamlineCore/SBendRep.h"
#include "BeamlineGeometry/Geometry.h"
#include "Beamlines/Beamline.h"
#include "Elements/OpalBeamline.h"
#include "Ippl.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "Structure/Beam.h"
#include "Utilities/OpalException.h"
#include "Utilities/Options.h"
#include "Utility/Inform.h"
#include "Algorithms/SpaceChargeTransport.h"

namespace {
    using namespace opalx::maps;
    using Matrix            = SpaceChargeMatrix;
    using Chart             = SpaceChargeChart;
    using Profile           = opalx::spacecharge::analytic3d::Profile;
    using Map2              = std::array<double, 4>;
    using KvState           = std::array<double, 12>;  // X,X',Y,Y', followed by two particle maps.
    constexpr double restEV = Physics::m_e * 1e9;
    constexpr double momentumEV = 250510478.1131461;
    constexpr double u0         = momentumEV / restEV;
    // Exact geometric similarity: s,x,y,z -> a*(s,x,y,z), slopes/current unchanged,
    // B -> B/a, gradients -> gradients/a^2, eps_n -> a*eps_n. The independent
    // reference is scaled identically, preserving tunes, relative errors and every
    // NS/profile/current check. DT and all acceptance tolerances remain unchanged.
    constexpr double latticeScale = 1. / 16;
    constexpr double ex = latticeScale * 2e-6 / u0, ey = latticeScale * 7e-6 / u0;
    constexpr double rayDt = 1.25e-11;
    const double gamma0 = std::hypot(1., u0), beta0 = u0 / gamma0;
    const double cellLength = latticeScale * (2 * Physics::pi / 3 + 2.2);
    const double perveancePerAmp =
            2 / (4 * Physics::pi * Physics::epsilon_0 * restEV * Physics::c * u0 * u0 * u0);
    struct Body {
        double length, kx, ky;
    };
    const std::array<Body, 5> bodies{
            {{latticeScale * Physics::pi / 3, .25 / (latticeScale * latticeScale), 0},
             {latticeScale, 0, 0},
             {latticeScale * .2, -2.84 / (latticeScale * latticeScale),
              2.84 / (latticeScale * latticeScale)},
             {latticeScale, 0, 0},
             {latticeScale * Physics::pi / 3, .25 / (latticeScale * latticeScale), 0}}};

    Map2 multiply(const Map2& a, const Map2& b) {
        return {a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2],
                a[2] * b[1] + a[3] * b[3]};
    }
    Map2 hill(double k, double length) {
        if (k == 0) return {1, length, 0, 1};
        const double w = std::sqrt(std::abs(k));
        const double a = k > 0 ? std::cos(w * length) : std::cosh(w * length);
        const double b = (k > 0 ? std::sin(w * length) : std::sinh(w * length)) / w;
        return {a, b, -k * b, a};
    }
    Map2 bareMap(unsigned plane) {
        Map2 m{1, 0, 0, 1};
        for (const auto& body : bodies)
            m = multiply(hill(plane == 0 ? body.kx : body.ky, body.length), m);
        return m;
    }
    std::array<double, 2> bareDispersion() {
        // Sector x''+h^2*x=h*delta; drifts/quadrupole transport the accumulated D.
        std::array<double, 2> d{};
        for (unsigned i = 0; i < bodies.size(); ++i) {
            const auto& body   = bodies[i];
            const auto m       = hill(body.kx, body.length);
            const double x     = m[0] * d[0] + m[1] * d[1];
            const double prime = m[2] * d[0] + m[3] * d[1];
            d                  = {x, prime};
            if (i == 0 || i == 4) {
                d[0] += 2 * latticeScale * (1 - std::cos(body.length / (2 * latticeScale)));
                d[1] += std::sin(body.length / (2 * latticeScale));
            }
        }
        return d;
    }
    double ringTune(const Map2& map) {
        return 6 * std::acos((map[0] + map[3]) / 2) / (2 * Physics::pi);
    }
    KvState initialKv(double current) {
        KvState result{};
        if (current == 0) {
            for (unsigned plane = 0; plane < 2; ++plane) {
                const auto m         = bareMap(plane);
                const double mu      = std::acos((m[0] + m[3]) / 2);
                const double epsilon = plane == 0 ? ex : ey;
                result[2 * plane]    = std::sqrt(epsilon * m[1] / std::sin(mu));
            }
        } else if (current == 100) {
            result[0] = latticeScale * 0.00017890858496532897;
            result[2] = latticeScale * 0.00015871655748729154;
        } else {
            // Independent periodic Newton/RK4 reference, 1000 A. The palindromic
            // B-D-Q-D-B cell has zero envelope slopes at its symmetry plane.
            // Recheck periodicity below instead of trusting these widths alone.
            EXPECT_EQ(current, 1000);
            result[0] = latticeScale * 0.00019084142420679767;
            result[2] = latticeScale * 0.00016073224414622726;
        }
        result[4] = result[7] = result[8] = result[11] = 1;
        return result;
    }
    KvState kvRhs(const KvState& s, const Body& body, double current) {
        const double k = current * perveancePerAmp, sum = s[0] + s[2];
        const double sx = k / (2 * s[0] * sum), sy = k / (2 * s[2] * sum);
        KvState result{};
        result[0] = s[1];
        result[1] = -body.kx * s[0] + ex * ex / std::pow(s[0], 3) + sx * s[0];
        result[2] = s[3];
        result[3] = -body.ky * s[2] + ey * ey / std::pow(s[2], 3) + sy * s[2];
        for (unsigned j = 0; j < 2; ++j) {
            result[4 + j]  = s[6 + j];
            result[6 + j]  = -(body.kx - sx) * s[4 + j];
            result[8 + j]  = s[10 + j];
            result[10 + j] = -(body.ky - sy) * s[8 + j];
        }
        return result;
    }
    KvState rk4(const KvState& s, const Body& body, double current, double h) {
        const auto a = kvRhs(s, body, current);
        KvState next{};
        for (unsigned j = 0; j < 12; ++j)
            next[j] = s[j] + h / 2 * a[j];
        const auto b = kvRhs(next, body, current);
        for (unsigned j = 0; j < 12; ++j)
            next[j] = s[j] + h / 2 * b[j];
        const auto c = kvRhs(next, body, current);
        for (unsigned j = 0; j < 12; ++j)
            next[j] = s[j] + h * c[j];
        const auto d = kvRhs(next, body, current);
        for (unsigned j = 0; j < 12; ++j)
            next[j] = s[j] + h / 6 * (a[j] + 2 * b[j] + 2 * c[j] + d[j]);
        return next;
    }
    KvState kvReference(double current, double maximumStep) {
        auto s = initialKv(current);
        for (const auto& body : bodies) {
            const unsigned count =
                    static_cast<unsigned>(std::ceil(body.length / (latticeScale * maximumStep)));
            for (unsigned i = 0; i < count; ++i)
                s = rk4(s, body, current, body.length / count);
        }
        return s;
    }
    Matrix sectionCovariance(const KvState& s, double sigmaZ) {
        Matrix result{};
        for (unsigned plane = 0; plane < 2; ++plane) {
            const unsigned i     = 2 * plane;
            const double epsilon = plane == 0 ? ex : ey;
            result[i][i]         = s[i] * s[i];
            result[i][i + 1] = result[i + 1][i] = s[i] * s[i + 1];
            result[i + 1][i + 1] = s[i + 1] * s[i + 1] + epsilon * epsilon / (s[i] * s[i]);
        }
        result[4][4] = sigmaZ * sigmaZ;
        result[5][5] = 1e-16;  // Nonzero SPD embedding, RMS relative momentum spread 1e-8.
        return result;
    }
    double transverseDifference(const Matrix& actual, const Matrix& expected, const Matrix& scale) {
        double error = 0;
        for (unsigned i = 0; i < 4; ++i)
            for (unsigned j = 0; j < 4; ++j)
                error = std::hypot(
                        error,
                        (actual[i][j] - expected[i][j]) / std::sqrt(scale[i][i] * scale[j][j]));
        return error;
    }
    double transverseError(const Matrix& actual, const Matrix& expected) {
        return transverseDifference(actual, expected, expected);
    }
    Matrix jacobian(const tps::Map<double>& map) {
        const auto j = map.jacobian(std::array<double, 6>{});
        Matrix result{};
        for (unsigned i = 0; i < 6; ++i)
            for (unsigned k = 0; k < 6; ++k)
                result[i][k] = j(i, k);
        return result;
    }
    // Q is signed physical total charge; I is a positive RMS-equivalent KV current.
    double bunchCharge(
            double current, double sigmaZ, double beta, Profile profile, double sign = -1) {
        const double factor = profile == Profile::UniformEllipsoid ? 5 * std::sqrt(5.) / 3
                                                                   : 2 * std::sqrt(Physics::pi);
        return sign * factor * current * sigmaZ / (beta * Physics::c);
    }
    class DummyLine : public Beamline {
    public:
        DummyLine() : Beamline("DBA_KV") {}
        ElementType getType() const override { return ElementType::BEAMLINE; }
        Geometry& getGeometry() override { return geometry; }
        const Geometry& getGeometry() const override { return geometry; }
        void accept(BeamlineVisitor& v) const override { v.visitBeamline(*this); }
        ElementBase* clone() const override { return new DummyLine(*this); }
        void iterate(BeamlineVisitor&, bool) const override {}
        Geometry geometry{Geometry::makeNull()};
    };
    struct DbaCell {
        PartData species{-1, restEV, momentumEV};
        Beam beam;
        PartBunch_t bunch{
                {1},
                {1},
                {Beam::find("UNNAMED_BEAM")},
                {0},
                1,
                "LF2",
                opalx::spacecharge::CartesianDomainConfig3D{.periodicParticleBoundary = true}};
        OpalBeamline lattice;  // Destroy before the reference/bunch retained by native elements.
        DbaCell() {
            bunch.getParticleContainer()->setReference(&species);
            DummyLine line;
            DefaultVisitor visitor(line, false, false);
            Vector_t<double, 3> position(0);
            double angle = 0;
            for (unsigned i = 0; i < bodies.size(); ++i) {
                const auto& body      = bodies[i];
                const double rigidity = momentumEV / Physics::c;
                const CoordinateSystemTrafo pose(
                        position, Quaternion(std::cos(angle / 2), 0, std::sin(angle / 2), 0));
                const auto place = [&](auto& element) {
                    element.setAperture(
                            ApertureType::RECTANGULAR, {latticeScale, .2 * latticeScale, 1});
                    element.setCSTrafoGlobal2Local(pose);
                    element.fixPosition();
                    lattice.visit(element, visitor, bunch);
                };
                if (i == 0 || i == 4) {
                    SBendRep bend("DBA_B" + std::to_string(i));
                    bend.getGeometry() = Geometry::makeSBend(body.length, .5 / latticeScale);
                    bend.setFullGap(0);
                    bend.setFringeIntegral(0);
                    bend.setFieldComponents({rigidity / (2 * latticeScale)}, {});
                    place(bend);
                    const double turn = body.length / (2 * latticeScale);
                    position += pose.rotateFrom(
                            Vector_t<double, 3>(
                                    2 * latticeScale * (std::cos(turn) - 1), 0,
                                    2 * latticeScale * std::sin(turn)));
                    angle += turn;
                } else {
                    if (i == 2) {
                        MultipoleRep quad("DBA_Q");
                        quad.getGeometry() = Geometry::makeStraight(body.length);
                        quad.setNormalComponent(1, rigidity * 2.84 / (latticeScale * latticeScale));
                        place(quad);
                    } else {
                        DriftRep drift("DBA_D" + std::to_string(i));
                        drift.getGeometry() = Geometry::makeStraight(body.length);
                        place(drift);
                    }
                    position += pose.rotateFrom(Vector_t<double, 3>(0, 0, body.length));
                }
            }
            lattice.prepareSections();
        }
        SpaceChargeTransportSettings settings(std::size_t ns) const {
            SpaceChargeTransportSettings result;
            result.ns                             = ns;
            result.external.finiteDifferenceSteps = {latticeScale * 1e-3, 1e-3,
                                                     latticeScale * 1e-3, 1e-3,
                                                     latticeScale * 1e-3, 1e-3};
            result.external.richardsonLevels      = 1;
            result.external.integrationMethod = ExternalFieldRayTracker::IntegrationMethod::DOP853;
            return result;
        }
        LinearTransferMapBuilder::Result source(bool swapPlanes = false) {
            const auto external = settings(1).external;
            ExternalFieldRayTracker tracker(lattice, species, external.integrationMethod);
            ExternalFieldRayTracker::State ray;
            ray.momentum = {0, 0, u0};
            auto frame   = LinearTransferMapBuilder::initialFrame(lattice, ray.momentum);
            if (swapPlanes) {
                const auto horizontal = frame.xAxis;
                frame.xAxis           = frame.yAxis;
                frame.yAxis           = -horizontal;
            }
            std::vector<LinearTransferMapBuilder::ReferenceSample> samples;
            const auto append = [&]() {
                frame            = LinearTransferMapBuilder::transportFrame(frame, ray.momentum);
                frame.position   = ray.position;
                frame.momentum   = ray.momentum;
                frame.time       = ray.time;
                frame.pathLength = ray.pathLength;
                frame.positionCorrection   = ray.positionCorrection;
                frame.timeCorrection       = ray.timeCorrection;
                frame.pathLengthCorrection = ray.pathLengthCorrection;
                samples.push_back({frame});
            };
            append();
            while (ray.pathLength - ray.pathLengthCorrection < cellLength) {
                const auto trial = tracker.advance(ray, rayDt);
                ray              = trial.pathLength - trial.pathLengthCorrection >= cellLength
                                           ? tracker.advanceToPathLength(ray, rayDt, cellLength)
                                           : trial;
                append();
                if (std::abs(ray.pathLength - ray.pathLengthCorrection - cellLength) < 1e-13) break;
            }
            LinearTransferMapBuilder builder(lattice, species, rayDt, external);
            return builder.build(std::move(samples), 0);
        }
    };
    // The lattice, reference pass and half-maps are immutable for these tests.
    // Own them together and destroy them before Kokkos/MPI finalization. Tests
    // that change fields, geometry or axes deliberately build independent cells.
    class ReferencePlans {
    public:
        ReferencePlans() : source_m(cell_m.source()) {}
        const LinearTransferMapBuilder::Result& source() const { return source_m; }
        const SpaceChargeTransportPlan& plan(std::size_t ns) {
            if (const auto found = plans_m.find(ns); found != plans_m.end()) return found->second;
            return plans_m
                    .emplace(
                            ns, buildSpaceChargeTransportPlan(
                                        cell_m.lattice, cell_m.species, *source_m.pass, rayDt,
                                        cell_m.settings(ns), "DBA immutable test cell"))
                    .first->second;
        }

    private:
        DbaCell cell_m;
        const LinearTransferMapBuilder::Result source_m;
        std::map<std::size_t, SpaceChargeTransportPlan> plans_m;
    };
    class DbaKvTest : public ::testing::Test {
    protected:
        static void SetUpTestSuite() {
            int argc    = 0;
            char** argv = nullptr;
            ippl::initialize(argc, argv);
            gmsg                = new Inform(nullptr, -1);
            Options::enableHDF5 = false;
        }
        static void TearDownTestSuite() {
            referencePlans_m.reset();
            delete gmsg;
            gmsg = nullptr;
            ippl::finalize();
        }
        void SetUp() override {
            oldOrder = tps::Tps<double>::getGlobalTruncOrder();
            oldInput = OpalData::getInstance()->getInputFn();
            directory.create("opalx-dba-kv", ippl::Comm->getCommunicator());
            OpalData::getInstance()->storeInputFn((directory.path() / "dba.opal").string());
        }
        void TearDown() override {
            tps::Tps<double>::setGlobalTruncOrder(oldOrder);
            OpalData::getInstance()->storeInputFn(oldInput);
            ippl::Comm->barrier();
            directory.reset();
        }
        ReferencePlans& referencePlans() {
            if (!referencePlans_m) referencePlans_m = std::make_unique<ReferencePlans>();
            return *referencePlans_m;
        }
        inline static std::unique_ptr<ReferencePlans> referencePlans_m;
        int oldOrder;
        std::string oldInput;
        opalx::test::TemporaryDirectory directory;
    };
}  // namespace

TEST_F(DbaKvTest, LongBunchKickHasKvRmsNormalizationForBothProfilesAndChargeSigns) {
    // Independent cylinder force: a=2*X,b=2*Y, Sx=K/[2*X*(X+Y)].
    for (const double sign : {-1., 1.}) {
        SpaceChargeReference ref;
        ref.massEV         = restEV;
        ref.chargeE        = sign;
        ref.orbit.momentum = {0, 0, u0};
        const SpaceChargeCoordinates coordinates(ref);
        for (const auto profile : {Profile::UniformEllipsoid, Profile::GaussianRms}) {
            for (double aspect : {100., 1000., 10000.}) {
                constexpr double x = 2e-4, y = 3e-4, current = 1000, h = .02;
                const double sigmaZ = aspect * y / gamma0;
                Matrix sigma{};
                const std::array<double, 6> widths{x, 1e-5, y, 2e-5, sigmaZ, 1e-8};
                for (unsigned i = 0; i < 6; ++i)
                    sigma[i][i] = widths[i] * widths[i];
                const auto kick = makeSpaceChargeKick(
                        coordinates, sigma, Chart::SectionSlopes, profile,
                        bunchCharge(current, sigmaZ, beta0, profile, sign), h, "kv-limit");
                const auto j    = jacobian(kick.polynomial);
                const double k  = perveancePerAmp * current;
                const double sx = k / (2 * x * (x + y)), sy = k / (2 * y * (x + y));
                // Finite prolate corrections scale as log(aspect)/aspect^2.
                const double tolerance = 5 * std::log(aspect) / (aspect * aspect);
                EXPECT_NEAR(j[1][0] / (h * sx), 1, tolerance);
                EXPECT_NEAR(j[3][2] / (h * sy), 1, tolerance);
                EXPECT_GT(j[1][0], 0);
                EXPECT_GT(j[3][2], 0);
            }
        }
    }
}

TEST_F(DbaKvTest, AnalyticOracleIsPeriodicAndAgreesWithPublishedDbaTunes) {
    EXPECT_NEAR(ringTune(bareMap(0)), .7701075691328535, 1e-13);
    EXPECT_NEAR(ringTune(bareMap(1)), 1.6895363970202111, 1e-13);
    for (double current : {0., 1000.}) {
        const auto start = initialKv(current), coarse = kvReference(current, .005),
                   fine = kvReference(current, .0025);
        EXPECT_LT(
                transverseError(
                        sectionCovariance(coarse, latticeScale * .1),
                        sectionCovariance(fine, latticeScale * .1)),
                1e-9);
        EXPECT_LT(
                transverseError(
                        sectionCovariance(fine, latticeScale * .1),
                        sectionCovariance(start, latticeScale * .1)),
                1e-8);
        const auto qx = ringTune({fine[4], fine[5], fine[6], fine[7]});
        const auto qy = ringTune({fine[8], fine[9], fine[10], fine[11]});
        EXPECT_NEAR(qx, current == 0 ? .7701075691328535 : .6637920064424928, 1e-9);
        EXPECT_NEAR(qy, current == 0 ? 1.6895363970202111 : 1.651228326093787, 1e-9);
    }
}

TEST_F(DbaKvTest, ActualDbaHalfMapsAndMidpointKicksConvergeToKvTransport) {
    std::string stage = "source";
    try {
        const auto& source = referencePlans().source();
        ASSERT_TRUE(source.pass);
        ASSERT_EQ(source.segments.size(), 5u);
        const auto dispersion = bareDispersion();
        for (unsigned i = 0; i < 2; ++i)
            EXPECT_NEAR(source.pass->matrix()(i, 5), dispersion[i], 2e-8);
        for (unsigned plane = 0; plane < 2; ++plane) {
            const auto exact = bareMap(plane);
            for (unsigned i = 0; i < 2; ++i)
                for (unsigned j = 0; j < 2; ++j)
                    EXPECT_NEAR(
                            source.pass->matrix()(2 * plane + i, 2 * plane + j), exact[2 * i + j],
                            2e-8);
        }
        constexpr double current = 1000, sigmaZ = latticeScale * .1;
        const auto initial  = sectionCovariance(initialKv(current), sigmaZ);
        const auto expected = sectionCovariance(kvReference(current, .0025), sigmaZ);
        std::vector<Matrix> covariances;
        std::vector<std::array<double, 2>> tuneValues;
        for (std::size_t ns : {1u, 2u, 4u, 8u, 16u}) {
            stage            = "plan NS=" + std::to_string(ns);
            const auto& plan = referencePlans().plan(ns);
            EXPECT_EQ(plan.slices().size(), 5 * ns);
            EXPECT_NEAR(plan.pathLength(), cellLength, 1e-12);
            stage                = "entrance conversion NS=" + std::to_string(ns);
            const auto canonical = plan.entrance().convertCovariance(
                    initial, Chart::SectionSlopes, Chart::CommonTimeCanonical);
            if (ns == 2) {
                const auto bare          = sectionCovariance(initialKv(0), sigmaZ);
                const auto bareCanonical = plan.entrance().convertCovariance(
                        bare, Chart::SectionSlopes, Chart::CommonTimeCanonical);
                const auto zero =
                        transportSpaceCharge(plan, bareCanonical, Profile::UniformEllipsoid, 0);
                const auto zeroExit = plan.exit().convertCovariance(
                        zero.covariance, Chart::CommonTimeCanonical, Chart::SectionSlopes);
                // The SPD 6D embedding has a small but nonzero delta width. Include
                // its analytically known dispersion contribution, rather than
                // mistaking this physical term for covariance-transport error.
                auto expectedZero = bare;
                for (unsigned i = 0; i < 2; ++i)
                    for (unsigned j = 0; j < 2; ++j)
                        expectedZero[i][j] += dispersion[i] * dispersion[j] * bare[5][5];
                const double error = transverseError(zeroExit, expectedZero);
                std::cout << std::setprecision(17) << "DBA_KV_ZERO covariance_error=" << error
                          << '\n';
                EXPECT_LT(error, 1e-7);
            }
            stage             = "transport NS=" + std::to_string(ns);
            const auto result = transportSpaceCharge(
                    plan, canonical, Profile::UniformEllipsoid,
                    bunchCharge(current, sigmaZ, beta0, Profile::UniformEllipsoid));
            stage           = "exit conversion NS=" + std::to_string(ns);
            const auto exit = plan.exit().convertCovariance(
                    result.covariance, Chart::CommonTimeCanonical, Chart::SectionSlopes);
            const double error = transverseError(exit, expected);
            const auto map     = tps::compose(
                    plan.exit().map(Chart::CommonTimeCanonical, Chart::SectionSlopes, "out"),
                    tps::compose(
                            result.polynomial,
                            plan.entrance().map(
                                    Chart::SectionSlopes, Chart::CommonTimeCanonical, "in")));
            const auto j    = jacobian(map);
            const double qx = ringTune({j[0][0], j[0][1], j[1][0], j[1][1]});
            const double qy = ringTune({j[2][2], j[2][3], j[3][2], j[3][3]});
            std::cout << std::setprecision(17) << "DBA_KV NS=" << ns
                      << " covariance_error=" << error << " Qx=" << qx << " Qy=" << qy << '\n';
            covariances.push_back(exit);
            tuneValues.push_back({qx, qy});
            // All ranks construct the same host maps and evolve the same RMS density.
            std::array<double, 74> values{}, minimum{}, maximum{};
            for (unsigned i = 0; i < 6; ++i)
                for (unsigned k = 0; k < 6; ++k) {
                    values[6 * i + k]      = exit[i][k];
                    values[36 + 6 * i + k] = j[i][k];
                }
            values[72] = qx;
            values[73] = qy;
            MPI_Allreduce(values.data(), minimum.data(), 74, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
            MPI_Allreduce(values.data(), maximum.data(), 74, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            EXPECT_EQ(minimum, maximum);
        }
        // Self-refinement isolates NS error from the finite-bunch/zero-spread model gap.
        double previous = 0;
        for (unsigned i = 1; i < covariances.size(); ++i) {
            const double change =
                    transverseDifference(covariances[i], covariances[i - 1], expected);
            std::cout << "DBA_KV_REFINEMENT level=" << i << " change=" << change << '\n';
            if (previous > 0) {
                EXPECT_GT(previous / change, 3.5);
                EXPECT_LT(previous / change, 4.5);
            }
            previous = change;
        }
        EXPECT_LT(transverseError(covariances.back(), expected), 5e-5);
        const auto reference = kvReference(current, .0025);
        const std::array<double, 2> exactTunes{
                ringTune({reference[4], reference[5], reference[6], reference[7]}),
                ringTune({reference[8], reference[9], reference[10], reference[11]})};
        for (unsigned plane = 0; plane < 2; ++plane) {
            EXPECT_NEAR(tuneValues.back()[plane], exactTunes[plane], 3e-6);
            for (unsigned i = 2; i < tuneValues.size(); ++i) {
                const double first  = std::abs(tuneValues[i - 2][plane] - tuneValues[i - 1][plane]);
                const double second = std::abs(tuneValues[i - 1][plane] - tuneValues[i][plane]);
                EXPECT_NEAR(first / second, 4, .1);
            }
        }
    } catch (const OpalException& error) {
        FAIL() << stage << ": " << error.where() << ": " << error.what();
    }
}

TEST_F(DbaKvTest, FiniteBunchLengthConvergesToKvReference) {
    try {
        constexpr double current = 1000;
        ASSERT_TRUE(referencePlans().source().pass);
        const auto expected = sectionCovariance(kvReference(current, .0025), latticeScale * .1);
        const auto& plan    = referencePlans().plan(64);
        double previousLengthError = 0;
        for (double unscaledLength : {.05, .1, .2}) {
            const double length  = latticeScale * unscaledLength;
            const auto input     = sectionCovariance(initialKv(current), length);
            const auto canonical = plan.entrance().convertCovariance(
                    input, Chart::SectionSlopes, Chart::CommonTimeCanonical);
            const auto result = transportSpaceCharge(
                    plan, canonical, Profile::UniformEllipsoid,
                    bunchCharge(current, length, beta0, Profile::UniformEllipsoid));
            const auto exit = plan.exit().convertCovariance(
                    result.covariance, Chart::CommonTimeCanonical, Chart::SectionSlopes);
            const double error = transverseError(exit, expected);
            std::cout << "DBA_KV_FINITE sigma_z=" << length << " error=" << error << '\n';
            if (previousLengthError > 0) {
                // Finite prolate and longitudinal-density corrections decrease as
                // a power of length with logarithmic factors, not with NS.
                EXPECT_GT(previousLengthError / error, 3);
                EXPECT_LT(previousLengthError / error, 4.2);
            }
            previousLengthError = error;
        }
    } catch (const OpalException& error) {
        FAIL() << error.where() << ": " << error.what();
    }
}

namespace {
    using KvMatrix = TransverseKvMatcher::Matrix;
    KvMatrix canonicalReference(const KvState& state) {
        KvMatrix result{};
        for (unsigned plane = 0; plane < 2; ++plane) {
            const unsigned i = 2 * plane;
            const double eps = plane == 0 ? ex : ey;
            result[i][i]     = state[i] * state[i];
            result[i][i + 1] = result[i + 1][i] = u0 * state[i] * state[i + 1];
            result[i + 1][i + 1] =
                    u0 * u0 * (state[i + 1] * state[i + 1] + eps * eps / (state[i] * state[i]));
        }
        return result;
    }
    double kvDifference(const KvMatrix& actual, const KvMatrix& expected) {
        double error = 0;
        for (unsigned i = 0; i < 4; ++i)
            for (unsigned j = 0; j < 4; ++j)
                error = std::hypot(
                        error, (actual[i][j] - expected[i][j])
                                       / std::sqrt(expected[i][i] * expected[j][j]));
        return error / 2;
    }
    void checkActions(const KvMatrix& covariance, const std::array<double, 2>& eps) {
        for (unsigned plane = 0; plane < 2; ++plane) {
            const unsigned i         = 2 * plane;
            const double determinant = std::fma(
                    covariance[i][i], covariance[i + 1][i + 1],
                    -covariance[i][i + 1] * covariance[i][i + 1]);
            EXPECT_GT(determinant, 0);
            EXPECT_NEAR(std::sqrt(determinant) / eps[plane], 1, 1e-10);
        }
    }
    // Repeat NS=16 in the fine sweep so the 16->32 refinement ratio is checked
    // independently; splitting the executable workload drops no resolution level.
    void checkOuterResolution(
            ReferencePlans& plans, std::initializer_list<std::size_t> resolutions) {
        try {
            const std::array<double, 2> eps{latticeScale * 2e-6, latticeScale * 7e-6};
            const auto reference = canonicalReference(initialKv(1000));
            double previous      = 0;
            for (std::size_t ns : resolutions) {
                const auto& plan = plans.plan(ns);
                const TransverseKvMatcher matcher(plan, "DBA cell local x/y symmetry");
                const auto zero = matcher.match(0, eps);
                ASSERT_EQ(zero.status, TransverseKvMatcher::Status::Converged) << zero.message;
                ASSERT_TRUE(zero.solution);
                EXPECT_LT(
                        kvDifference(zero.solution->covariance, canonicalReference(initialKv(0))),
                        1e-7);
                EXPECT_EQ(
                        zero.transportEvaluations,
                        2u);  // Initial evaluation and fresh verification.
                const auto result = matcher.match(1000, eps);
                ASSERT_EQ(result.status, TransverseKvMatcher::Status::Converged) << result.message;
                ASSERT_TRUE(result.solution);
                EXPECT_GT(result.iterations.size(), 1u);
                const auto& solution = *result.solution;
                EXPECT_EQ(solution.diagnostics.emittances, eps);
                EXPECT_EQ(solution.diagnostics.tunes, solution.planePhases);
                EXPECT_LE(solution.diagnostics.symplecticResidual, 1e-7);
                EXPECT_LE(solution.diagnostics.normalizationResidual, 1e-7);
                checkActions(solution.covariance, eps);
                const auto fresh = matcher.transport(solution.covariance, 1000);
                EXPECT_LT(kvDifference(fresh.covariance, solution.covariance), 1e-8);
                EXPECT_LE(solution.periodicResidual, 1e-8);
                EXPECT_LE(solution.updateResidual, 1e-8);
                const double error = kvDifference(solution.covariance, reference);
                std::cout << std::setprecision(17) << "KV_OUTER NS=" << ns
                          << " iterations=" << result.iterations.size()
                          << " residual=" << solution.periodicResidual
                          << " update=" << solution.updateResidual << " covariance_error=" << error
                          << " Qx=" << 6 * solution.planePhases[0]
                          << " Qy=" << 6 * solution.planePhases[1] << '\n';
                if (previous > 0) {
                    EXPECT_GT(previous / error, 3.5);
                    EXPECT_LT(previous / error, 4.5);
                }
                previous = error;
                if (ns == 32) {
                    EXPECT_LT(error, 2e-5);
                    EXPECT_NEAR(6 * solution.planePhases[0], .6637920064424928, 3e-6);
                    EXPECT_NEAR(6 * solution.planePhases[1], 1.651228326093787, 3e-6);
                }
                const auto matrix = solution.polynomial.jacobian(std::array<double, 4>{});
                std::array<double, 36> values{}, minimum{}, maximum{};
                for (unsigned i = 0; i < 4; ++i)
                    for (unsigned j = 0; j < 4; ++j) {
                        values[4 * i + j]      = solution.covariance[i][j];
                        values[16 + 4 * i + j] = matrix(i, j);
                    }
                values[32] = solution.planePhases[0];
                values[33] = solution.planePhases[1];
                values[34] = solution.periodicResidual;
                values[35] = double(result.iterations.size());
                MPI_Allreduce(
                        values.data(), minimum.data(), 36, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
                MPI_Allreduce(
                        values.data(), maximum.data(), 36, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
                EXPECT_EQ(minimum, maximum);
            }
        } catch (const OpalException& error) {
            FAIL() << error.where() << ": " << error.what();
        }
    }

}  // namespace

TEST_F(DbaKvTest, OuterIterationRecoversZeroCurrentAndConvergesToIndependentKvWithNs) {
    checkOuterResolution(referencePlans(), {2u, 4u, 8u, 16u});
}

TEST_F(DbaKvTest, OuterIterationConvergesToIndependentKvAtFineResolution) {
    checkOuterResolution(referencePlans(), {16u, 32u});
}

TEST_F(DbaKvTest, OuterIterationPreservesActionsAndAgreesForDifferentSeedsAndDamping) {
    try {
        const auto& plan = referencePlans().plan(8);
        const TransverseKvMatcher matcher(plan, "DBA cell symmetry");
        const std::array<double, 2> eps{latticeScale * 2e-6, latticeScale * 7e-6};
        const auto baseline = matcher.match(1000, eps);
        ASSERT_TRUE(baseline.solution) << baseline.message;
        auto seed = canonicalReference(initialKv(0));
        for (unsigned plane = 0; plane < 2; ++plane) {
            const unsigned i   = 2 * plane;
            const double beta  = seed[i][i] / eps[plane] * (plane == 0 ? 1.5 : .7);
            const double alpha = plane == 0 ? .3 : -.2;
            seed[i][i]         = 3 * eps[plane] * beta;
            seed[i][i + 1] = seed[i + 1][i] = -3 * eps[plane] * alpha;
            seed[i + 1][i + 1]              = 3 * eps[plane] * (1 + alpha * alpha) / beta;
        }
        for (double damping : {1., .25}) {
            TransverseKvMatcher::Settings settings;
            settings.damping  = damping;
            const auto result = matcher.match(1000, eps, settings, seed);
            ASSERT_TRUE(result.solution) << result.message;
            checkActions(result.solution->covariance, eps);
            EXPECT_LT(
                    kvDifference(result.solution->covariance, baseline.solution->covariance), 1e-7);
        }
        const int order = tps::Tps<double>::getGlobalTruncOrder();
        for (int ambient : {0, 1, 4, tps::Tps<double>::EXACT}) {
            tps::Tps<double>::setGlobalTruncOrder(ambient);
            const auto result = matcher.match(1000, eps);
            ASSERT_TRUE(result.solution) << result.message;
            EXPECT_EQ(tps::Tps<double>::getGlobalTruncOrder(), ambient);
            EXPECT_LT(
                    kvDifference(result.solution->covariance, baseline.solution->covariance),
                    1e-12);
        }
        tps::Tps<double>::setGlobalTruncOrder(order);
    } catch (const OpalException& error) {
        FAIL() << error.where() << ": " << error.what();
    }
}

TEST_F(DbaKvTest, OuterIterationKeepsPlaneActionsWhenPositivePhaseOrderIsReversed) {
    try {
        DbaCell cell;
        const auto source = cell.source(true);  // x is now vertical; y is minus horizontal.
        const auto plan   = buildSpaceChargeTransportPlan(
                cell.lattice, cell.species, *source.pass, rayDt, cell.settings(16), "swapped-axes");
        const TransverseKvMatcher matcher(plan, "DBA symmetry in swapped local axes");
        const std::array<double, 2> eps{latticeScale * 7e-6, latticeScale * 2e-6};
        const auto result = matcher.match(1000, eps);
        ASSERT_TRUE(result.solution) << result.message;
        EXPECT_EQ(result.solution->diagnostics.emittances, eps);
        EXPECT_EQ(result.solution->diagnostics.tunes, result.solution->planePhases);
        checkActions(result.solution->covariance, eps);
        EXPECT_GT(result.solution->planePhases[0], result.solution->planePhases[1]);
        EXPECT_NEAR(6 * result.solution->planePhases[0], 1.651228326093787, 1e-5);
        EXPECT_NEAR(6 * result.solution->planePhases[1], .6637920064424928, 1e-5);
    } catch (const OpalException& error) {
        FAIL() << error.where() << ": " << error.what();
    }
}

TEST_F(DbaKvTest, OuterIterationRejectsInvalidInputsAndNeverPublishesUnconvergedCovariance) {
    const auto& plan = referencePlans().plan(2);
    EXPECT_THROW((void)TransverseKvMatcher(plan, ""), OpalException);
    const TransverseKvMatcher matcher(plan, "DBA cell symmetry");
    const std::array<double, 2> eps{latticeScale * 2e-6, latticeScale * 7e-6};
    for (double invalid :
         {-1., std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        EXPECT_THROW((void)matcher.match(invalid, eps), OpalException);
        EXPECT_THROW(
                (void)matcher.transport(canonicalReference(initialKv(0)), invalid), OpalException);
    }
    EXPECT_THROW((void)matcher.match(1000, {0, 7e-6}), OpalException);
    for (unsigned invalid = 0; invalid < 5; ++invalid) {
        TransverseKvMatcher::Settings settings;
        if (invalid == 0) settings.maximumIterations = 0;
        if (invalid == 1) settings.damping = 0;
        if (invalid == 2) settings.damping = 1.1;
        if (invalid == 3) settings.periodicTolerance = 0;
        if (invalid == 4) settings.updateTolerance = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW((void)matcher.match(1000, eps, settings), OpalException);
    }
    auto bad  = canonicalReference(initialKv(0));
    bad[0][0] = 0;
    EXPECT_THROW(
            (void)matcher.match(1000, eps, TransverseKvMatcher::Settings{}, bad), OpalException);
    bad       = canonicalReference(initialKv(0));
    bad[0][2] = bad[2][0] = .01 * std::sqrt(bad[0][0] * bad[2][2]);
    EXPECT_THROW((void)matcher.transport(bad, 1000), OpalException);
    bad       = canonicalReference(initialKv(0));
    bad[0][1] = bad[1][0] = 2 * std::sqrt(bad[0][0] * bad[1][1]);
    EXPECT_THROW((void)matcher.transport(bad, 1000), OpalException);
    bad       = canonicalReference(initialKv(0));
    bad[0][1] = 1e-6;
    EXPECT_THROW((void)matcher.transport(bad, 1000), OpalException);
    TransverseKvMatcher::Settings limited;
    limited.maximumIterations = 1;
    const auto unfinished     = matcher.match(1000, eps, limited);
    EXPECT_EQ(unfinished.status, TransverseKvMatcher::Status::IterationLimit);
    EXPECT_FALSE(unfinished.solution);
    EXPECT_EQ(unfinished.iterations.size(), 1u);
    TransverseKvMatcher::Settings rejected;
    rejected.linear.minimumModeSeparation = .2;
    const auto unsupported                = matcher.match(1000, eps, rejected);
    EXPECT_EQ(unsupported.status, TransverseKvMatcher::Status::RejectedMap);
    EXPECT_FALSE(unsupported.solution);
    rejected.linear.periodicTolerance = 0;
    const auto invalidLinear          = matcher.match(1000, eps, rejected);
    EXPECT_EQ(invalidLinear.status, TransverseKvMatcher::Status::RejectedMap);
    EXPECT_FALSE(invalidLinear.solution);
}

TEST_F(DbaKvTest, KvIterationDoesNotEnableOverlappingElements) {
    DbaCell cell;
    const auto source = cell.source();
    DummyLine line;
    DefaultVisitor visitor(line, false, false);
    const auto elements = cell.lattice.getElements();
    const auto bend     = std::find_if(elements.begin(), elements.end(), [](const auto& element) {
        return element->getType() == ElementType::SBEND;
    });
    ASSERT_NE(bend, elements.end());
    cell.lattice.visit(**bend, visitor, cell.bunch);
    cell.lattice.prepareSections();
    EXPECT_THROW(
            (void)buildSpaceChargeTransportPlan(
                    cell.lattice, cell.species, *source.pass, rayDt, cell.settings(2),
                    "overlap-rejected"),
            OpalException);
}

TEST_F(DbaKvTest, OuterIterationChecksLowerCurrentAgainstIndependentKvInsteadOfFittingOneCurrent) {
    try {
        const auto& plan = referencePlans().plan(16);
        const TransverseKvMatcher matcher(plan, "DBA cell symmetry");
        const std::array<double, 2> eps{latticeScale * 2e-6, latticeScale * 7e-6};
        const auto reference = kvReference(100, .0025);
        EXPECT_LT(
                kvDifference(canonicalReference(reference), canonicalReference(initialKv(100))),
                1e-8);
        const auto result = matcher.match(100, eps);
        ASSERT_TRUE(result.solution) << result.message;
        EXPECT_LT(
                kvDifference(result.solution->covariance, canonicalReference(initialKv(100))),
                3e-6);
        EXPECT_NEAR(6 * result.solution->planePhases[0], .7590578186134008, 5e-7);
        EXPECT_NEAR(6 * result.solution->planePhases[1], 1.6855700324740055, 5e-7);
        checkActions(result.solution->covariance, eps);
        std::cout << std::setprecision(17)
                  << "KV_OUTER_LOWER I=100 NS=16 iterations=" << result.iterations.size()
                  << " residual=" << result.solution->periodicResidual
                  << " Qx=" << 6 * result.solution->planePhases[0]
                  << " Qy=" << 6 * result.solution->planePhases[1] << '\n';
    } catch (const OpalException& error) {
        FAIL() << error.where() << ": " << error.what();
    }
}

TEST_F(DbaKvTest, UncoupledKvMatcherRejectsAResolvedSkewQuadrupole) {
    DbaCell cell;
    for (const auto& element : cell.lattice.getElements()) {
        if (auto* quad = dynamic_cast<MultipoleRep*>(element.get()))
            quad->setSkewComponent(1, momentumEV / Physics::c * .1 / (latticeScale * latticeScale));
    }
    const auto source = cell.source();
    const auto plan   = buildSpaceChargeTransportPlan(
            cell.lattice, cell.species, *source.pass, rayDt, cell.settings(2), "skew-unsupported");
    EXPECT_THROW((void)TransverseKvMatcher(plan, "DBA cell symmetry"), OpalException);
}
