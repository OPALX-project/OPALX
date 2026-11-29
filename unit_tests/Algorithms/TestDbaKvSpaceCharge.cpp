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
#include <iomanip>
#include <iostream>
#include <memory>
#include <vector>

#include "../TemporaryDirectory.h"
#include "AbstractObjects/OpalData.h"
#include "Algorithms/DefaultVisitor.h"
#include "Algorithms/PartData.h"
#include "Algorithms/SpaceChargeTransport.h"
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
    constexpr double ex = 2e-6 / u0, ey = 7e-6 / u0;
    constexpr double rayDt = 1.25e-11;
    const double gamma0 = std::hypot(1., u0), beta0 = u0 / gamma0;
    const double cellLength = 2 * Physics::pi / 3 + 2.2;
    const double perveancePerAmp =
            2 / (4 * Physics::pi * Physics::epsilon_0 * restEV * Physics::c * u0 * u0 * u0);
    struct Body {
        double length, kx, ky;
    };
    const std::array<Body, 5> bodies{
            {{Physics::pi / 3, .25, 0},
             {1, 0, 0},
             {.2, -2.84, 2.84},
             {1, 0, 0},
             {Physics::pi / 3, .25, 0}}};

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
                d[0] += 2 * (1 - std::cos(body.length / 2));
                d[1] += std::sin(body.length / 2);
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
        } else {
            // Independent periodic Newton/RK4 reference, 1000 A. The palindromic
            // B-D-Q-D-B cell has zero envelope slopes at its symmetry plane.
            // Recheck periodicity below instead of trusting these widths alone.
            EXPECT_EQ(current, 1000);
            result[0] = 0.00019084142420679767;
            result[2] = 0.00016073224414622726;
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
            const unsigned count = static_cast<unsigned>(std::ceil(body.length / maximumStep));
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
                    element.setAperture(ApertureType::RECTANGULAR, {1, .2, 1});
                    element.setCSTrafoGlobal2Local(pose);
                    element.fixPosition();
                    lattice.visit(element, visitor, bunch);
                };
                if (i == 0 || i == 4) {
                    SBendRep bend("DBA_B" + std::to_string(i));
                    bend.getGeometry() = Geometry::makeSBend(body.length, .5);
                    bend.setFullGap(0);
                    bend.setFringeIntegral(0);
                    bend.setFieldComponents({rigidity / 2}, {});
                    place(bend);
                    const double turn = body.length / 2;
                    position += pose.rotateFrom(
                            Vector_t<double, 3>(2 * (std::cos(turn) - 1), 0, 2 * std::sin(turn)));
                    angle += turn;
                } else {
                    if (i == 2) {
                        MultipoleRep quad("DBA_Q");
                        quad.getGeometry() = Geometry::makeStraight(body.length);
                        quad.setNormalComponent(1, rigidity * 2.84);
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
            result.ns                         = ns;
            result.external.richardsonLevels  = 1;
            result.external.integrationMethod = ExternalFieldRayTracker::IntegrationMethod::DOP853;
            return result;
        }
        LinearTransferMapBuilder::Result source() {
            const auto external = settings(1).external;
            ExternalFieldRayTracker tracker(lattice, species, external.integrationMethod);
            ExternalFieldRayTracker::State ray;
            ray.momentum = {0, 0, u0};
            auto frame   = LinearTransferMapBuilder::initialFrame(lattice, ray.momentum);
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
                transverseError(sectionCovariance(coarse, .1), sectionCovariance(fine, .1)), 1e-9);
        EXPECT_LT(transverseError(sectionCovariance(fine, .1), sectionCovariance(start, .1)), 1e-8);
        const auto qx = ringTune({fine[4], fine[5], fine[6], fine[7]});
        const auto qy = ringTune({fine[8], fine[9], fine[10], fine[11]});
        EXPECT_NEAR(qx, current == 0 ? .7701075691328535 : .6637920064424928, 1e-9);
        EXPECT_NEAR(qy, current == 0 ? 1.6895363970202111 : 1.651228326093787, 1e-9);
    }
}

TEST_F(DbaKvTest, ActualDbaHalfMapsAndMidpointKicksConvergeToKvTransport) {
    std::string stage = "source";
    try {
        DbaCell cell;
        const auto source = cell.source();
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
        constexpr double current = 1000, sigmaZ = .1;
        const auto initial  = sectionCovariance(initialKv(current), sigmaZ);
        const auto expected = sectionCovariance(kvReference(current, .0025), sigmaZ);
        std::vector<Matrix> covariances;
        std::vector<std::array<double, 2>> tuneValues;
        for (std::size_t ns : {1u, 2u, 4u, 8u, 16u}) {
            stage           = "plan NS=" + std::to_string(ns);
            const auto plan = buildSpaceChargeTransportPlan(
                    cell.lattice, cell.species, *source.pass, rayDt, cell.settings(ns), "dba-kv");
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
        stage           = "finite-length scan";
        const auto plan = buildSpaceChargeTransportPlan(
                cell.lattice, cell.species, *source.pass, rayDt, cell.settings(64),
                "dba-finite-length");
        double previousLengthError = 0;
        for (double length : {.05, .1, .2}) {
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
        FAIL() << stage << ": " << error.where() << ": " << error.what();
    }
}
