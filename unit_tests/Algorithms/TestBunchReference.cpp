//
// Tests of BunchReference: where each beam's reference particle starts, how it advances and the
// reference pass before tracking.
//
#include <gtest/gtest.h>

#include "Ippl.h"

// Opens the rows of a Monitor (Monitor::lossDs_m, Monitor::numPassages_m and the vectors of
// LossDataSink) to the tests.
#define private public
#include "AbsBeamline/Monitor.h"
#undef private

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "../PSISectorMap.h"
#include "../TemporaryDirectory.h"
#include "AbsBeamline/ConstantEFieldCavity.h"
#include "AbsBeamline/CyclotronSector.h"
#include "AbsBeamline/Drift.h"
#include "AbsBeamline/Multipole.h"
#include "AbsBeamline/RFCavity.h"
#include "AbsBeamline/SBend.h"
#include "AbsBeamline/SingleGap.h"
#include "Algorithms/BunchReference.h"
#include "Algorithms/StepSizeConfig.h"
#include "BeamlineGeometry/Geometry.h"
#include "Distribution/EmittingSamplers.h"
#include "Distribution/SamplingBase.hpp"
#include "Elements/OpalBeamline.h"
#include "Fields/Fieldmap.h"
#include "Moments/BeamMoments.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "SpaceCharge/SpaceChargeAlgorithm.h"
#include "SpaceCharge/SpaceChargeSolver.h"
#include "Steppers/NumericalIntegrator.h"
#include "Structure/Beam.h"
#include "Structure/BoundingBox.h"
#include "Utilities/LogicalError.h"
#include "Utilities/OpalException.h"
#include "Utilities/Util.h"
#include "Utility/Inform.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

extern Inform* gmsg;

namespace {
    using Vector = Vector_t<double, 3>;

    /// Reports the emission offsets R0 and P0 of a source.
    class OffsetSampler : public SamplingBase {
    public:
        using SamplingBase::SamplingBase;
        bool hasInitialReferencePosition() const override { return true; }
        Vector getInitialReferencePosition() const override { return Vector({1e-3, 0.0, 0.02}); }
        bool hasInitialReferenceMomentum() const override { return true; }
        Vector getInitialReferenceMomentum() const override { return Vector({0.0, 0.01, 0.2}); }
    };

    /// A uniform magnetic field along y in lab x, y and z from -1 m to 1 m, for the reference
    /// and for the bunch.
    class UniformMagneticField final : public ElementBase {
    public:
        explicit UniformMagneticField(double field) : ElementBase("B"), field_m(field) {
            getGeometry().setElementLength(2.0);
            setReach(1.0);
            setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector({0.0, 0.0, -1.0}), Quaternion()));
            fixPosition();
        }
        void initialise(PartBunch_t*) override {}
        void getFieldExtent(double& zBegin, double& zEnd) const override {
            zBegin = 0.0;
            zEnd   = 2.0;
        }
        void applyOnHost(const Vector&, double, Vector&, Vector& magnetic) override {
            magnetic(1) += field_m;
        }
        void apply(const std::shared_ptr<ParticleContainer_t>& pc, const StepTime&) override {
            auto B             = pc->B.getView();
            const double field = field_m;
            Kokkos::parallel_for(
                    "UniformMagneticField::apply", pc->getLocalNum(),
                    KOKKOS_LAMBDA(const size_t i) { B(i)(1) += field; });
        }
        ElementType getType() const override { return ElementType::ANY; }

    private:
        double field_m;
    };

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

    /**
     * A thin element that acts when a particle passes a plane. It keeps the arguments of every
     * applyPlanesOnHost() call and adds kick to the x momentum and shift to the x position of the
     * end state, the same whether it records or not.
     */
    class PlaneElement final : public FramelessElement {
    public:
        /// The arguments of one applyPlanesOnHost() call.
        struct Call {
            track_reference::State start, end;
            double startTime, endTime;
            bool record;
            double mass, charge;  ///< Of the particle handed over (eV and e).
            Vector electricField, magneticField;
            double momentumAt;
        };

        explicit PlaneElement(
                const CoordinateSystemTrafo& placement, const std::string& name = "PLANE")
            : FramelessElement(name) {
            setCSTrafoGlobal2Local(placement);
            fixPosition();
        }
        void initialise(PartBunch_t*) override {}
        void getFieldExtent(double& zBegin, double& zEnd) const override {
            zBegin = 0.0;
            zEnd   = 0.0;
        }
        bool hasPlanes() const override { return planes; }
        bool applyPlanesOnHost(
                const PartData& particle, const track_reference::Segment& segment,
                track_reference::State& end, const bool record) override {
            calls.push_back(
                    {segment.start, end, segment.startTime, segment.endTime, record,
                     particle.getM(), particle.getQ(), segment.electricField, segment.magneticField,
                     segment.momentumAt});
            if (order) order->push_back(getName());
            if (kick == 0.0 && shift == 0.0) return false;
            end.momentum(0) += kick;
            end.position(0) += shift;
            return true;
        }

        /// The calls so far.
        std::vector<Call> calls;
        /// Added to the x momentum of the end state in each call; 0 leaves it alone.
        double kick = 0.0;
        /// Added to the x position of the end state in each call (m); 0 leaves it alone.
        double shift = 0.0;
        /// What hasPlanes() returns.
        bool planes = true;
        /// If set, each call appends the element's name to it.
        std::vector<std::string>* order = nullptr;
    };

    /**
     * A weak focusing field around the vertical line through lab point centre: B_y = B0 (r/rho)^-n,
     * with r the distance from that line, and the radial field y dB_y/dr, which makes the field
     * free of curl to first order in y. Its tunes are sqrt(1 - n) in x and sqrt(n) in y.
     */
    class WeakFocusingField final : public FramelessElement {
    public:
        WeakFocusingField(const Vector& centre, double field, double radius, double index)
            : FramelessElement("WEAKFOCUSING"),
              centre_m(centre),
              field_m(field),
              radius_m(radius),
              index_m(index) {
            getGeometry().setElementLength(2.0);
            setReach(1.0);
            setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector({0.0, 0.0, -1.0}), Quaternion()));
            fixPosition();
        }
        void initialise(PartBunch_t*) override {}
        void getFieldExtent(double& zBegin, double& zEnd) const override {
            zBegin = 0.0;
            zEnd   = 2.0;
        }
        void applyOnHost(const Vector& local, double, Vector&, Vector& magnetic) override {
            const Vector r      = local + Vector({0.0, 0.0, -1.0}) - centre_m;
            const double radial = std::hypot(r(0), r(2));
            const double by     = field_m * std::pow(radial / radius_m, -index_m);
            const double br     = -index_m * by * r(1) / radial;
            magnetic(0) += br * r(0) / radial;
            magnetic(1) += by;
            magnetic(2) += br * r(2) / radial;
        }
        ElementType getType() const override { return ElementType::ANY; }

    private:
        Vector centre_m;
        double field_m, radius_m, index_m;
    };

    /// An element without field, 1 cm long, whose entrance plane is the plane z = 0 of
    /// @p placement.
    class PlaneMarker final : public FramelessElement {
    public:
        PlaneMarker(const std::string& name, const CoordinateSystemTrafo& placement)
            : FramelessElement(name) {
            getGeometry().setElementLength(0.01);
            setCSTrafoGlobal2Local(placement);
            fixPosition();
        }
        void initialise(PartBunch_t*) override {}
        void getFieldExtent(double& zBegin, double& zEnd) const override {
            zBegin = 0.0;
            zEnd   = 0.01;
        }
        ElementType getType() const override { return ElementType::ANY; }
    };

    /// A space-charge algorithm without self field; the references see none anyway.
    class NoSelfField final : public opalx::spacecharge::SpaceChargeAlgorithm {
    public:
        opalx::spacecharge::SpaceChargeSolveResult solve(
                const opalx::spacecharge::SpaceChargeSolveContext&) override {
            return {};
        }
        opalx::spacecharge::SolveFrame solveFrame() const override {
            return opalx::spacecharge::SolveFrame::Reference;
        }
    };

    class BunchReferenceTest : public ::testing::Test {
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

        // Three beams of protons at PC = 0.1 GeV; only the first holds particles.
        void SetUp() override {
            const auto beam = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
            Attributes::setPredefinedString(*beam->findAttribute("PARTICLE"), "PROTON");
            Attributes::setReal(*beam->findAttribute("PC"), 0.1);
            bunch_m = std::make_unique<PartBunch_t>(
                    std::vector(3, opalx::test::bunchBeam(*beam, 8)),
                    opalx::spacecharge::CartesianDomainConfig3D{});
            auto pc = bunch_m->getParticleContainer(0);
            pc->createParticles(3);
            auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
            auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->P.getView());
            for (size_t i = 0; i < 3; ++i) {
                R(i) = Vector({1e-3 * i, -2e-3, 0.01 + 1e-3 * i});
                P(i) = Vector({0.001 * i, 0.0, 0.1 + 0.01 * i});
            }
            Kokkos::deep_copy(pc->R.getView(), R);
            Kokkos::deep_copy(pc->P.getView(), P);
            bunch_m->resetPcActive();
        }

        /// The integration scheme @p name, whose reference step BunchReference uses.
        std::unique_ptr<NumericalIntegrator> scheme(const std::string& name) {
            return makeNumericalIntegrator(
                    name, {*bunch_m, beamline_m, solver_m, samplers_m, {}, 0, false});
        }

        /**
         * Put @p elements, which make a field of 1 T along y, into the beamline and start every
         * reference at the origin, along z, at the BEAM momentum. The references then circle
         * with a radius of about 0.33 m around x = -0.33 m. @return The period of the orbit (s).
         */
        double startCircularOrbits(
                const std::vector<std::shared_ptr<ElementBase>>& elements = {
                        std::make_shared<UniformMagneticField>(1.0)}) {
            const double field = 1.0;
            placeInBeamline(elements);
            for (const auto& pc : bunch_m->getParticleContainers()) {
                const PartData& reference = *pc->getReference();
                pc->setRefPartR(Vector(0.0));
                pc->setRefPartP(Vector({0.0, 0.0, reference.getP() / reference.getM()}));
            }
            const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
            return Physics::two_pi * reference.getGamma() * reference.getM()
                   / (Physics::c * Physics::c * reference.getQ() * field);
        }

        static void expectNear(const Vector& actual, const Vector& expected, double tolerance) {
            for (unsigned d = 0; d < 3; ++d)
                EXPECT_NEAR(actual(d), expected(d), tolerance) << d;
        }

        /// Expect the same position and momentum, bit for bit.
        static void expectSame(
                const track_reference::State& actual, const track_reference::State& expected) {
            expectNear(actual.position, expected.position, 0.0);
            expectNear(actual.momentum, expected.momentum, 0.0);
        }

        /// The record flags of the calls @p element got since the last time; clears its calls.
        static std::set<bool> takeRecordFlags(PlaneElement& element) {
            std::set<bool> flags;
            for (const auto& call : element.calls)
                flags.insert(call.record);
            element.calls.clear();
            return flags;
        }

        /// Start the reference of every beam at the origin with momentum @p momentum.
        void startAtOrigin(const Vector& momentum) {
            for (const auto& pc : bunch_m->getParticleContainers()) {
                pc->setRefPartR(Vector(0.0));
                pc->setRefPartP(momentum);
            }
        }

        /// Start the reference of every beam at lab z = @p z on the axis, along z, at the BEAM
        /// momentum. @return The kinetic energy of the reference of the first beam (eV).
        double startOnAxisAt(double z) {
            for (const auto& pc : bunch_m->getParticleContainers()) {
                const PartData& reference = *pc->getReference();
                pc->setRefPartR(Vector({0.0, 0.0, z}));
                pc->setRefPartP(Vector({0.0, 0.0, reference.getP() / reference.getM()}));
            }
            return kineticEnergy();
        }

        /// The kinetic energy of the reference of the first beam (eV).
        double kineticEnergy() const {
            const auto pc = bunch_m->getParticleContainer(0);
            return Util::getKineticEnergy(pc->getRefPartP(), pc->getReference()->getM());
        }

        /// Take one step of @p h as ParallelTracker does: time step, time, advance().
        void stepBy(BunchReference& references, double h) {
            bunch_m->setTimeStep(h);
            bunch_m->incrementT();
            references.advance();
        }

        /// Move the particles of the first beam to lab z = @p z.
        void moveParticlesTo(double z) {
            auto pc = bunch_m->getParticleContainer(0);
            auto R  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
            for (size_t i = 0; i < pc->getLocalNum(); ++i)
                R(i)(2) = z;
            Kokkos::deep_copy(pc->R.getView(), R);
        }

        /**
         * Give the first beam @p count particles more, normally distributed in all six
         * coordinates with correlations, 1 cm long and with a momentum spread of @p spread.
         */
        void addParticles(const size_t count, const double spread = 1e-3) {
            auto pc          = bunch_m->getParticleContainer(0);
            const double p0  = pc->getReference()->getP() / pc->getReference()->getM();
            const size_t old = pc->getLocalNum();
            pc->createParticles(count);
            auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
            auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->P.getView());
            std::mt19937_64 engine(7 + ippl::Comm->rank());
            std::normal_distribution<double> normal;
            for (size_t i = 0; i < old + count; ++i) {
                std::array<double, 6> g;
                for (double& value : g)
                    value = normal(engine);
                R(i) = Vector({1e-3 * g[0], 2e-3 * g[1] + 1e-3 * g[0], 1e-2 * g[2]});
                P(i) = p0
                       * Vector(
                               {1e-3 * g[3] + 5e-4 * g[1], 2e-3 * g[4] - 1e-3 * g[2],
                                1.0 + spread * (g[5] + 0.3 * g[0])});
            }
            Kokkos::deep_copy(pc->R.getView(), R);
            Kokkos::deep_copy(pc->P.getView(), P);
            bunch_m->resetPcActive();
        }

        /**
         * The covariance of (x, a, y, b, delta) of the particles of the first beam over all
         * ranks, a = px/p0 minus @p behind z for z < 0 and minus @p ahead z for z > 0.
         */
        closed_orbit::Matrix<5> covarianceOfParticles(const double behind, const double ahead) {
            auto pc         = bunch_m->getParticleContainer(0);
            const double p0 = euclidean_norm(pc->getRefPartP());
            auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
            auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->P.getView());
            // Number of particles, sums of u and of u u^T.
            std::array<double, 31> sums{};
            for (size_t i = 0; i < pc->getLocalNum(); ++i) {
                const double z = R(i)(2);
                const std::array<double, 5> u{
                        R(i)(0), P(i)(0) / p0 - (z < 0.0 ? behind : ahead) * z, R(i)(1),
                        P(i)(1) / p0, P(i)(2) / p0 - 1.0};
                sums[30] += 1.0;
                for (size_t k = 0; k < 5; ++k) {
                    sums[k] += u[k];
                    for (size_t l = 0; l < 5; ++l)
                        sums[5 + 5 * k + l] += u[k] * u[l];
                }
            }
            ippl::Comm->allreduce(sums.data(), sums.size(), std::plus<double>());
            closed_orbit::Matrix<5> covariance;
            for (size_t k = 0; k < 5; ++k)
                for (size_t l = 0; l < 5; ++l)
                    covariance[k][l] = sums[5 + 5 * k + l] / sums[30]
                                       - sums[k] * sums[l] / (sums[30] * sums[30]);
            return covariance;
        }

        /**
         * Expect that the particles of the first beam have the matched sizes of @p result on the
         * launch plane, apart from the change of px by @p behind z and @p ahead z.
         */
        void expectMatchedParticles(
                const closed_orbit::Result& result, const double behind, const double ahead) {
            const closed_orbit::Matrix<5> particles = covarianceOfParticles(behind, ahead);
            const closed_orbit::Matrix4& sizes      = result.match->covariances.front();
            for (size_t i = 0; i < 4; ++i)
                for (size_t j = 0; j < 4; ++j)
                    EXPECT_NEAR(
                            particles[i][j], sizes[i][j],
                            1e-5 * std::sqrt(sizes[i][i] * sizes[j][j]))
                            << i << j;
            EXPECT_NEAR(result.match->deltaSpread, std::sqrt(particles[4][4]), 1e-9);
            for (size_t i = 0; i < 4; ++i)
                EXPECT_NEAR(
                        particles[i][4], result.optics.planes[0].dispersion[i] * particles[4][4],
                        1e-5 * std::sqrt(sizes[i][i] * particles[4][4]))
                        << i;
        }

        /// Place @p elements in the beamline and build its element grid.
        void placeInBeamline(const std::vector<std::shared_ptr<ElementBase>>& elements) {
            for (const auto& element : elements)
                beamline_m.addElement(element, *bunch_m);
            beamline_m.placeElements();
            beamline_m.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
        }

        /**
         * Place a weak focusing ring of 1 T and field index @p index whose closed orbit passes
         * @p offset outside the origin, with the entrance planes of four markers on the closed
         * orbit, one on the launch plane. @return The radius of the closed orbit (m).
         */
        double placeWeakFocusingRing(const double index, const double offset) {
            const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
            const double field        = 1.0;
            const double rho          = reference.getP() / (Physics::c * reference.getQ() * field);
            const Vector centre({-rho + offset, 0.0, 0.0});
            std::vector<std::shared_ptr<ElementBase>> elements{
                    std::make_shared<WeakFocusingField>(centre, field, rho, index)};
            for (const int degrees : {0, 90, 180, 270}) {
                const double theta = degrees * Physics::pi / 180;
                const Vector tangent({-std::sin(theta), 0.0, std::cos(theta)});
                elements.push_back(
                        std::make_shared<PlaneMarker>(
                                "P" + std::to_string(degrees),
                                CoordinateSystemTrafo(
                                        centre
                                                + rho
                                                          * Vector(
                                                                  {std::cos(theta), 0.0,
                                                                   std::sin(theta)}),
                                        getQuaternion(tangent, Vector({0.0, 0.0, 1.0})))));
            }
            placeInBeamline(elements);
            return rho;
        }

        /**
         * A ring of 6 equal cells: two 30 degree sector bends, 1 m drift, 0.2 m quadrupole, 1 m
         * drift. All fields end abruptly. The design orbit starts at the origin along z.
         */
        struct HardEdgeRing {
            static constexpr double rho = 2.0, angle = Physics::pi / 6;
            /// k > 0 focuses in y.
            static constexpr double quadLength = 0.2, k = 2.84;
            static constexpr double circumference = 6 * (2 * rho * angle + 2.0 + quadLength);

            /// Along the design orbit, from the first bend.
            std::vector<std::shared_ptr<ElementBase>> elements;
            /// The matrices of (x, a, delta) and (y, b, 1) from the origin to the entrance plane
            /// of each element.
            std::vector<closed_orbit::Matrix<3>> toEntranceX, toEntranceY;
            /// The same for one turn.
            closed_orbit::Matrix<3> turnX, turnY;
        };

        /// Place a HardEdgeRing for the reference particle of the first beam.
        HardEdgeRing placeHardEdgeRing() {
            const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
            const double rho = HardEdgeRing::rho, angle = HardEdgeRing::angle;
            const double quadLength = HardEdgeRing::quadLength, k = HardEdgeRing::k;
            const double rigidity = reference.getP() / (Physics::c * reference.getQ());  // T m

            // The matrices: drift, bend, quadrupole.
            using closed_orbit::Matrix;
            const auto product = [](const Matrix<3>& a, const Matrix<3>& b) {
                Matrix<3> c{};
                for (size_t i = 0; i < 3; ++i)
                    for (size_t j = 0; j < 3; ++j)
                        for (size_t l = 0; l < 3; ++l)
                            c[i][j] += a[i][l] * b[l][j];
                return c;
            };
            const auto driftOf = [](double length) {
                return Matrix<3>{{{1, length, 0}, {0, 1, 0}, {0, 0, 1}}};
            };
            const double c = std::cos(angle), s = std::sin(angle);
            const Matrix<3> bendX{{{c, rho * s, rho * (1 - c)}, {-s / rho, c, s}, {0, 0, 1}}};
            const double kappa = std::sqrt(k), f = kappa * quadLength;
            const Matrix<3> quadX{
                    {{std::cosh(f), std::sinh(f) / kappa, 0},
                     {kappa * std::sinh(f), std::cosh(f), 0},
                     {0, 0, 1}}};
            const Matrix<3> quadY{
                    {{std::cos(f), std::sin(f) / kappa, 0},
                     {-kappa * std::sin(f), std::cos(f), 0},
                     {0, 0, 1}}};

            HardEdgeRing ring;
            auto& [elements, toEntranceX, toEntranceY, mx, my] = ring;
            mx = my = driftOf(0.0);
            Vector position(0.0);
            double theta     = 0.0;
            const auto xAxis = [&] {
                return Vector({std::cos(theta), 0.0, std::sin(theta)});
            };
            const auto zAxis = [&] {
                return Vector({-std::sin(theta), 0.0, std::cos(theta)});
            };
            const auto places = [&](const std::shared_ptr<ElementBase>& element) {
                element->setCSTrafoGlobal2Local(CoordinateSystemTrafo(
                        position, getQuaternion(zAxis(), Vector({0.0, 0.0, 1.0}))));
                element->fixPosition();
                elements.push_back(element);
                toEntranceX.push_back(mx);
                toEntranceY.push_back(my);
            };
            const auto drift = [&](double length) {
                position += length * zAxis();
                mx = product(driftOf(length), mx);
                my = product(driftOf(length), my);
            };
            const auto bend = [&](const std::string& name) {
                auto element           = std::make_shared<SBend>(name);
                element->getGeometry() = Geometry::makeSBend(rho * angle, 1 / rho);
                element->getGeometry().setElementLength(rho * angle);
                element->getGeometry().setBendAngle(angle);
                element->setB(rigidity / rho);
                places(element);
                const Vector centre = position - rho * xAxis();
                theta += angle;
                position = centre + rho * xAxis();
                mx       = product(bendX, mx);
                my       = product(driftOf(rho * angle), my);
            };
            for (int cell = 0; cell < 6; ++cell) {
                bend("B" + std::to_string(2 * cell));
                bend("B" + std::to_string(2 * cell + 1));
                drift(1.0);
                auto quadrupole = std::make_shared<Multipole>("Q" + std::to_string(cell));
                quadrupole->getGeometry().setElementLength(quadLength);
                quadrupole->setNormalComponent(1, -k * rigidity);
                places(quadrupole);
                position += quadLength * zAxis();
                mx = product(quadX, mx);
                my = product(quadY, my);
                drift(1.0);
            }
            EXPECT_NEAR(euclidean_norm(position), 0.0, 1e-12);
            placeInBeamline(elements);
            return ring;
        }

        static std::shared_ptr<Multipole> makeQuadrupole(
                const std::string& name, const double x, const double length) {
            auto quadrupole = std::make_shared<Multipole>(name);
            quadrupole->getGeometry().setElementLength(length);
            quadrupole->setCSTrafoGlobal2Local(
                    CoordinateSystemTrafo(Vector({x, 0.0, 0.0}), Quaternion()));
            quadrupole->fixPosition();
            return quadrupole;
        }

        /// A MONITOR of 1 cm, the length OpalMonitor gives it, with its frame at @p placement.
        static std::shared_ptr<Monitor> makeMonitor(const CoordinateSystemTrafo& placement) {
            auto monitor = std::make_shared<Monitor>("M");
            monitor->getGeometry().setElementLength(0.01);
            monitor->setCSTrafoGlobal2Local(placement);
            monitor->fixPosition();
            return monitor;
        }

        static StepSizeConfig schedule(
                const double dt, const double zStop, const unsigned long steps) {
            StepSizeConfig stepSizes;
            stepSizes.push_back(dt, zStop, steps);
            stepSizes.resetIterator();
            return stepSizes;
        }

        /// What @p action writes to gmsg at level 2 and below, with 17 digits.
        static std::string logOf(const std::function<void()>& action) {
            std::ostringstream output;
            Inform log("", output, INFORM_ALL_NODES);
            log.setOutputLevel(2);
            log.precision(17);
            Inform* const quiet = gmsg;
            gmsg                = &log;
            try {
                action();
            } catch (...) {
                gmsg = quiet;
                throw;
            }
            gmsg = quiet;
            return output.str();
        }

        /// The number after @p label in @p text; NaN if @p label is not in it.
        static double numberAfter(const std::string& text, const std::string& label) {
            const auto at = text.find(label);
            if (at == std::string::npos) return std::numeric_limits<double>::quiet_NaN();
            return std::stod(text.substr(at + label.size()));
        }

        /// The rows of one step of a monitor's H5 file.
        struct MonitorStep {
            /// The ids of the rows, sorted.
            std::vector<h5_int64_t> ids;
            /// The turn of each row, in the order of the file.
            std::vector<h5_int64_t> turns;
            /// Whether the step has the attributes of a reference row (SPOS).
            bool hasReference = false;
        };

        /// @brief The steps of the monitor's H5 file @p fileName.
        static std::vector<MonitorStep> readMonitorSteps(const std::string& fileName) {
            const h5_file_t file = H5OpenFile(fileName.c_str(), H5_O_RDONLY, H5_PROP_DEFAULT);
            std::vector<MonitorStep> steps(std::max<h5_int64_t>(0, H5GetNumSteps(file)));
            for (size_t step = 0; step < steps.size(); ++step) {
                H5SetStep(file, static_cast<h5_int64_t>(step));
                MonitorStep& out = steps[step];
                out.ids.resize(std::max<h5_ssize_t>(0, H5PartGetNumParticles(file)));
                out.turns.resize(out.ids.size());
                if (!out.ids.empty()) {
                    H5PartReadDataInt64(file, "id", out.ids.data());
                    H5PartReadDataInt64(file, "turn", out.turns.data());
                }
                std::sort(out.ids.begin(), out.ids.end());
                out.hasReference = H5HasStepAttrib(file, "SPOS") > 0;
            }
            H5CloseFile(file);
            return steps;
        }

        /// The segment from @p start at @p startTime to @p endTime (s), without fields.
        static track_reference::Segment segment(
                const track_reference::State& start, double startTime, double endTime) {
            track_reference::Segment out;
            out.start     = start;
            out.startTime = startTime;
            out.endTime   = endTime;
            return out;
        }

        std::unique_ptr<PartBunch_t> bunch_m;
        OpalBeamline beamline_m;
        /// The particle handed to OpalBeamline::applyPlanesOnHost(): a proton (eV).
        const PartData proton_m{1.0, 9.382720813e8, 1e8};
        opalx::spacecharge::SpaceChargeSolver solver_m{std::make_unique<NoSelfField>(), 3};
        EmittingSamplers samplers_m;
    };

    TEST_F(BunchReferenceTest, InitialPoseFromMeanThenSamplerThenDesign) {
        const auto mean = opalx::moments::compute(
                *bunch_m->getParticleContainer(0),
                opalx::moments::Moment::MeanPosition | opalx::moments::Moment::MeanMomentum);
        const auto sampler = std::make_shared<OffsetSampler>(bunch_m->getParticleContainer(1));
        const auto boris   = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0);
        references.setInitialPoses(EmittingSamplers({{}, {sampler}, {}}));

        const auto& withParticles = *bunch_m->getParticleContainer(0);
        expectNear(withParticles.getRefPartR(), mean.meanR(), 1e-18);
        expectNear(withParticles.getRefPartP(), mean.meanP(), 1e-16);

        const auto& emitting = *bunch_m->getParticleContainer(1);
        expectNear(emitting.getRefPartR(), sampler->getInitialReferencePosition(), 0.0);
        expectNear(emitting.getRefPartP(), sampler->getInitialReferenceMomentum(), 0.0);

        const auto& design        = *bunch_m->getParticleContainer(2);
        const PartData& reference = *design.getReference();
        expectNear(design.getRefPartR(), Vector(0.0), 0.0);
        expectNear(
                design.getRefPartP(), Vector({0.0, 0.0, reference.getP() / reference.getM()}), 0.0);
        EXPECT_NEAR(design.getRefPartP()(2), 0.1 / 0.93827208816, 1e-6);
    }

    TEST_F(BunchReferenceTest, BeamReferenceMomentumOverridesTheMean) {
        const auto mean = opalx::moments::compute(
                *bunch_m->getParticleContainer(0), opalx::moments::Moment::MeanPosition);
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {Vector({0.0, 0.0, 0.5})}, 0);
        references.setInitialPoses(EmittingSamplers());

        const auto& pc = *bunch_m->getParticleContainer(0);
        expectNear(pc.getRefPartR(), mean.meanR(), 1e-18);
        expectNear(pc.getRefPartP(), Vector({0.0, 0.0, 0.5}), 0.0);
    }

    TEST_F(BunchReferenceTest, AdvanceInADriftMovesByBetaCDt) {
        const auto drift = std::make_shared<Drift>("D");
        drift->getGeometry().setElementLength(2.0);
        drift->setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector(0.0), Quaternion()));
        drift->fixPosition();
        beamline_m.addElement(drift, *bunch_m);
        beamline_m.placeElements();
        beamline_m.buildElementMapping(defaultElementMappingGrid, defaultElementReach);

        // The reference sits at the origin of its frame and moves obliquely, with the reference
        // step of each scheme.
        auto pc         = bunch_m->getParticleContainer(0);
        const Vector p0 = Vector({0.03, 0.0, 0.12});
        const double dt = 1e-11;
        bunch_m->setTimeStep(dt);
        for (const std::string name : {"BORIS", "RK4"}) {
            SCOPED_TRACE(name);
            pc->setToLabTrafo(CoordinateSystemTrafo());
            pc->setRefPartR(Vector(0.0));
            pc->setRefPartP(p0);
            pc->set_sPos(0.3);
            const auto integrator = scheme(name);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0);

            // Nothing moves before the bunch time is positive.
            bunch_m->setT(0.0);
            references.advance();
            expectNear(pc->getRefPartR(), Vector(0.0), 0.0);
            EXPECT_EQ(pc->get_sPos(), 0.3);

            bunch_m->setT(dt);
            references.advance();
            const double norm = std::sqrt(dot(p0, p0));
            const double ds   = norm / std::sqrt(1.0 + norm * norm) * Physics::c * dt;
            expectNear(pc->getRefPartR(), ds / norm * p0, 1e-16);
            expectNear(pc->getRefPartP(), p0, 1e-16);
            EXPECT_NEAR(pc->get_sPos(), 0.3 + ds, 1e-15);
            EXPECT_FALSE(references.hitElement());
        }
    }

    TEST_F(BunchReferenceTest, ClosedLineCountsOneTurnPerRevolution) {
        const double period         = startCircularOrbits();
        const unsigned stepsPerTurn = 500;
        const double dt             = period / stepsPerTurn;
        bunch_m->setTimeStep(dt);
        auto pc = bunch_m->getParticleContainer(0);
        for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
            SCOPED_TRACE(name);
            pc->setRefPartR(Vector(0.0));
            pc->setRefPartP(
                    Vector({0.0, 0.0, pc->getReference()->getP() / pc->getReference()->getM()}));
            const unsigned long long turnsBefore = pc->getTurns();
            const auto integrator                = scheme(name);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
            references.setLaunchPlanes();
            for (unsigned step = 1; step <= 3 * stepsPerTurn + stepsPerTurn / 2; ++step) {
                bunch_m->setT(step * dt);
                references.advance();
                if (step % stepsPerTurn == stepsPerTurn / 2) {
                    EXPECT_EQ(pc->getTurns() - turnsBefore, step / stepsPerTurn) << step;
                }
            }
            EXPECT_EQ(pc->getTurns() - turnsBefore, 3u);
            EXPECT_FALSE(references.hitElement());
        }
    }

    TEST_F(BunchReferenceTest, LastStepOfTheTurnsEndsOnTheLaunchPlane) {
        const double period            = startCircularOrbits();
        const unsigned stepsPerTurn    = 500;
        const double dt                = period / stepsPerTurn;
        const unsigned long long turns = 2;
        for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
            SCOPED_TRACE(name);
            SetUp();  // a fresh bunch, so the turn counts start at 0
            auto pc = bunch_m->getParticleContainer(0);
            const Vector p0({0.0, 0.0, pc->getReference()->getP() / pc->getReference()->getM()});
            for (const auto& container : bunch_m->getParticleContainers()) {
                container->setRefPartR(Vector(0.0));
                container->setRefPartP(p0);
            }
            const track_reference::LaunchPlane plane(Vector(0.0), p0);
            const auto integrator = scheme(name);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
            references.setLaunchPlanes();
            BunchReference openLine(*bunch_m, beamline_m, *integrator, {}, 0, false);
            openLine.setLaunchPlanes();

            // The steps of ParallelTracker: changeDT(), advanceReference().
            bunch_m->setT(0.0);
            std::vector<unsigned> countedAt;
            unsigned step = 0, shortened = 0;
            while (pc->getTurns() < turns && step < 3 * stepsPerTurn) {
                const Vector r = pc->getRefPartR(), p = pc->getRefPartP();
                const double s                  = pc->get_sPos();
                const unsigned long long before = pc->getTurns();
                const double h                  = references.stepToLaunchPlane(dt, turns);
                EXPECT_EQ(references.stepToLaunchPlane(dt, std::nullopt), dt);
                EXPECT_EQ(openLine.stepToLaunchPlane(dt, turns), dt);
                expectNear(pc->getRefPartR(), r, 0.0);
                expectNear(pc->getRefPartP(), p, 0.0);
                EXPECT_EQ(pc->get_sPos(), s);
                EXPECT_EQ(pc->getTurns(), before);
                EXPECT_FALSE(references.hitElement());
                if (h != dt) ++shortened;

                bunch_m->setTimeStep(h);
                bunch_m->incrementT();
                references.advance();
                ++step;
                ASSERT_LE(pc->getTurns(), before + 1);
                if (pc->getTurns() > before) countedAt.push_back(step);
            }
            ASSERT_EQ(pc->getTurns(), turns);
            ASSERT_EQ(countedAt.size(), 2u);
            EXPECT_NEAR(countedAt[0], stepsPerTurn, 1);
            EXPECT_EQ(countedAt[1], step);
            EXPECT_EQ(shortened, 1u);
            const double ahead = plane.distance(pc->getRefPartR());
            EXPECT_GE(ahead, 0.0);
            EXPECT_LE(ahead, 1e-12);

            // Boris turns the momentum by 2 atan(omega dt / 2) per step instead of omega dt, so
            // its turn lasts omega dt / (2 atan(omega dt / 2)) periods, (omega dt)^2 / 12 = 1.3e-5
            // longer; the turn of RK4 is (omega dt)^4 / 120 = 2e-10 of a period longer. The
            // tolerance, 1e-3 of the Boris lengthening (1.3e-8 of the time), covers the RK4 error
            // and the landing within 1e-12 m (4e-21 s).
            const double omegaDt = Physics::two_pi / stepsPerTurn;
            const double lengthening =
                    name == "RK4" ? 1.0 : omegaDt / (2.0 * std::atan(0.5 * omegaDt));
            EXPECT_NEAR(
                    bunch_m->getT(), turns * period * lengthening,
                    1e-3 * turns * period * omegaDt * omegaDt / 12);

            // The next step, aiming at three turns, starts on the plane: it is not shortened
            // and does not count again.
            const double h = references.stepToLaunchPlane(dt, turns + 1);
            EXPECT_EQ(h, dt);
            bunch_m->setTimeStep(h);
            bunch_m->incrementT();
            references.advance();
            EXPECT_EQ(pc->getTurns(), turns);
            EXPECT_GT(plane.distance(pc->getRefPartR()), 0.0);
        }
    }

    TEST_F(BunchReferenceTest, EmptyPlanesLeaveTheStepUnchanged) {
        const track_reference::State start{Vector({0.01, -0.02, 0.3}), Vector({0.02, 0.01, 0.4})};
        const auto field = [](const Vector&, const Vector&, double, Vector& electric,
                              Vector& magnetic) {
            electric(0) = 1e7;
            magnetic(1) = 0.8;
            return false;
        };
        const auto nothing = [](const track_reference::Segment&, track_reference::State&) {};
        for (const std::string name : {"BORIS", "RK4"}) {
            SCOPED_TRACE(name);
            const auto integrator = scheme(name);
            expectSame(
                    integrator->advanceReference(
                            start, 1e-10, 2e-9, 9.382720813e8, 1, field, nothing),
                    integrator->advanceReference(start, 1e-10, 2e-9, 9.382720813e8, 1, field));
        }
    }

    TEST_F(BunchReferenceTest, Rk4ReferencePlanesSeeTheWholeStep) {
        const track_reference::State start{Vector({0.01, -0.02, 0.3}), Vector({0.02, 0.01, 0.4})};
        const double dt = 1e-10, time = 2e-9;
        const auto field = [](const Vector&, const Vector&, double, Vector& electric,
                              Vector& magnetic) {
            electric(0) = 1e7;
            magnetic(1) = 0.8;
            return false;
        };
        std::vector<PlaneElement::Call> calls;
        const auto end = scheme("RK4")->advanceReference(
                start, dt, time, 9.382720813e8, 1, field,
                [&](const track_reference::Segment& segment, track_reference::State& to) {
                    calls.push_back(
                            {segment.start, to, segment.startTime, segment.endTime, false, 0.0, 0.0,
                             segment.electricField, segment.magneticField, segment.momentumAt});
                });
        ASSERT_EQ(calls.size(), 1u);
        expectSame(calls[0].start, start);
        expectSame(calls[0].end, end);
        EXPECT_EQ(calls[0].startTime, time - dt);
        EXPECT_EQ(calls[0].endTime, time);
        expectNear(calls[0].electricField, Vector(0.0), 0.0);
        expectNear(calls[0].magneticField, Vector(0.0), 0.0);
        EXPECT_EQ(calls[0].momentumAt, 1.0);
    }

    TEST_F(BunchReferenceTest, BeamlinePlanesReachTheElementInItsOwnFrame) {
        // Turned by 0.3 rad about y, then misaligned.
        auto element = std::make_shared<PlaneElement>(CoordinateSystemTrafo(
                Vector({0.1, 0.0, 0.5}), Quaternion(std::cos(0.15), 0.0, std::sin(0.15), 0.0)));
        element->setMisalignment(CoordinateSystemTrafo(Vector({3e-3, -1e-3, 0.01}), Quaternion()));
        placeInBeamline({element});
        const CoordinateSystemTrafo toElement = OpalBeamline::getCSTrafoLab2Element(element);

        // A segment from 2 cm before the plane of the element to 2 cm after it.
        const Vector momentum = toElement.rotateFrom(Vector({0.01, 0.0, 0.2}));
        const track_reference::State start{
                toElement.transformFrom(Vector({1e-3, 2e-3, -0.02})), momentum};
        const track_reference::State end{
                toElement.transformFrom(Vector({1.5e-3, 2e-3, 0.02})), momentum};
        track_reference::State changed = end;
        EXPECT_FALSE(
                beamline_m.applyPlanesOnHost(proton_m, segment(start, 1e-9, 2e-9), changed, true));
        ASSERT_EQ(element->calls.size(), 1u);
        const PlaneElement::Call& call = element->calls[0];
        expectSame(
                call.start, {toElement.transformTo(start.position), toElement.rotateTo(momentum)});
        expectSame(call.end, {toElement.transformTo(end.position), toElement.rotateTo(momentum)});
        EXPECT_EQ(call.startTime, 1e-9);
        EXPECT_EQ(call.endTime, 2e-9);
        EXPECT_TRUE(call.record);
        expectSame(changed, end);

        // A change in the element's frame comes back in the lab.
        element->kick = 0.01;
        EXPECT_TRUE(
                beamline_m.applyPlanesOnHost(proton_m, segment(start, 1e-9, 2e-9), changed, false));
        expectNear(changed.position, end.position, 1e-15);
        expectNear(
                changed.momentum - end.momentum, toElement.rotateFrom(Vector({0.01, 0.0, 0.0})),
                1e-15);
    }

    // Proves that the fields of a reference step reach the element turned into its frame, with
    // the times and momentumAt as they are.
    TEST_F(BunchReferenceTest, BeamlinePlanesTurnTheFieldsIntoTheElementFrame) {
        // Turned by 0.3 rad about y, then misaligned.
        auto element = std::make_shared<PlaneElement>(CoordinateSystemTrafo(
                Vector({0.1, 0.0, 0.5}), Quaternion(std::cos(0.15), 0.0, std::sin(0.15), 0.0)));
        element->setMisalignment(CoordinateSystemTrafo(Vector({3e-3, -1e-3, 0.01}), Quaternion()));
        placeInBeamline({element});
        const CoordinateSystemTrafo toElement = OpalBeamline::getCSTrafoLab2Element(element);

        const Vector momentum          = toElement.rotateFrom(Vector({0.01, 0.0, 0.2}));
        track_reference::Segment given = segment(
                {toElement.transformFrom(Vector({1e-3, 2e-3, -0.02})), momentum}, 1e-9, 2e-9);
        given.electricField = Vector({1e6, -2e5, 3e5});
        given.magneticField = Vector({0.1, 0.2, -0.3});
        given.momentumAt    = 1.0;
        track_reference::State end{toElement.transformFrom(Vector({1.5e-3, 2e-3, 0.02})), momentum};
        beamline_m.applyPlanesOnHost(proton_m, given, end, true);

        ASSERT_EQ(element->calls.size(), 1u);
        const PlaneElement::Call& call = element->calls[0];
        const Vector localE            = toElement.rotateTo(given.electricField);
        const Vector localB            = toElement.rotateTo(given.magneticField);
        expectNear(call.electricField, localE, 0.0);
        expectNear(call.magneticField, localB, 0.0);
        // The turn about y mixes x and z.
        EXPECT_GT(std::abs(localE(0) - given.electricField(0)), 1e4);
        EXPECT_GT(std::abs(localB(2) - given.magneticField(2)), 1e-3);
        EXPECT_EQ(call.startTime, 1e-9);
        EXPECT_EQ(call.endTime, 2e-9);
        EXPECT_EQ(call.momentumAt, 1.0);
    }

    TEST_F(BunchReferenceTest, LongStepStillFindsThePlaneElement) {
        auto element = std::make_shared<PlaneElement>(
                CoordinateSystemTrafo(Vector({0.0, 0.0, 0.5}), Quaternion()));
        element->getGeometry().setElementLength(0.01);
        placeInBeamline({element});

        // 1 m of path past an element of 1 cm: neither end nor the middle is in its box.
        const track_reference::State start{Vector({0.0, 0.0, 0.2}), Vector({0.0, 0.0, 1.0})};
        track_reference::State end{Vector({0.0, 0.0, 1.2}), Vector({0.0, 0.0, 1.0})};
        for (const double z : {0.2, 0.7, 1.2})
            EXPECT_TRUE(beamline_m.getElementMapping().elementsAt(Vector({0.0, 0.0, z})).empty());
        beamline_m.applyPlanesOnHost(proton_m, segment(start, 0.0, 4e-9), end, true);
        EXPECT_EQ(element->calls.size(), 1u);
    }

    // Listed as (A, B) with B passed first: B is called first; A then starts on the straight
    // line back from the end B changed, or at the given start if B changed nothing.
    TEST_F(BunchReferenceTest, PlanesOnHostAreCalledInTheOrderTheyArePassed) {
        auto a = std::make_shared<PlaneElement>(
                CoordinateSystemTrafo(Vector({0.0, 0.0, 0.6}), Quaternion()), "A");
        auto b = std::make_shared<PlaneElement>(
                CoordinateSystemTrafo(Vector({0.0, 0.0, 0.3}), Quaternion()), "B");
        std::vector<std::string> order;
        a->order = &order;
        b->order = &order;
        placeInBeamline({a, b});
        const CoordinateSystemTrafo toA = OpalBeamline::getCSTrafoLab2Element(a);
        const CoordinateSystemTrafo toB = OpalBeamline::getCSTrafoLab2Element(b);

        // 0.8 m at beta gamma = 1.
        const track_reference::State start{Vector({0.0, 0.0, 0.1}), Vector({0.0, 0.0, 1.0})};
        const track_reference::State end{Vector({0.0, 0.0, 0.9}), Vector({0.0, 0.0, 1.0})};
        const double startTime = 1e-9, endTime = startTime + 0.8 * std::sqrt(2.0) / Physics::c;
        const std::vector<std::string> passed{"B", "A"};

        track_reference::State changed = end;
        EXPECT_FALSE(beamline_m.applyPlanesOnHost(
                proton_m, segment(start, startTime, endTime), changed, true));
        EXPECT_EQ(order, passed);
        ASSERT_EQ(a->calls.size(), 1u);
        expectSame(
                a->calls[0].start, {toA.transformTo(start.position), toA.rotateTo(start.momentum)});

        b->kick  = 0.1;
        b->shift = 0.01;
        order.clear();
        a->calls.clear();
        b->calls.clear();
        changed = end;
        EXPECT_TRUE(beamline_m.applyPlanesOnHost(
                proton_m, segment(start, startTime, endTime), changed, true));
        EXPECT_EQ(order, passed);
        expectNear(changed.position, Vector({0.01, 0.0, 0.9}), 1e-15);
        expectNear(changed.momentum, Vector({0.1, 0.0, 1.0}), 1e-15);
        ASSERT_EQ(b->calls.size(), 1u);
        expectSame(
                b->calls[0].start, {toB.transformTo(start.position), toB.rotateTo(start.momentum)});
        const double gamma = std::sqrt(1.0 + dot(changed.momentum, changed.momentum));
        const Vector back =
                changed.position - Physics::c * (endTime - startTime) / gamma * changed.momentum;
        ASSERT_EQ(a->calls.size(), 1u);
        expectNear(a->calls[0].start.position, toA.transformTo(back), 1e-15);
        expectNear(a->calls[0].start.momentum, toA.rotateTo(changed.momentum), 0.0);
        expectNear(a->calls[0].end.position, toA.transformTo(changed.position), 0.0);
    }

    // A reference step hands its own particle (mass and charge) to the elements with planes.
    TEST_F(BunchReferenceTest, PlanesGetTheParticleOfTheReferenceStep) {
        auto element = std::make_shared<PlaneElement>(
                CoordinateSystemTrafo(Vector({0.0, 0.0, 0.5}), Quaternion()));
        element->getGeometry().setElementLength(0.01);
        placeInBeamline({element});
        const PartData muon(-1.0, 1.056583755e8, 1e8);
        for (const auto& pc : bunch_m->getParticleContainers()) {
            pc->setReference(muon);
            pc->setRefPartR(Vector({0.0, 0.0, 0.2}));
            pc->setRefPartP(Vector({0.0, 0.0, 1.0}));
        }
        const double dt  = 1.0 / (Physics::c * std::sqrt(0.5));  // 1 m at beta gamma = 1
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0);
        bunch_m->setTimeStep(dt);
        bunch_m->setT(dt);
        references.advance();

        ASSERT_FALSE(element->calls.empty());
        for (const PlaneElement::Call& call : element->calls) {
            EXPECT_EQ(call.mass, muon.getM());
            EXPECT_EQ(call.charge, muon.getQ());
        }
    }

    // A step of about 2.1 cm, twice the 1 cm of a MONITOR, passes the element length check.
    TEST_F(BunchReferenceTest, PassLengthCheckAcceptsAMonitorShorterThanAStep) {
        const double dt       = 1.0e-10;
        const double halfStep = 0.5 * Physics::c * dt / std::sqrt(2.0);  // beta gamma = 1
        placeInBeamline({makeMonitor(
                CoordinateSystemTrafo(Vector({0.0, 0.0, halfStep - 0.002}), Quaternion()))});
        // The first step selects the monitor.
        ASSERT_FALSE(beamline_m.getElements(Vector({0.0, 0.0, halfStep})).empty());
        startAtOrigin(Vector({0.0, 0.0, 1.0}));
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0);

        EXPECT_NO_THROW(references.referencePass(schedule(dt, 0.2, 10), dt));
    }

    TEST_F(BunchReferenceTest, LineWithoutPlaneElementsIsNotSearched) {
        // No element grid: a search would throw.
        auto element    = std::make_shared<PlaneElement>(CoordinateSystemTrafo());
        element->planes = false;
        beamline_m.addElement(element, *bunch_m);
        const track_reference::State start{Vector(0.0), Vector({0.0, 0.0, 1.0})};
        const track_reference::State end{Vector({0.0, 0.0, 0.1}), Vector({0.0, 0.0, 1.0})};
        track_reference::State changed = end;
        EXPECT_FALSE(
                beamline_m.applyPlanesOnHost(proton_m, segment(start, 0.0, 1e-9), changed, true));
        EXPECT_TRUE(element->calls.empty());
        expectSame(changed, end);

        element->planes = true;
        EXPECT_THROW(
                beamline_m.applyPlanesOnHost(proton_m, segment(start, 0.0, 1e-9), changed, true),
                LogicalError);
    }

    TEST_F(BunchReferenceTest, StartSearchPassAndTrialsRecordNothing) {
        // The planes of the element and of a MONITOR pass through the start of the circular
        // orbits.
        auto element = std::make_shared<PlaneElement>(CoordinateSystemTrafo());
        auto monitor = makeMonitor(CoordinateSystemTrafo());
        const double dt =
                startCircularOrbits({std::make_shared<UniformMagneticField>(1.0), element, monitor})
                / 500;
        const std::vector<Vector>& referenceRows = monitor->lossDs_m->RefPartR_m;
        const auto pc                            = bunch_m->getParticleContainer(0);
        const auto boris                         = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, true);
        references.setLaunchPlanes();

        // The reference pass goes once around.
        references.referencePass(schedule(dt, 1.0e6, 2000), dt);
        EXPECT_EQ(takeRecordFlags(*element), std::set<bool>{false});
        EXPECT_TRUE(referenceRows.empty());

        // One turn of the steps of ParallelTracker: stepToLaunchPlane(), then advance(). The
        // monitor records the reference once, when the last step lands on its plane.
        std::set<bool> trials, steps;
        bunch_m->setT(0.0);
        for (unsigned step = 0; pc->getTurns() < 1 && step < 1500; ++step) {
            const size_t rows = referenceRows.size();
            bunch_m->setTimeStep(references.stepToLaunchPlane(dt, 1));
            trials.merge(takeRecordFlags(*element));
            EXPECT_EQ(referenceRows.size(), rows);
            bunch_m->incrementT();
            references.advance();
            steps.merge(takeRecordFlags(*element));
        }
        EXPECT_EQ(pc->getTurns(), 1u);
        EXPECT_EQ(trials, std::set<bool>{false});
        EXPECT_EQ(steps, std::set<bool>{true});
        EXPECT_EQ(referenceRows.size(), 1u);

        // The start search from the plane on.
        EXPECT_TRUE(references.findStartPositions(
                pc->get_sPos() + 1.0, schedule(dt, 1.0e6, 2000), [&](double step) {
                    bunch_m->setdT(step);
                }));
        EXPECT_EQ(takeRecordFlags(*element), std::set<bool>{false});
        EXPECT_EQ(referenceRows.size(), 1u);
    }

    // The circular orbits of startCircularOrbits() and a MONITOR on them 1 rad after the start,
    // facing along the orbit. The three particles of the first beam ride on the orbit 0, 0.01
    // and 0.02 rad behind the reference. In three turns of the steps of ParallelTracker the
    // reference and each particle pass the monitor three times: at 1 rad, 1 + 2 pi and 1 + 4 pi.
    // The launch planes go through the start, so the rows of each particle carry the turns 0, 1
    // and 2. Proves that the monitor's H5 file then has three steps, one per turn, each with the
    // rows of that turn and the reference row.
    TEST_F(BunchReferenceTest, CircularOrbitPassesTheMonitorOncePerTurn) {
        const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
        const double radius       = reference.getP() / (Physics::c * reference.getQ());  // B = 1 T
        const double betaGamma    = reference.getP() / reference.getM();
        // The point at the angle a along the orbit and the direction there.
        const auto onOrbit = [&](const double a) {
            return std::array<Vector, 2>{
                    Vector({radius * (std::cos(a) - 1.0), 0.0, radius * std::sin(a)}),
                    Vector({-std::sin(a), 0.0, std::cos(a)})};
        };
        const auto [point, direction] = onOrbit(1.0);
        auto monitor                  = makeMonitor(
                CoordinateSystemTrafo(point, getQuaternion(direction, Vector({0.0, 0.0, 1.0}))));
        const unsigned stepsPerTurn = 500;
        const double dt =
                startCircularOrbits({std::make_shared<UniformMagneticField>(1.0), monitor})
                / stepsPerTurn;
        opalx::test::TemporaryDirectory directory("opalx-bunch-reference-monitor");
        const std::string fileName = (directory.path() / "M.h5").string();
        monitor->setOutputFN(fileName);
        for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
            SCOPED_TRACE(name);
            SetUp();  // a fresh bunch
            monitor->initialise(bunch_m.get());
            monitor->numPassages_m = 0;
            for (const auto& container : bunch_m->getParticleContainers()) {
                container->setRefPartR(Vector(0.0));
                container->setRefPartP(Vector({0.0, 0.0, betaGamma}));
            }
            auto pc = bunch_m->getParticleContainer(0);
            auto R  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
            auto P  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->P.getView());
            for (size_t i = 0; i < pc->getLocalNum(); ++i) {
                const auto [r, d] = onOrbit(-0.01 * i);
                R(i)              = r;
                P(i)              = betaGamma * d;
            }
            Kokkos::deep_copy(pc->R.getView(), R);
            Kokkos::deep_copy(pc->P.getView(), P);
            const auto integrator = scheme(name);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
            references.setLaunchPlanes();

            // The steps of ParallelTracker: advanceParticles(), advanceReference().
            bunch_m->setT(0.0);
            bunch_m->setTimeStep(dt);
            for (unsigned step = 0; step < 3 * stepsPerTurn; ++step) {
                integrator->advance();
                bunch_m->setTimeStep(dt);
                bunch_m->incrementT();
                references.advance();
            }

            EXPECT_EQ(monitor->lossDs_m->RefPartR_m.size(), 3u);
            EXPECT_EQ(monitor->numPassages_m, 3u);
            const LossDataSink& sink = *monitor->lossDs_m;
            std::map<int64_t, std::vector<h5_int64_t>> turns;
            for (size_t i = 0; i < sink.particles_m.size(); ++i)
                turns[sink.particles_m[i].getId()].push_back(sink.turns_m[i]);
            EXPECT_EQ(turns.size(), pc->getLocalNum());
            std::vector<h5_int64_t> allIds;
            for (const auto& [id, rowTurns] : turns) {
                EXPECT_EQ(rowTurns, (std::vector<h5_int64_t>{0, 1, 2})) << id;
                allIds.push_back(id);
            }

            monitor->goOffline();
            const std::vector<MonitorStep> steps = readMonitorSteps(fileName);
            ASSERT_EQ(steps.size(), 3u);
            for (size_t turn = 0; turn < steps.size(); ++turn) {
                SCOPED_TRACE(turn);
                EXPECT_EQ(steps[turn].ids, allIds);
                EXPECT_EQ(
                        steps[turn].turns,
                        std::vector<h5_int64_t>(allIds.size(), static_cast<h5_int64_t>(turn)));
                EXPECT_TRUE(steps[turn].hasReference);
            }
        }
    }

    // Proves that a monitor with a range on a ring records, in each turn 0, 1 and 2, exactly the
    // particles that pass inside the range, and writes one H5 step per turn, also when the
    // reference never passes inside the range. The particles circle 2 cm inside, on and 2 cm
    // outside the reference orbit, around its centre, 0, 0.01 and 0.02 rad behind the reference.
    // Two monitors sit where the one of CircularOrbitPassesTheMonitorOncePerTurn does, with x
    // pointing away from the centre. With the range -1 cm <= x <= 3 cm the first records the
    // reference and the last two particles. With 1 cm <= x <= 3 cm the second records only the
    // last particle and never the reference, so its steps have no reference attributes.
    TEST_F(BunchReferenceTest, CircularOrbitPassesAMonitorWithARangeOncePerTurn) {
        const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
        const double radius       = reference.getP() / (Physics::c * reference.getQ());  // B = 1 T
        const double betaGamma    = reference.getP() / reference.getM();
        const std::vector<double> offsets = {-0.02, 0.0, 0.02};
        // The point at the angle a on the orbit of radius @p r around the reference's centre,
        // and the direction there.
        const auto onOrbit = [&](const double r, const double a) {
            return std::array<Vector, 2>{
                    Vector({r * std::cos(a) - radius, 0.0, r * std::sin(a)}),
                    Vector({-std::sin(a), 0.0, std::cos(a)})};
        };
        const auto [point, direction] = onOrbit(radius, 1.0);
        const CoordinateSystemTrafo placement(
                point, getQuaternion(direction, Vector({0.0, 0.0, 1.0})));
        const std::array<double, 2> rangeMin                   = {-0.01, 0.01};
        const std::array<std::shared_ptr<Monitor>, 2> monitors = {
                makeMonitor(placement), makeMonitor(placement)};
        for (size_t k = 0; k < monitors.size(); ++k)
            monitors[k]->setRange(rangeMin[k], 0.03);
        const unsigned stepsPerTurn = 500;
        const double dt =
                startCircularOrbits(
                        {std::make_shared<UniformMagneticField>(1.0), monitors[0], monitors[1]})
                / stepsPerTurn;
        opalx::test::TemporaryDirectory directory("opalx-bunch-reference-range");
        std::array<std::string, 2> fileNames;
        for (size_t k = 0; k < monitors.size(); ++k) {
            fileNames[k] = (directory.path() / ("M" + std::to_string(k) + ".h5")).string();
            monitors[k]->setOutputFN(fileNames[k]);
        }
        for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
            SCOPED_TRACE(name);
            SetUp();  // a fresh bunch
            for (const auto& monitor : monitors) {
                monitor->initialise(bunch_m.get());
                monitor->numPassages_m = 0;
            }
            for (const auto& container : bunch_m->getParticleContainers()) {
                container->setRefPartR(Vector(0.0));
                container->setRefPartP(Vector({0.0, 0.0, betaGamma}));
            }
            auto pc = bunch_m->getParticleContainer(0);
            auto R  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
            auto P  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->P.getView());
            auto ID = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->ID.getView());
            std::map<int64_t, double> offsetOf;
            for (size_t i = 0; i < pc->getLocalNum(); ++i) {
                const double r                        = radius + offsets[i];
                const auto [x, d]                     = onOrbit(r, -0.01 * i);
                R(i)                                  = x;
                P(i)                                  = betaGamma * r / radius * d;
                offsetOf[static_cast<int64_t>(ID(i))] = offsets[i];
            }
            Kokkos::deep_copy(pc->R.getView(), R);
            Kokkos::deep_copy(pc->P.getView(), P);
            const auto integrator = scheme(name);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
            references.setLaunchPlanes();

            // The steps of ParallelTracker: advanceParticles(), advanceReference().
            bunch_m->setT(0.0);
            bunch_m->setTimeStep(dt);
            for (unsigned step = 0; step < 3 * stepsPerTurn; ++step) {
                integrator->advance();
                bunch_m->setTimeStep(dt);
                bunch_m->incrementT();
                references.advance();
            }

            for (size_t k = 0; k < monitors.size(); ++k) {
                SCOPED_TRACE(rangeMin[k]);
                const bool referenceInside = rangeMin[k] <= 0.0;
                EXPECT_EQ(monitors[k]->numPassages_m, referenceInside ? 3u : 0u);
                std::map<int64_t, std::vector<h5_int64_t>> expected, turns;
                std::vector<h5_int64_t> expectedIds;
                for (const auto& [id, offset] : offsetOf) {
                    if (offset < rangeMin[k]) continue;
                    expected[id] = {0, 1, 2};
                    expectedIds.push_back(id);
                }
                const LossDataSink& sink = *monitors[k]->lossDs_m;
                for (size_t i = 0; i < sink.particles_m.size(); ++i) {
                    const OpalParticle& row = sink.particles_m[i];
                    turns[row.getId()].push_back(sink.turns_m[i]);
                    EXPECT_NEAR(row.getX(), offsetOf[row.getId()], 1e-4);
                }
                EXPECT_EQ(turns, expected);

                monitors[k]->goOffline();
                const std::vector<MonitorStep> steps = readMonitorSteps(fileNames[k]);
                ASSERT_EQ(steps.size(), 3u);
                for (size_t turn = 0; turn < steps.size(); ++turn) {
                    SCOPED_TRACE(turn);
                    EXPECT_EQ(steps[turn].ids, expectedIds);
                    EXPECT_EQ(
                            steps[turn].turns,
                            std::vector<h5_int64_t>(
                                    expectedIds.size(), static_cast<h5_int64_t>(turn)));
                    EXPECT_EQ(steps[turn].hasReference, referenceInside);
                }
            }
        }
    }

    // One step of 1 m in a line without field past a MONITOR of 1 cm at z = 0.5 m: neither end
    // of the step nor its middle is near the monitor, yet the reference row is there. The first
    // half push, from z = 0.2 m to 0.7 m, passes the plane at 0.6 of its length.
    TEST_F(BunchReferenceTest, LongStepStillRecordsTheReference) {
        auto monitor = makeMonitor(CoordinateSystemTrafo(Vector({0.0, 0.0, 0.5}), Quaternion()));
        placeInBeamline({monitor});
        auto pc = bunch_m->getParticleContainer(0);
        pc->setRefPartR(Vector({0.0, 0.0, 0.2}));
        pc->setRefPartP(Vector({0.0, 0.0, 1.0}));
        pc->set_sPos(0.2);
        const double dt  = 1.0 / (Physics::c * std::sqrt(0.5));  // beta = 1 / sqrt(2)
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0);
        bunch_m->setTimeStep(dt);
        bunch_m->setT(dt);
        references.advance();

        const LossDataSink& sink = *monitor->lossDs_m;
        ASSERT_EQ(sink.RefPartR_m.size(), 1u);
        expectNear(sink.RefPartR_m[0], Vector({0.0, 0.0, 0.5}), 1e-15);
        expectNear(sink.RefPartP_m[0], Vector({0.0, 0.0, 1.0}), 0.0);
        EXPECT_NEAR(sink.refTime_m[0], 0.3 * dt, 1e-15 * dt);
        EXPECT_NEAR(sink.spos_m[0], 0.5, 1e-15);
        EXPECT_EQ(monitor->numPassages_m, 1u);
    }

    TEST_F(BunchReferenceTest, TrialStepRepeatsTheCommittedStepWithPlanes) {
        // As LastStepOfTheTurnsEndsOnTheLaunchPlane, for one turn, with an element at the start
        // that changes the momentum on each segment through its plane.
        auto element  = std::make_shared<PlaneElement>(CoordinateSystemTrafo());
        element->kick = 1e-4;
        const double dt =
                startCircularOrbits({std::make_shared<UniformMagneticField>(1.0), element}) / 500;
        for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
            SCOPED_TRACE(name);
            SetUp();  // a fresh bunch, so the turn counts start at 0
            auto pc = bunch_m->getParticleContainer(0);
            const Vector p0({0.0, 0.0, pc->getReference()->getP() / pc->getReference()->getM()});
            for (const auto& container : bunch_m->getParticleContainers()) {
                container->setRefPartR(Vector(0.0));
                container->setRefPartP(p0);
            }
            const track_reference::LaunchPlane plane(Vector(0.0), p0);
            const auto integrator = scheme(name);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
            references.setLaunchPlanes();

            bunch_m->setT(0.0);
            unsigned shortened = 0, compared = 0;
            for (unsigned step = 0; pc->getTurns() < 1 && step < 1500; ++step) {
                element->calls.clear();
                const double h                               = references.stepToLaunchPlane(dt, 1);
                const std::vector<PlaneElement::Call> trials = element->calls;
                element->calls.clear();
                bunch_m->setTimeStep(h);
                bunch_m->incrementT();
                references.advance();
                if (h != dt) ++shortened;
                if (trials.empty()) continue;

                // The element sees the last trial again in the committed step.
                const std::vector<PlaneElement::Call>& committed = element->calls;
                ASSERT_FALSE(committed.empty());
                ASSERT_GE(trials.size(), committed.size());
                for (size_t i = 0; i < committed.size(); ++i) {
                    const PlaneElement::Call& trial = trials[trials.size() - committed.size() + i];
                    expectSame(trial.start, committed[i].start);
                    expectSame(trial.end, committed[i].end);
                    EXPECT_EQ(trial.startTime, committed[i].startTime);
                    EXPECT_EQ(trial.endTime, committed[i].endTime);
                }
                ++compared;
            }
            EXPECT_EQ(pc->getTurns(), 1u);
            EXPECT_EQ(shortened, 1u);
            EXPECT_GE(compared, 1u);
            // The element turned the momentum, and the last step still ends on the plane.
            EXPECT_GT(pc->getRefPartP()(0), 0.5 * element->kick);
            const double ahead = plane.distance(pc->getRefPartR());
            EXPECT_GE(ahead, 0.0);
            EXPECT_LE(ahead, 1e-12);
        }
    }

    // A SINGLEGAP at z = 5 cm adds 1 MeV. A step that ends before the gap is not shortened. The
    // step that passes it is shortened so that the reference ends past the gap by less than
    // 1e-12 m, with the energy after the gap; the trial steps record nothing.
    TEST_F(BunchReferenceTest, StepToKineticEnergyEndsJustBehindAGap) {
        opalx::test::TemporaryDirectory directory("opalx-bunch-reference-gap");
        const std::string profile = (directory.path() / "flat.dat").string();
        std::ofstream(profile) << "2\n0 1 0\n1 1 0\n";
        const double z = 0.05;
        const CoordinateSystemTrafo placement(Vector({0.0, 0.0, z}), Quaternion());
        auto gap = std::make_shared<SingleGap>("G");
        gap->setProfileFile(profile);
        gap->setVoltage(1e6);
        gap->setAngularFrequency(1.0);  // cos(phi) = 1 to 1e-18 within the steps
        gap->setRange(-0.5, 0.5);
        gap->setCSTrafoGlobal2Local(placement);
        gap->fixPosition();
        auto element = std::make_shared<PlaneElement>(placement);
        element->getGeometry().setElementLength(0.01);
        placeInBeamline({gap, element});
        const double start  = startOnAxisAt(0.04);
        const double target = start + 0.5e6;
        const auto boris    = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0);
        const auto pc = bunch_m->getParticleContainer(0);
        bunch_m->setT(0.0);

        // About 3 mm, 1 cm before the gap.
        EXPECT_EQ(references.stepToKineticEnergy(1e-10, target), 1e-10);
        // About 3 cm, through the gap.
        const double dt = 1e-9;
        const double h  = references.stepToKineticEnergy(dt, target);
        EXPECT_LT(h, dt);
        EXPECT_EQ(takeRecordFlags(*element), std::set<bool>{false});
        expectNear(pc->getRefPartR(), Vector({0.0, 0.0, 0.04}), 0.0);

        stepBy(references, h);
        EXPECT_EQ(takeRecordFlags(*element), std::set<bool>{true});
        EXPECT_GE(pc->getRefPartR()(2) - z, 0.0);
        EXPECT_LT(pc->getRefPartR()(2) - z, 1e-12);
        EXPECT_GE(kineticEnergy(), target);
        EXPECT_NEAR(kineticEnergy(), start + 1e6, 1e-3);
    }

    // In a constant electric field the energy grows over the whole step: after the returned step
    // it is at or above EKINSTOP by no more than the field adds over 1e-12 m. An EKINSTOP the
    // reference has already reached throws.
    TEST_F(BunchReferenceTest, StepToKineticEnergyInAConstantField) {
        const double field = 1e7;  // V/m
        auto cavity        = std::make_shared<ConstantEFieldCavity>("E");
        cavity->getGeometry().setElementLength(1.0);
        cavity->setEz(field);
        cavity->setAperture(ApertureType::RECTANGULAR, {0.1, 0.1});
        cavity->setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector(0.0), Quaternion()));
        cavity->fixPosition();
        placeInBeamline({cavity});
        const double start  = startOnAxisAt(0.1);
        const double target = start + 1e4;  // a step of 1e-10 s adds about 32 keV
        const auto boris    = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0);
        bunch_m->setT(0.0);

        EXPECT_THROW((void)references.stepToKineticEnergy(1e-10, start), OpalException);
        const double h = references.stepToKineticEnergy(1e-10, target);
        EXPECT_LT(h, 1e-10);
        stepBy(references, h);
        EXPECT_GE(kineticEnergy(), target);
        EXPECT_LE(kineticEnergy() - target, field * 1e-12);
    }

    // Without EKINSTOP the step is not changed, and an EKINSTOP that is not reached keeps the
    // last step of the TURNS: as in ParallelTracker::changeDT(), the shorter step is taken.
    TEST_F(BunchReferenceTest, ShorterOfTheTurnsAndTheEkinStopStepIsTaken) {
        const double dt  = startCircularOrbits() / 500;
        const auto pc    = bunch_m->getParticleContainer(0);
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, true);
        references.setLaunchPlanes();
        const double unreached = kineticEnergy() + 1e3;
        bunch_m->setT(0.0);
        unsigned shortened = 0;
        for (unsigned step = 0; pc->getTurns() < 1 && step < 1500; ++step) {
            EXPECT_EQ(references.stepToKineticEnergy(dt, std::nullopt), dt);
            const double h =
                    references.stepToKineticEnergy(references.stepToLaunchPlane(dt, 1), unreached);
            EXPECT_EQ(h, references.stepToLaunchPlane(dt, 1));
            if (h != dt) ++shortened;
            stepBy(references, h);
        }
        EXPECT_EQ(pc->getTurns(), 1u);
        EXPECT_EQ(shortened, 1u);
    }

    TEST_F(BunchReferenceTest, OpenLineCountsNoTurns) {
        const double dt = startCircularOrbits() / 500;
        bunch_m->setTimeStep(dt);
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, false);
        references.setLaunchPlanes();
        for (unsigned step = 1; step <= 750; ++step) {
            bunch_m->setT(step * dt);
            references.advance();
        }
        // The reference is half a turn past its start, yet nothing is counted.
        EXPECT_GT(std::abs(bunch_m->getParticleContainer(0)->getRefPartR()(0)), 0.6);
        EXPECT_EQ(bunch_m->getParticleContainer(0)->getTurns(), 0u);
    }

    TEST_F(BunchReferenceTest, DecayDaughterContainerTakesTheTurnCountOfItsRoot) {
        const double dt = startCircularOrbits() / 500;
        bunch_m->setTimeStep(dt);
        // Container 2 follows container 0 from the start; container 1 only from the end.
        bunch_m->setPcRoot(2, 0);
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, true);
        references.setLaunchPlanes();
        for (unsigned step = 1; step <= 750; ++step) {
            bunch_m->setT(step * dt);
            references.advance();
        }
        const auto root = bunch_m->getParticleContainer(0);
        EXPECT_EQ(root->getTurns(), 1u);
        EXPECT_EQ(bunch_m->getParticleContainer(2)->getTurns(), 1u);
        EXPECT_EQ(bunch_m->getParticleContainer(1)->getTurns(), 0u);

        bunch_m->setPcRoot(1, 0);
        references.copyFollowers();
        EXPECT_EQ(bunch_m->getParticleContainer(1)->getTurns(), 1u);
    }

    // The reference pass logs "path length <start> m to <end> m in <steps> steps", and on a closed
    // line "returned to its launch plane after <path length> m and <time> s, <distance> m from the
    // launch point, at <angle> rad".

    TEST_F(BunchReferenceTest, PassLengthCheckUsesTheFieldExtent) {
        auto component = std::make_shared<FieldSupportOnlyComponent>("TW_LIKE", 0.1);
        component->setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector(0.0), Quaternion()));
        component->fixPosition();
        placeInBeamline({component});
        startAtOrigin(Vector({0.0, 0.0, 1.0}));
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0);

        // About 0.2 mm per step at beta gamma = 1: ten steps fit into the 0.1 m field extent.
        EXPECT_NO_THROW(references.referencePass(schedule(1.0e-12, 0.2, 1000), 1.0e-12));

        // About 2.1 cm per step: ten steps do not fit.
        EXPECT_THROW(references.referencePass(schedule(1.0e-10, 0.2, 10), 1.0e-10), OpalException);
    }

    TEST_F(BunchReferenceTest, PassStopsWhenAParallelBranchWouldDeleteTheReference) {
        startAtOrigin(Vector({0.0, 0.0, 1.0}));
        const auto boris    = scheme("BORIS");
        const auto passWith = [&](const double branchReach) {
            OpalBeamline beamline;
            beamline.addElement(makeQuadrupole("Q_HERE", 0.0, 0.5), *bunch_m);
            auto branch = makeQuadrupole("Q_BRANCH", 0.3, 0.5);
            branch->setAperture(ApertureType::RECTANGULAR, {0.05, 0.05});
            if (branchReach > 0.0) branch->setReach(branchReach);
            beamline.addElement(branch, *bunch_m);
            beamline.placeElements();
            beamline.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
            BunchReference references(*bunch_m, beamline, *boris, {}, 0);
            references.referencePass(schedule(1.0e-11, 0.7, 512), 1.0e-11);
        };

        EXPECT_THROW(passWith(0.0), OpalException);
        EXPECT_NO_THROW(passWith(0.2));
    }

    TEST_F(BunchReferenceTest, PassEndsWhenTheReferenceLeavesTheLattice) {
        placeInBeamline({makeQuadrupole("Q", 0.0, 0.5)});
        startAtOrigin(Vector({0.0, 0.0, 1.0}));
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0);

        // Without ZSTOP and with a large step budget the pass still ends just after the element.
        const std::string log = logOf([&] {
            references.referencePass(schedule(1.0e-11, 1.0e6, 1000000), 1.0e-11);
        });
        const double end      = numberAfter(log, " m to ");
        EXPECT_GT(end, 0.5);
        EXPECT_LT(end, 0.52);
    }

    TEST_F(BunchReferenceTest, ClosedLinePassEndsWhereTheReferenceReturns) {
        // 500 steps per turn on a circle of about 0.33 m radius.
        const double period        = startCircularOrbits();
        const double dt            = period / 500;
        const auto pc              = bunch_m->getParticleContainer(0);
        const double beta          = pc->getReference()->getBeta();
        const double stepLength    = beta * Physics::c * dt;
        const double circumference = beta * Physics::c * period;
        const auto boris           = scheme("BORIS");
        const auto passLog         = [&](bool closedLine) {
            BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, closedLine);
            references.setLaunchPlanes();
            return logOf([&] {
                references.referencePass(schedule(dt, 1.0e6, 2000), dt);
            });
        };

        // On a closed line the pass ends at the first step on or past the launch plane.
        const std::string turn = passLog(true);
        const double crossing  = numberAfter(turn, "launch plane after ");
        EXPECT_NEAR(crossing, circumference, stepLength);
        EXPECT_GE(numberAfter(turn, " m to "), crossing);
        EXPECT_LT(numberAfter(turn, " m to "), crossing + stepLength);
        EXPECT_LT(numberAfter(turn, " s, "), 1e-6);
        EXPECT_LT(std::abs(numberAfter(turn, " point, at ")), 1e-9);

        // On an open line the pass uses the whole step budget.
        const std::string budget = passLog(false);
        EXPECT_EQ(numberAfter(budget, " m in "), 2000);
        EXPECT_NEAR(numberAfter(budget, " m to "), 2000 * stepLength, 1e-9);

        // Starting at path length 5 m with the particles 5 cm behind, the pass first steps back
        // 5 cm behind the plane; it then passes the launch point and ends at the return.
        pc->set_sPos(5.0);
        moveParticlesTo(-0.05);
        const std::string tail     = passLog(true);
        const double crossingAfter = numberAfter(tail, "launch plane after ");
        EXPECT_NEAR(numberAfter(tail, "path length "), 5.0 - 0.05, stepLength);
        EXPECT_NEAR(crossingAfter, circumference, stepLength);
        EXPECT_GE(numberAfter(tail, " m to ") - 5.0, crossingAfter);
        EXPECT_LT(numberAfter(tail, " m to ") - 5.0, crossingAfter + stepLength);
    }

    TEST(BoundingBoxRay, HitsBoxOnlyAhead) {
        const BoundingBox box = BoundingBox::getBoundingBox({Vector(0.0), Vector(1.0)});
        const Vector before({-1.0, 0.5, 0.5});
        EXPECT_TRUE(box.isHitByRay(before, Vector({1.0, 0.0, 0.0})));
        EXPECT_FALSE(box.isHitByRay(before, Vector({-1.0, 0.0, 0.0})));
        EXPECT_FALSE(box.isHitByRay(before, Vector({0.0, 1.0, 0.0})));
        EXPECT_TRUE(box.isHitByRay(Vector(0.5), Vector({0.0, 0.0, -1.0})));
        EXPECT_FALSE(BoundingBox().isHitByRay(Vector(0.5), Vector({1.0, 0.0, 0.0})));
    }

    TEST_F(BunchReferenceTest, PassLeavesTheStoredReferenceAlone) {
        const double dt = startCircularOrbits() / 500;
        const auto pc   = bunch_m->getParticleContainer(0);
        pc->set_sPos(5.0);
        moveParticlesTo(-0.05);
        const Vector r = pc->getRefPartR(), p = pc->getRefPartP();
        const double t                      = bunch_m->getT();
        const unsigned long long turnsStart = pc->getTurns();
        const auto boris                    = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, true);
        references.setLaunchPlanes();

        // The pass steps back over the tail and once around the ring.
        references.referencePass(schedule(dt, 1.0e6, 2000), dt);
        expectNear(pc->getRefPartR(), r, 0.0);
        expectNear(pc->getRefPartP(), p, 0.0);
        EXPECT_EQ(pc->get_sPos(), 5.0);
        EXPECT_EQ(pc->getTurns(), turnsStart);
        EXPECT_EQ(bunch_m->getT(), t);
        EXPECT_FALSE(references.hitElement());
    }

    TEST_F(BunchReferenceTest, ClosedLinePassEndsAtTheReturnForEachScheme) {
        const double period        = startCircularOrbits();
        const double dt            = period / 500;
        const double beta          = bunch_m->getParticleContainer(0)->getReference()->getBeta();
        const double stepLength    = beta * Physics::c * dt;
        const double circumference = beta * Physics::c * period;
        // Twelve steps back over 5 cm of bunch tail, then once around the ring.
        bunch_m->getParticleContainer(0)->set_sPos(5.0);
        moveParticlesTo(-0.05);
        for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
            SCOPED_TRACE(name);
            const auto integrator = scheme(name);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
            references.setLaunchPlanes();
            const std::string log = logOf([&] {
                references.referencePass(schedule(dt, 1.0e6, 2000), dt);
            });
            EXPECT_NEAR(numberAfter(log, "path length "), 5.0 - 12 * stepLength, 1e-9);
            EXPECT_EQ(log.find("did not return"), std::string::npos);
            EXPECT_NEAR(numberAfter(log, "launch plane after "), circumference, 1e-4);
            EXPECT_NEAR(numberAfter(log, " m in "), 12 + 501, 1);
        }
    }

    // Eight sectors of a map of 1 T, all centred on the orbit centre and sector k turned by
    // THETA = -k*pi/4, act like one uniform field: no gap, no double field, right sign and
    // rotation. The reference starts on the seam of the first and the last sector.
    TEST_F(BunchReferenceTest, EightSectorsOfAConstantMapActLikeAUniformField) {
        // Radii 0.2 m to 0.5 m in steps of 1 cm, 45 deg in steps of 5 deg, F = 10 kG.
        opalx::test::TemporaryDirectory directory("opalx-bunch-reference-sectors");
        const std::string file = (directory.path() / "constant.dat").string();
        opalx::test::writePSISectorMap(file, 31, 9, 200, 10, 0, 5, [](int, int) {
            return 10.0;
        });
        const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
        const double radius       = reference.getP() / (Physics::c * reference.getQ());  // B = 1 T
        const Vector centre({-radius, 0.0, 0.0});
        std::vector<std::shared_ptr<ElementBase>> sectors;
        for (int k = 0; k < 8; ++k) {
            auto sector = std::make_shared<CyclotronSector>("SECTOR" + std::to_string(k));
            sector->setFieldMapFN(file);
            const double theta = -k * Physics::pi / 4;
            const Quaternion rotation(std::cos(0.5 * theta), 0, std::sin(0.5 * theta), 0);
            sector->setCSTrafoGlobal2Local(CoordinateSystemTrafo(centre, rotation.conjugate()));
            sector->fixPosition();
            sectors.push_back(sector);
        }
        const double period         = startCircularOrbits(sectors);
        const unsigned stepsPerTurn = 500;
        const double dt             = period / stepsPerTurn;
        const double stepLength     = reference.getBeta() * Physics::c * dt;
        const auto boris            = scheme("BORIS");

        // As in ClosedLinePassEndsWhereTheReferenceReturns.
        BunchReference pass(*bunch_m, beamline_m, *boris, {}, 0, true);
        pass.setLaunchPlanes();
        const std::string log = logOf([&] {
            pass.referencePass(schedule(dt, 1.0e6, 2000), dt);
        });
        EXPECT_NEAR(numberAfter(log, "launch plane after "), Physics::two_pi * radius, stepLength)
                << log;
        EXPECT_LT(numberAfter(log, " s, "), 1e-6) << log;
        EXPECT_LT(std::abs(numberAfter(log, " point, at ")), 1e-9) << log;

        // Two turns, with the steps and the tolerance of LastStepOfTheTurnsEndsOnTheLaunchPlane.
        const auto pc                  = bunch_m->getParticleContainer(0);
        const unsigned long long turns = 2;
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, true);
        references.setLaunchPlanes();
        bunch_m->setT(0.0);
        for (unsigned step = 0; pc->getTurns() < turns && step < 3 * stepsPerTurn; ++step) {
            bunch_m->setTimeStep(references.stepToLaunchPlane(dt, turns));
            bunch_m->incrementT();
            references.advance();
        }
        EXPECT_EQ(pc->getTurns(), turns);
        const double omegaDt = Physics::two_pi / stepsPerTurn;
        EXPECT_NEAR(
                bunch_m->getT(), turns * period * omegaDt / (2.0 * std::atan(0.5 * omegaDt)),
                1e-3 * turns * period * omegaDt * omegaDt / 12);
        Fieldmap::clearDictionary();
    }

    TEST_F(BunchReferenceTest, AutophaseSetsTheCavityPhaseOnce) {
        // An ideal cavity of 0.2 m from z = 0.1 m. The autophaser writes <name>_AP.dat; a path
        // as the name puts it into a directory of the test.
        opalx::test::TemporaryDirectory directory;
        directory.create("opalx-bunch-reference", ippl::Comm->getCommunicator());
        auto cavity = std::make_shared<RFCavity>((directory.path() / "CAVITY").string());
        cavity->setCavityType("IDEAL");
        cavity->getGeometry().setElementLength(0.2);
        cavity->setAmplitudem(5.0);
        cavity->setFrequencym(Physics::two_pi * 100.e6);
        cavity->setPhasem(0.0);
        cavity->setAperture(ApertureType::RECTANGULAR, {0.1, 0.05});
        cavity->setCSTrafoGlobal2Local(
                CoordinateSystemTrafo(Vector({0.0, 0.0, 0.1}), Quaternion()));
        cavity->fixPosition();
        placeInBeamline({cavity});
        const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
        startAtOrigin(Vector({0.0, 0.0, reference.getP() / reference.getM()}));
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 6);
        const double dt = 1e-11;

        // The pass sets the phase when the reference reaches the cavity, and the veto.
        references.referencePass(schedule(dt, 1.0, 100000), dt);
        EXPECT_TRUE(cavity->getAutophaseVeto());
        const double phase = cavity->getPhasem();
        EXPECT_TRUE(std::isfinite(phase));
        EXPECT_NE(phase, 0.0);

        // Neither a second pass nor the start search through the cavity sets it again.
        cavity->setPhasem(phase + 0.5);
        references.referencePass(schedule(dt, 1.0, 100000), dt);
        EXPECT_EQ(cavity->getPhasem(), phase + 0.5);
        EXPECT_TRUE(references.findStartPositions(0.5, schedule(dt, 1.0, 100000), [&](double step) {
            bunch_m->setdT(step);
        }));
        EXPECT_GT(bunch_m->getParticleContainer(0)->getRefPartR()(2), 0.4);
        EXPECT_EQ(cavity->getPhasem(), phase + 0.5);
        ippl::Comm->barrier();
    }

    // A weak focusing ring of field index 0.3 whose closed orbit is 2 mm outside the start of
    // the reference, with the entrance planes of four markers on it, one on the launch plane.
    TEST_F(BunchReferenceTest, ClosedOrbitOfAWeakFocusingRing) {
        const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
        const double index = 0.3, offset = 2e-3;
        const double rho = placeWeakFocusingRing(index, offset);
        const double nuX = std::sqrt(1 - index), nuY = std::sqrt(index);
        const double beta   = reference.getBeta();
        const double period = Physics::two_pi * rho / (beta * Physics::c);
        const double dt     = period / 1000;
        for (const std::string name : {"BORIS", "RK4"}) {
            SCOPED_TRACE(name);
            SetUp();
            auto pc = bunch_m->getParticleContainer(0);
            startAtOrigin(Vector({0.0, 0.0, reference.getP() / reference.getM()}));
            bunch_m->setTimeStep(dt);
            const auto integrator = scheme(name);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
            references.setLaunchPlanes();
            const Vector particleBefore =
                    pc->getToLabTrafo().transformTo(Vector({1e-3, -2e-3, 0.01}));

            std::vector<std::optional<closed_orbit::Result>> results;
            const std::string log = logOf([&] {
                results = references.findClosedOrbits(schedule(dt, 1.0e6, 2000));
            });
            ASSERT_EQ(results.size(), 3u);
            ASSERT_TRUE(results[0]) << log;
            const closed_orbit::Result& result = *results[0];
            EXPECT_NE(log.find("* Closed orbit of beam 0"), std::string::npos) << log;

            // The closed orbit and the moved beam.
            EXPECT_NEAR(result.newton.orbit[0], offset, 1e-5);
            EXPECT_NEAR(result.newton.orbit[1], 0.0, 1e-5);
            EXPECT_NEAR(result.newton.orbit[2], 0.0, 1e-12);
            EXPECT_NEAR(result.newton.orbit[3], 0.0, 1e-12);
            EXPECT_LT(result.newton.residual, closed_orbit::tolerance);
            expectNear(pc->getRefPartR(), Vector({result.newton.orbit[0], 0.0, 0.0}), 1e-15);
            const Vector particleAfter =
                    pc->getToLabTrafo().transformTo(Vector({1e-3, -2e-3, 0.01}));
            EXPECT_NEAR(particleAfter(0) - particleBefore(0), result.newton.orbit[0], 1e-7);
            EXPECT_NEAR(particleAfter(1), particleBefore(1), 1e-15);
            // The reference starts on its launch plane: the first step counts no turn.
            EXPECT_EQ(references.stepToLaunchPlane(dt, 1), dt);
            bunch_m->setT(dt);
            references.advance();
            EXPECT_EQ(pc->getTurns(), 0u);
            bunch_m->setT(0.0);
            EXPECT_NEAR(result.circumference, Physics::two_pi * rho, 1e-4);
            EXPECT_NEAR(result.turnTime, period, 1e-4 * period);

            // Optics: beta = rho/nu, D = rho/(1 - n), alpha_p = 1/(1 - n).
            const closed_orbit::Optics& optics = result.optics;
            EXPECT_TRUE(optics.stable);
            EXPECT_FALSE(optics.coupled);
            EXPECT_NEAR(optics.tunes[0], nuX, 1e-4);
            EXPECT_NEAR(optics.tunes[1], nuY, 1e-4);
            EXPECT_NEAR(optics.fullTunes[0], nuX, 1e-4);
            EXPECT_NEAR(optics.fullTunes[1], nuY, 1e-4);
            EXPECT_NEAR(optics.planes[0].beta[0], rho / nuX, 1e-3);
            EXPECT_NEAR(optics.planes[0].beta[1], rho / nuY, 1e-3);
            EXPECT_NEAR(optics.planes[0].alpha[0], 0.0, 1e-3);
            EXPECT_NEAR(optics.planes[0].dispersion[0], rho / (1 - index), 1e-3);
            EXPECT_NEAR(optics.momentumCompaction, 1 / (1 - index), 1e-3);

            // The launch plane, the markers at 90, 180 and 270 degrees, the launch plane; the
            // marker on the launch plane has no row of its own.
            ASSERT_EQ(result.rows.size(), 5u);
            const std::vector<std::string> names{"LAUNCH", "P90", "P180", "P270", "LAUNCH"};
            for (size_t k = 0; k < 5; ++k) {
                SCOPED_TRACE(k);
                const closed_orbit::PlaneRow& row = result.rows[k];
                EXPECT_EQ(row.name, names[k]);
                const double theta = k * Physics::pi / 2;
                EXPECT_NEAR(row.pathLength, rho * theta, 1e-4);
                EXPECT_NEAR(optics.planes[k].phase[0], nuX * theta, 1e-3);
                EXPECT_NEAR(optics.planes[k].phase[1], nuY * theta, 1e-3);
                if (k == 0 || k == 4) continue;
                for (size_t i = 0; i < 4; ++i)
                    EXPECT_NEAR(row.orbit[i], 0.0, 1e-5) << i;
                // The matrix of a weak focusing sector of angle theta.
                const double cx = std::cos(nuX * theta), sx = std::sin(nuX * theta);
                const double cy = std::cos(nuY * theta), sy = std::sin(nuY * theta);
                const closed_orbit::Matrix6& r = row.matrix;
                EXPECT_NEAR(r[0][0], cx, 1e-3);
                EXPECT_NEAR(r[0][1], rho / nuX * sx, 1e-3);
                EXPECT_NEAR(r[1][0], -nuX / rho * sx, 1e-3);
                EXPECT_NEAR(r[2][2], cy, 1e-3);
                EXPECT_NEAR(r[2][3], rho / nuY * sy, 1e-3);
                EXPECT_NEAR(r[0][5], rho / (nuX * nuX) * (1 - cx), 1e-3);
                EXPECT_NEAR(r[1][5], sx / nuX, 1e-3);
                EXPECT_NEAR(r[0][2], 0.0, 1e-9);
                EXPECT_NEAR(r[5][5], 1.0, 1e-9);
            }
        }
    }

    // BEAM MATCH on the weak focusing ring. Its beam sizes are the same all around the ring:
    // sigma_x^2 = eps rho/nu + (D sigma_delta)^2, sigma_a^2 = eps nu/rho, D = rho/(1 - n). The
    // launch plane is inside the field, where px falls by p0/rho per path length.
    TEST_F(BunchReferenceTest, MatchedBeamOfAWeakFocusingRing) {
        const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
        const double index        = 0.3;
        const double rho          = placeWeakFocusingRing(index, 2e-3);
        const double p0           = reference.getP() / reference.getM();
        const double dt = Physics::two_pi * rho / (reference.getBeta() * Physics::c) / 1000;
        addParticles(100);
        startAtOrigin(Vector({0.0, 0.0, p0}));
        bunch_m->setTimeStep(dt);
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, true);
        references.setLaunchPlanes();
        const auto zBefore = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), bunch_m->getParticleContainer(0)->R.getView());
        const std::vector<double> zs = [&] {
            std::vector<double> z;
            for (size_t i = 0; i < bunch_m->getParticleContainer(0)->getLocalNum(); ++i)
                z.push_back(zBefore(i)(2));
            return z;
        }();

        const std::array<double, 2> emittances{2e-6, 7e-6};
        std::vector<std::optional<closed_orbit::Result>> results;
        const std::string log = logOf([&] {
            results = references.findClosedOrbits(
                    schedule(dt, 1.0e6, 2000), {matched_beam::Request{emittances, 0.0}});
        });
        ASSERT_TRUE(results[0] && results[0]->match) << log;
        EXPECT_NE(log.find("* MATCH of beam 0"), std::string::npos) << log;
        const closed_orbit::Result& result = *results[0];
        const double spread                = result.match->deltaSpread;
        EXPECT_NEAR(spread, 1e-3, 2e-4);

        const std::array<double, 2> nu{std::sqrt(1 - index), std::sqrt(index)};
        const double dispersion = rho / (1 - index);
        ASSERT_EQ(result.match->covariances.size(), result.rows.size());
        for (const closed_orbit::Matrix4& sizes : result.match->covariances) {
            for (size_t p = 0; p < 2; ++p) {
                const double eps = emittances[p] / p0;
                const double x2 =
                        eps * rho / nu[p] + (p == 0 ? std::pow(dispersion * spread, 2) : 0.0);
                const double a2 = eps * nu[p] / rho;
                EXPECT_NEAR(sizes[2 * p][2 * p], x2, 1e-3 * x2);
                EXPECT_NEAR(sizes[2 * p + 1][2 * p + 1], a2, 1e-3 * a2);
                EXPECT_NEAR(sizes[2 * p][2 * p + 1], 0.0, 1e-3 * std::sqrt(x2 * a2));
            }
        }
        expectMatchedParticles(result, -1.0 / rho, -1.0 / rho);

        // z stays.
        const auto R = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), bunch_m->getParticleContainer(0)->R.getView());
        for (size_t i = 0; i < zs.size(); ++i)
            EXPECT_EQ(R(i)(2), zs[i]);
    }

    // The three particles of the fixture do not fix the sizes of a beam.
    TEST_F(BunchReferenceTest, MatchNeedsSixParticles) {
        const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
        const double rho          = placeWeakFocusingRing(0.3, 0.0);
        const double dt = Physics::two_pi * rho / (reference.getBeta() * Physics::c) / 500;
        startAtOrigin(Vector({0.0, 0.0, reference.getP() / reference.getM()}));
        bunch_m->setTimeStep(dt);
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, true);
        references.setLaunchPlanes();
        EXPECT_THROW(
                references.findClosedOrbits(
                        schedule(dt, 1.0e6, 2000), {matched_beam::Request{{1e-6, 1e-6}, 0.0}}),
                OpalException);
    }

    // A ring of 6 equal cells: two 30 degree sector bends, 1 m drift, 0.2 m quadrupole, 1 m
    // drift. All fields end abruptly, and the launch plane is the edge of the first bend. The
    // matrices must be those of the hard-edged magnets at every time step.
    TEST_F(BunchReferenceTest, ClosedOrbitOfARingWithHardEdges) {
        using closed_orbit::Matrix;
        // A copy: SetUp() below replaces the bunch.
        const PartData reference = *bunch_m->getParticleContainer(0)->getReference();
        const HardEdgeRing ring  = placeHardEdgeRing();
        const auto& [elements, toEntranceX, toEntranceY, mx, my] = ring;
        const double rho = HardEdgeRing::rho, circumference = HardEdgeRing::circumference;
        const double period = circumference / (reference.getBeta() * Physics::c);
        for (const std::string name : {"BORIS", "RK4"}) {
            for (const double steps : {1500.0, 2107.3, 4000.0}) {
                SCOPED_TRACE(name + ", " + std::to_string(steps) + " steps per turn");
                SetUp();
                startAtOrigin(Vector({0.0, 0.0, reference.getP() / reference.getM()}));
                const double dt = period / steps;
                bunch_m->setTimeStep(dt);
                const auto integrator = scheme(name);
                BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
                references.setLaunchPlanes();
                addParticles(20);
                const auto results = references.findClosedOrbits(
                        schedule(dt, 1.0e6, 5000), {matched_beam::Request{{2e-6, 7e-6}, 0.0}});
                ASSERT_TRUE(results[0]);
                const closed_orbit::Result& result = *results[0];

                // The error of the Boris step falls with the square of its length: 0.011 at 1500
                // steps per turn in the largest entry (dispersion, 12 m). RK4 has less than 1e-4.
                const double perStep    = std::pow(1500.0 / steps, 2);
                const double tolerance  = name == "RK4" ? 1e-4 : 0.012 * perStep;
                const double cosineNear = name == "RK4" ? 1e-5 : 1e-3 * perStep;

                EXPECT_TRUE(result.newton.converged);
                for (size_t i = 0; i < 4; ++i)
                    EXPECT_NEAR(result.newton.orbit[i], 0.0, 2e-5) << i;
                EXPECT_NEAR(result.circumference, circumference, 1e-4);

                // The launch plane, the entrance planes after the first, the launch plane.
                ASSERT_EQ(result.rows.size(), elements.size() + 1);
                for (size_t row = 1; row <= elements.size(); ++row) {
                    SCOPED_TRACE(result.rows[row].name);
                    const bool last                 = row == elements.size();
                    const Matrix<3>& x              = last ? mx : toEntranceX[row];
                    const Matrix<3>& y              = last ? my : toEntranceY[row];
                    const closed_orbit::Matrix6& r  = result.rows[row].matrix;
                    const std::array<size_t, 3> inX = {0, 1, 5};
                    for (size_t i = 0; i < 2; ++i) {
                        for (size_t j = 0; j < 3; ++j)
                            EXPECT_NEAR(r[i][inX[j]], x[i][j], tolerance) << i << j;
                        for (size_t j = 0; j < 2; ++j)
                            EXPECT_NEAR(r[2 + i][2 + j], y[i][j], tolerance) << i << j;
                    }
                    EXPECT_NEAR(r[0][0] * r[1][1] - r[0][1] * r[1][0], 1.0, 1e-5);
                    EXPECT_NEAR(r[2][2] * r[3][3] - r[2][3] * r[3][2], 1.0, 1e-5);
                }
                EXPECT_NEAR(
                        std::cos(Physics::two_pi * result.optics.fullTunes[0]),
                        0.5 * (mx[0][0] + mx[1][1]), cosineNear);
                EXPECT_NEAR(
                        std::cos(Physics::two_pi * result.optics.fullTunes[1]),
                        0.5 * (my[0][0] + my[1][1]), cosineNear);
                // The matched beam, whose start values follow from the matrices of one turn:
                // beta = M12 / sin mu, alpha = (M11 - M22) / (2 sin mu), D = (1 - M)^-1 d.
                ASSERT_TRUE(result.match);
                const double p0     = reference.getP() / reference.getM();
                const double spread = result.match->deltaSpread;
                const double det    = (1 - mx[0][0]) * (1 - mx[1][1]) - mx[0][1] * mx[1][0];
                const std::array<double, 2> d0{
                        ((1 - mx[1][1]) * mx[0][2] + mx[0][1] * mx[1][2]) / det,
                        (mx[1][0] * mx[0][2] + (1 - mx[0][0]) * mx[1][2]) / det};
                const auto sizeAt = [&](const Matrix<3>& turn, const Matrix<3>& r, double epsN) {
                    const double cosine = 0.5 * (turn[0][0] + turn[1][1]);
                    const double sine   = std::copysign(std::sqrt(1 - cosine * cosine), turn[0][1]);
                    const double beta   = turn[0][1] / sine;
                    const double alpha  = (turn[0][0] - turn[1][1]) / (2 * sine);
                    return epsN / p0
                           * (r[0][0] * r[0][0] * beta - 2 * r[0][0] * r[0][1] * alpha
                              + r[0][1] * r[0][1] * (1 + alpha * alpha) / beta);
                };
                for (size_t row = 0; row < elements.size(); ++row) {
                    const Matrix<3>&x = toEntranceX[row], &y = toEntranceY[row];
                    const double dRow = x[0][0] * d0[0] + x[0][1] * d0[1] + x[0][2];
                    const double x2   = sizeAt(mx, x, 2e-6) + std::pow(dRow * spread, 2);
                    const double y2   = sizeAt(my, y, 7e-6);
                    const auto& sizes = result.match->covariances[row];
                    EXPECT_NEAR(sizes[0][0], x2, tolerance * x2) << row;
                    EXPECT_NEAR(sizes[2][2], y2, tolerance * y2) << row;
                }
                // The launch plane is the edge of a bend: no field behind it.
                expectMatchedParticles(result, 0.0, -1.0 / rho);
                // The full tunes of this ring in TestDbaKvSpaceCharge.cpp of the master branch.
                EXPECT_NEAR(result.optics.fullTunes[0], 0.77011, cosineNear);
                EXPECT_NEAR(result.optics.fullTunes[1], 1.68954, cosineNear);
            }
        }
    }

    // The beam that repeats with its own field, on the ring with hard edges. The sizes must be a
    // solution of the envelope equations of a KV beam, integrated here around the ring, and
    // without momentum spread the tunes and sizes must be those of TestDbaKvSpaceCharge.cpp of
    // the master branch. That test has electrons of 250 MeV; protons with the same emittance and
    // the same K = q I / (2 pi eps0 m c^3 (beta gamma)^3) have the same envelopes.
    TEST_F(BunchReferenceTest, MatchedBeamWithSelfField) {
        // A copy: SetUp() below replaces the bunch.
        const PartData reference = *bunch_m->getParticleContainer(0)->getReference();
        const double p0          = reference.getP() / reference.getM();
        const auto perveance     = [](double current, double mass, double momentum) {
            return current
                   / (Physics::two_pi * Physics::epsilon_0 * mass * Physics::c
                      * std::pow(momentum, 3));
        };
        const double electronMass     = Physics::m_e * 1e9;
        const double electronMomentum = 250510478.1131461 / electronMass;
        const std::array<double, 2> emittances{
                2e-6 / electronMomentum, 7e-6 / electronMomentum};  // geometric

        const HardEdgeRing ring = placeHardEdgeRing();
        const double period     = HardEdgeRing::circumference / (reference.getBeta() * Physics::c);
        struct Case {
            std::string scheme;
            double steps, electronCurrent, spread;
            // The tunes and the sizes in the middle of a pair of bends, if known.
            std::array<double, 2> tunes{}, sizes{};
        };
        const std::array<double, 2> tunes100{0.7590578186134008, 1.6855700324740055};
        const std::array<double, 2> sizes100{0.00017890858496532897, 0.00015871655748729154};
        const std::array<double, 2> tunes1000{0.6637920064424928, 1.651228326093787};
        const std::array<double, 2> sizes1000{0.00019084142420679767, 0.00016073224414622726};
        for (const Case& test : std::vector<Case>{
                     {"BORIS", 4000, 100, 0.0, tunes100, sizes100},
                     {"BORIS", 4000, 1000, 0.0, tunes1000, sizes1000},
                     {"BORIS-PRESTEP", 4000, 1000, 0.0, tunes1000, sizes1000},
                     {"RK4", 4000, 1000, 0.0, tunes1000, sizes1000},
                     {"BORIS", 4000, 1000, 1e-4}}) {
            SCOPED_TRACE(
                    test.scheme + ", " + std::to_string(test.electronCurrent) + " A, spread "
                    + std::to_string(test.spread));
            SetUp();
            startAtOrigin(Vector({0.0, 0.0, p0}));
            // Off the middle plane of the ring, as the mean of sampled particles is.
            bunch_m->getParticleContainer(0)->setRefPartR(Vector({2e-6, 3e-6, 0.0}));
            const double dt = period / test.steps;
            bunch_m->setTimeStep(dt);
            const auto integrator = scheme(test.scheme);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
            references.setLaunchPlanes();
            addParticles(20, test.spread);
            const double k       = perveance(test.electronCurrent, electronMass, electronMomentum);
            const double current = k / perveance(1.0, reference.getM(), p0);
            const auto results   = references.findClosedOrbits(
                    schedule(dt, 1.0e6, 5000),
                    {matched_beam::Request{{emittances[0] * p0, emittances[1] * p0}, current}});
            ASSERT_TRUE(results[0] && results[0]->match);
            const closed_orbit::Result& result = *results[0];
            const closed_orbit::Match& match   = *result.match;
            // What is left of the errors at this time step; the self field of the other schemes
            // is taken at the start of the step.
            const double sizeTolerance = test.scheme == "BORIS" ? 5e-4 : 1.5e-3;
            constexpr double tolerance = 1.5e-4;
            EXPECT_LT(match.rounds, 30u);
            EXPECT_NEAR(match.bareTunes[0], 0.7701075691328535, tolerance);
            EXPECT_NEAR(match.bareTunes[1], 1.6895363970202111, tolerance);
            if (test.spread == 0.0) {
                for (size_t p = 0; p < 2; ++p)
                    EXPECT_NEAR(result.optics.fullTunes[p], test.tunes[p], tolerance) << p;
                for (size_t row = 1; row < ring.elements.size(); row += 3) {
                    const closed_orbit::Matrix4& sizes = match.covariances[row];
                    for (size_t p = 0; p < 2; ++p)
                        EXPECT_NEAR(
                                std::sqrt(sizes[2 * p][2 * p]) / test.sizes[p], 1.0, sizeTolerance)
                                << row << p;
                }
            }
            // The launch plane is the edge of a bend: no field behind it.
            expectMatchedParticles(result, 0.0, -1.0 / HardEdgeRing::rho);

            // The envelopes (w, w') in x at fixed momentum, the dispersion (D, D') and the
            // envelopes (v, v') in y, from the matched ones on the launch plane.
            using State                      = std::array<double, 6>;
            const closed_orbit::Vector4& d   = result.optics.planes[0].dispersion;
            const closed_orbit::Matrix4& at0 = match.covariances[0];
            const double s2                  = match.deltaSpread * match.deltaSpread;
            const double w = std::sqrt(at0[0][0] - d[0] * d[0] * s2), v = std::sqrt(at0[2][2]);
            const State start{w, (at0[0][1] - d[0] * d[1] * s2) / w, d[0], d[1], v, at0[2][3] / v};
            State envelope       = start;
            const auto integrate = [&](double length, double focusX, double focusY, double h0) {
                const auto rate = [&](const State& u) {
                    const double sizeX = std::sqrt(u[0] * u[0] + u[2] * u[2] * s2);
                    const double selfX = k / (2 * sizeX * (sizeX + u[4]));
                    const double selfY = k / (2 * u[4] * (sizeX + u[4]));
                    return State{
                            u[1],
                            (selfX - focusX) * u[0] + std::pow(emittances[0], 2) / std::pow(u[0], 3),
                            u[3],
                            (selfX - focusX) * u[2] + h0,
                            u[5],
                            (selfY - focusY) * u[4] + std::pow(emittances[1], 2) / std::pow(u[4], 3)};
                };
                const int steps = 400;
                const double h  = length / steps;
                const auto add  = [](const State& a, const State& b, double f) {
                    State sum;
                    for (size_t i = 0; i < 6; ++i)
                        sum[i] = a[i] + f * b[i];
                    return sum;
                };
                for (int n = 0; n < steps; ++n) {
                    const State k1 = rate(envelope), k2 = rate(add(envelope, k1, h / 2)),
                                k3 = rate(add(envelope, k2, h / 2)),
                                k4 = rate(add(envelope, k3, h));
                    for (size_t i = 0; i < 6; ++i)
                        envelope[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
                }
            };
            for (size_t row = 0; row < ring.elements.size(); ++row) {
                const closed_orbit::Matrix4& sizes = match.covariances[row];
                const double sizeX =
                        std::sqrt(envelope[0] * envelope[0] + envelope[2] * envelope[2] * s2);
                EXPECT_NEAR(std::sqrt(sizes[0][0]) / sizeX, 1.0, sizeTolerance) << row;
                EXPECT_NEAR(std::sqrt(sizes[2][2]) / envelope[4], 1.0, sizeTolerance) << row;
                if (row % 3 == 2) {
                    integrate(HardEdgeRing::quadLength, -HardEdgeRing::k, HardEdgeRing::k, 0.0);
                    integrate(1.0, 0.0, 0.0, 0.0);
                } else {
                    const double h0 = 1.0 / HardEdgeRing::rho;
                    integrate(HardEdgeRing::rho * HardEdgeRing::angle, h0 * h0, 0.0, h0);
                    if (row % 3 == 1) integrate(1.0, 0.0, 0.0, 0.0);
                }
            }
            for (size_t i = 0; i < 6; ++i)
                EXPECT_NEAR(envelope[i] / start[i], 1.0, 3 * sizeTolerance) << i;
        }
    }

    // MATCH with a current refuses a tune shift across a half integer, here from 0.77 to below 0.5,
    // and a ring that couples x and y.
    TEST_F(BunchReferenceTest, MatchWithSelfFieldRefusesHalfIntegerAndCoupling) {
        // A copy: SetUp() below replaces the bunch.
        const PartData reference = *bunch_m->getParticleContainer(0)->getReference();
        const double p0          = reference.getP() / reference.getM();
        const HardEdgeRing ring  = placeHardEdgeRing();
        const double dt = HardEdgeRing::circumference / (reference.getBeta() * Physics::c) / 1500;
        const auto messageOf = [&](const double current) {
            SetUp();
            startAtOrigin(Vector({0.0, 0.0, p0}));
            bunch_m->setTimeStep(dt);
            const auto integrator = scheme("BORIS");
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
            references.setLaunchPlanes();
            addParticles(20, 0.0);
            try {
                references.findClosedOrbits(
                        schedule(dt, 1.0e6, 5000),
                        {matched_beam::Request{{4.4e-10, 1.5e-9}, current}});
            } catch (const OpalException& error) {
                return error.what();
            }
            return std::string();
        };
        EXPECT_EQ(messageOf(2e-5), "");
        EXPECT_NE(messageOf(6e-5).find("onto an integer or half integer"), std::string::npos);

        std::dynamic_pointer_cast<Multipole>(ring.elements[2])->setSkewComponent(1, 0.02);
        EXPECT_EQ(messageOf(0.0), "");
        EXPECT_NE(messageOf(2e-5).find("does not couple x and y"), std::string::npos);
    }

    TEST_F(BunchReferenceTest, ClosedOrbitSearchNeedsARing) {
        const double dt = startCircularOrbits() / 500;
        bunch_m->setTimeStep(dt);
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, false);
        references.setLaunchPlanes();
        EXPECT_THROW(references.findClosedOrbits(schedule(dt, 1.0e6, 2000)), OpalException);
    }

    // A particle that does not come back within the step limit has no closed orbit.
    TEST_F(BunchReferenceTest, ClosedOrbitSearchStopsIfTheReferenceDoesNotReturn) {
        const double dt = startCircularOrbits() / 500;
        bunch_m->setTimeStep(dt);
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, true);
        references.setLaunchPlanes();
        try {
            references.findClosedOrbits(schedule(dt, 1.0e6, 400));
            FAIL() << "no exception";
        } catch (const OpalException& error) {
            EXPECT_NE(
                    error.what().find("does not return to its launch plane in 400 steps"),
                    std::string::npos)
                    << error.what();
        }
    }
}  // namespace
