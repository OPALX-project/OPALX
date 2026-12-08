//
// Tests of the schemes makeNumericalIntegrator() builds: Boris invariants in uniform fields, the
// stage times of RK4 and BORIS in a time-dependent element field, the orders in a quadrupole and in
// a position-dependent self field, RK4 in a uniform held self field, the straight segments
// the schemes hand to the elements with planes, and what a MONITOR records from them. A test
// double of the space-charge algorithm prescribes the self field; a test that needs an element
// adds it.
//
#include <gtest/gtest.h>

#include "Ippl.h"

// Opens the records of a Monitor (Monitor::lossDs_m, LossDataSink::particles_m) to the tests.
#define private public
#include "AbsBeamline/Monitor.h"
#undef private

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "AbsBeamline/ElementRegions.h"
#include "AbsBeamline/Multipole.h"
#include "AbsBeamline/VariableRFCavity.h"
#include "Algorithms/PolynomialTimeDependence.h"
#include "Distribution/EmittingSamplers.h"
#include "Elements/OpalBeamline.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "SpaceCharge/SpaceChargeAlgorithm.h"
#include "SpaceCharge/SpaceChargeSolver.h"
#include "Steppers/NumericalIntegrator.h"
#include "Steppers/RungeKuttaIntegrator.h"
#include "Structure/Beam.h"
#include "Utilities/OpalException.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

extern Inform* gmsg;

namespace {
    using namespace opalx::spacecharge;
    using Vector = Vector_t<double, 3>;
    using State  = std::vector<std::array<Vector, 2>>;  ///< R (m) and P (beta gamma) per particle.

    constexpr double eps = std::numeric_limits<double>::epsilon();

    /// Protons with different momenta, so each has its own gamma.
    const State protons{
            {Vector(1e-3, 0.0, 0.0), Vector(0.1, 0.0, 0.0)},
            {Vector(0.0, 0.0, 0.0), Vector(0.0, 0.05, 0.02)},
            {Vector(0.0, -1e-3, 2e-3), Vector(-0.03, 0.04, 0.1)},
            {Vector(2e-3, 1e-3, -1e-3), Vector(0.2, -0.1, -0.05)}};

    /// The prescribed self field: E = e0 + k (x, y, 0) (V/m) and B = b0 (T).
    struct SelfField {
        Vector e0 = Vector(0.0), b0 = Vector(0.0);
        double k = 0.0;  ///< Transverse gradient of E (V/m^2).
    };

    /// Space-charge test double: writes the SelfField at the particle positions into E and B.
    class PrescribedField final : public SpaceChargeAlgorithm {
    public:
        PrescribedField(ParticleContainer_t& pc, const SelfField& field)
            : pc_m(pc), field_m(field) {}

        SpaceChargeSolveResult solve(const SpaceChargeSolveContext&) override {
            auto R            = pc_m.R.getView();
            auto E            = pc_m.E.getView();
            auto B            = pc_m.B.getView();
            const SelfField f = field_m;
            Kokkos::parallel_for(
                    "PrescribedField", pc_m.getLocalNum(), KOKKOS_LAMBDA(const size_t i) {
                        Vector e = f.e0;
                        e(0) += f.k * R(i)(0);
                        e(1) += f.k * R(i)(1);
                        E(i) = e;
                        B(i) = f.b0;
                    });
            Kokkos::fence();
            return {.backendSolves = 1};
        }
        SolveFrame solveFrame() const override { return SolveFrame::Reference; }

    private:
        ParticleContainer_t& pc_m;
        SelfField field_m;
    };

    /**
     * A thin element with planes. For each applyPlanes() call it keeps the segment and, per
     * particle, the start StraightPath::start() gives, the end and the E and B it holds, in the
     * frame of the particles; in its first call it adds kick to P_x of every particle and marks
     * particle lose as lost.
     */
    class PlaneElement final : public FramelessElement {
    public:
        /// What one applyPlanes() call was handed.
        struct Call {
            StraightPath path;
            State start, end;
            /// E (V/m) and B (T) of each particle.
            State fields;
        };

        explicit PlaneElement(const std::string& name = "PLANE") : FramelessElement(name) {}
        void initialise(PartBunch_t*) override {}
        void getFieldExtent(double& zBegin, double& zEnd) const override {
            zBegin = 0.0;
            zEnd   = 0.0;
        }
        bool hasPlanes() const override { return planes; }
        size_t applyPlanes(
                const std::shared_ptr<ParticleContainer_t>& pc, const RigidTransform&,
                const StraightPath& path) override {
            const size_t n = pc->getLocalNum();
            auto R         = pc->R.getView();
            auto P         = pc->P.getView();
            calls.push_back(
                    {path, startsOf(path, R, P, pc->dt.getView(), n), hostState(R, P, n),
                     hostState(pc->E.getView(), pc->B.getView(), n)});
            if (order) order->push_back(getName());
            if (calls.size() > 1) return 0;
            if (kick != 0.0) {
                const double k = kick;
                Kokkos::parallel_for(
                        "PlaneElement::kick", n, KOKKOS_LAMBDA(const size_t i) { P(i)(0) += k; });
                Kokkos::fence();
            }
            if (lose >= n) return 0;
            auto invalid       = pc->InvalidMask.getView();
            const size_t index = lose;
            size_t marked      = 0;
            Kokkos::parallel_reduce(
                    "PlaneElement::lose", n,
                    KOKKOS_LAMBDA(const size_t i, size_t& count) {
                        const bool newlyMarked = i == index && !invalid(i);
                        invalid(i)             = invalid(i) || newlyMarked;
                        count += newlyMarked ? 1 : 0;
                    },
                    marked);
            Kokkos::fence();
            return marked;
        }

        /// The starts StraightPath::start() gives in a kernel for the first @p n particles,
        /// which end at @p R with momentum @p P and have the time steps @p dt.
        template <class Positions, class Momenta, class TimeSteps>
        static State startsOf(
                const StraightPath& path, const Positions& R, const Momenta& P, const TimeSteps& dt,
                size_t n) {
            Kokkos::View<Vector*> startR("startR", n), startP("startP", n);
            Kokkos::parallel_for(
                    "PlaneElement::startsOf", n, KOKKOS_LAMBDA(const size_t i) {
                        path.start(i, R(i), P(i), dt(i), startR(i), startP(i));
                    });
            Kokkos::fence();
            return hostState(startR, startP, n);
        }

        /// The first @p n entries of @p R and @p P on the host.
        template <class Positions, class Momenta>
        static State hostState(const Positions& R, const Momenta& P, size_t n) {
            const auto hostR = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), R);
            const auto hostP = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), P);
            State state(n);
            for (size_t i = 0; i < n; ++i)
                state[i] = {hostR(i), hostP(i)};
            return state;
        }

        /// The calls so far.
        std::vector<Call> calls;
        /// Added to P_x of every particle in the first call; 0 leaves the particles alone.
        double kick = 0.0;
        /// Index of the particle marked as lost in the first call; none if not below the number
        /// of particles.
        size_t lose = std::numeric_limits<size_t>::max();
        /// What hasPlanes() returns.
        bool planes = true;
        /// If set, each call appends the element's name to it.
        std::vector<std::string>* order = nullptr;
    };

    class NumericalIntegratorTest : public ::testing::Test {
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

        void SetUp() override {
            const auto beam = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
            Attributes::setPredefinedString(*beam->findAttribute("PARTICLE"), "PROTON");
            bunch_m = std::make_unique<PartBunch_t>(
                    std::vector{opalx::test::bunchBeam(*beam, protons.size())},
                    CartesianDomainConfig3D{});
            beamline_m.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
            mass_m   = pc().getReference()->getM();
            charge_m = pc().getReference()->getQ();
        }

        ParticleContainer_t& pc() { return *bunch_m->getParticleContainer(); }

        /// Add @p element with its local origin at lab z = @p z0 to the beamline.
        void place(const std::shared_ptr<ElementBase>& element, double z0) {
            element->setCSTrafoGlobal2Local(
                    CoordinateSystemTrafo(Vector(0.0, 0.0, z0), Quaternion()));
            element->fixPosition();
            beamline_m.addElement(element, *bunch_m);
            beamline_m.placeElements();
            beamline_m.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
        }

        /// A cavity of 1 m^3 around all particles with E_z(t) = 10 MV/m sin(omega t + 0.3),
        /// omega = 2 pi 100 MHz, and B = 0.
        std::shared_ptr<VariableRFCavity> placeCavity() {
            const auto cavity = std::make_shared<VariableRFCavity>("RF");
            cavity->setAmplitudeModel(
                    std::make_shared<PolynomialTimeDependence>(std::vector{10.0}));
            cavity->setFrequencyModel(
                    std::make_shared<PolynomialTimeDependence>(std::vector{100.0}));
            cavity->setPhaseModel(std::make_shared<PolynomialTimeDependence>(std::vector{0.3}));
            cavity->setLength(1.0);
            cavity->setWidth(1.0);
            cavity->setHeight(1.0);
            place(cavity, -0.5);
            return cavity;
        }

        /// A quadrupole of @p gradient (T/m) over lab z in [-0.2, 0.8) m with a 0.1 m bore.
        void placeQuadrupole(double gradient) {
            const auto quadrupole = std::make_shared<Multipole>("Q");
            quadrupole->getGeometry().setElementLength(1.0);
            quadrupole->setNormalComponent(1, gradient);
            quadrupole->setAperture(ApertureType::RECTANGULAR, {0.1, 0.1});
            place(quadrupole, -0.2);
        }

        /// A MONITOR @p name, 1 cm long as OpalMonitor makes it, with its plane at lab z = @p z0.
        std::shared_ptr<Monitor> placeMonitor(const std::string& name, double z0) {
            const auto monitor = std::make_shared<Monitor>(name);
            monitor->getGeometry().setElementLength(0.01);
            place(monitor, z0);
            return monitor;
        }

        /// The particles @p monitor has recorded.
        static std::vector<OpalParticle>& records(const Monitor& monitor) {
            return monitor.lossDs_m->particles_m;
        }

        /// The particle ids, in the order of the container.
        std::vector<int64_t> ids() {
            const auto id =
                    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc().ID.getView());
            return std::vector<int64_t>(id.data(), id.data() + pc().getLocalNum());
        }

        /// Put the particles at @p state and give each the time step @p dt (s).
        void load(const State& state, double dt) {
            if (pc().getLocalNum() == 0) pc().createParticles(state.size());
            auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc().R.getView());
            auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc().P.getView());
            for (size_t i = 0; i < state.size(); ++i) {
                R(i) = state[i][0];
                P(i) = state[i][1];
            }
            Kokkos::deep_copy(pc().R.getView(), R);
            Kokkos::deep_copy(pc().P.getView(), P);
            bunch_m->resetPcActive();
            bunch_m->setTimeStep(dt);
        }

        /// Advance @p steps steps of scheme @p name with self field @p field; the state after
        /// each step.
        std::vector<State> run(const std::string& name, const SelfField& field, int steps) {
            SpaceChargeSolver solver(std::make_unique<PrescribedField>(pc(), field), 1);
            EmittingSamplers samplers;
            const auto integrator = makeNumericalIntegrator(
                    name, {*bunch_m, beamline_m, solver, samplers, DirichletPlaneConfig{},
                           /*minBinEmitted=*/0, /*aggressiveStateSync=*/false});
            std::vector<State> states;
            for (int step = 0; step < steps; ++step) {
                integrator->advance();
                auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc().R.getView());
                auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc().P.getView());
                State& state = states.emplace_back(pc().getLocalNum());
                for (size_t i = 0; i < state.size(); ++i)
                    state[i] = {R(i), P(i)};
            }
            return states;
        }

        /**
         * @brief For each scheme, one step of the particle @p start from bunch time @p t as bunch
         *        step and as reference step (advanceReference() in the beamline's fields at lab
         *        positions, which are the bunch frame here), compared within their rounding.
         *
         * The reference samples a stage at (t + dt) - dt + c_i dt instead of t + c_i dt, off by
         * less than eps (t + dt), which changes a field by eps-relative amounts; the bunch goes
         * into the element frame (z - z0) and back in each field evaluation, which rounds R_z by
         * up to eps |z0| each time, at most five times.
         */
        void expectReferenceStepIsBunchStep(
                const std::array<Vector, 2>& start, double t, double dt, double z0) {
            for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
                load({start}, dt);
                bunch_m->setT(t);
                const auto bunchEnd = run(name, SelfField{}, 1).back()[0];

                SpaceChargeSolver solver(std::make_unique<PrescribedField>(pc(), SelfField{}), 1);
                EmittingSamplers samplers;
                const auto scheme = makeNumericalIntegrator(
                        name,
                        {*bunch_m, beamline_m, solver, samplers, DirichletPlaneConfig{}, 0, false});
                int calls      = 0;
                const auto end = scheme->advanceReference(
                        {start[0], start[1]}, dt, t + dt, mass_m, charge_m,
                        [&](const Vector& r, const Vector&, double time, Vector& E, Vector& B) {
                            ++calls;
                            return beamline_m.applyOnHost(r, time, E, B);
                        });
                EXPECT_EQ(calls, name == "RK4" ? 4 : 1) << name;
                for (unsigned d = 0; d < 3; ++d) {
                    const double gain = std::abs(bunchEnd[1](d) - start[1](d));
                    EXPECT_NEAR(
                            end.position(d), bunchEnd[0](d),
                            5 * eps * (std::abs(z0) + std::abs(bunchEnd[0](d))))
                            << name << " " << d;
                    EXPECT_NEAR(
                            end.momentum(d), bunchEnd[1](d),
                            4 * eps * (std::abs(start[1](d)) + gain))
                            << name << " " << d;
                }
            }
        }

        /// Expect the same positions and momenta, bit for bit.
        static void expectSame(const State& actual, const State& expected) {
            ASSERT_EQ(actual.size(), expected.size());
            for (size_t i = 0; i < actual.size(); ++i)
                for (unsigned j = 0; j < 2; ++j)
                    for (unsigned d = 0; d < 3; ++d)
                        EXPECT_EQ(actual[i][j](d), expected[i][j](d)) << i << " " << j << " " << d;
        }

        /**
         * @brief Expect the positions of @p actual at those of @p expected within @p tolerance
         *        eps (|R| + c @p time |beta|) per component, with the momenta of @p expected: the
         *        rounding of drifts over @p time (s) in all.
         */
        static void expectNearAfterDrift(
                const State& actual, const State& expected, double time, double tolerance) {
            ASSERT_EQ(actual.size(), expected.size());
            for (size_t i = 0; i < actual.size(); ++i) {
                const Vector& p = expected[i][1];
                for (unsigned d = 0; d < 3; ++d) {
                    const double length = Physics::c * time * p(d) / std::sqrt(1 + dot(p, p));
                    EXPECT_NEAR(
                            actual[i][0](d), expected[i][0](d),
                            tolerance * eps * (std::abs(expected[i][0](d)) + std::abs(length)))
                            << i << " " << d;
                }
            }
        }

        std::unique_ptr<PartBunch_t> bunch_m;
        OpalBeamline beamline_m;
        double mass_m = 0, charge_m = 0;  ///< Rest energy (eV) and charge (e) of a proton.
    };

    double norm(const Vector& v) { return std::sqrt(dot(v, v)); }

}  // namespace

// Each step rotates P about B by 2 atan(|t|), with the half-angle vector
// t = dt q c^2 B / (2 gamma m) of BorisPusher::kick (clockwise for q B_z > 0), and keeps |P|.
TEST_F(NumericalIntegratorTest, UniformMagneticFieldRotatesByTheBorisAngle) {
    const double dt       = 2e-9;  // about 0.2 rad per step in 1 T
    const SelfField field = {.b0 = Vector(0.0, 0.0, 1.0)};
    const int steps       = 50;
    for (const std::string name : {"BORIS", "BORIS-PRESTEP"}) {
        load(protons, dt);
        const std::vector<State> states = run(name, field, steps);
        for (int step = 0; step < steps; ++step) {
            for (size_t i = 0; i < protons.size(); ++i) {
                const Vector& p = (step == 0 ? protons : states[step - 1])[i][1];
                const Vector& q = states[step][i][1];
                const double t  = 0.5 * dt * charge_m * Physics::c * Physics::c
                                 / (std::sqrt(1 + dot(p, p)) * mass_m) * field.b0(2);
                const double angle =
                        std::atan2(p(0) * q(1) - p(1) * q(0), p(0) * q(0) + p(1) * q(1));
                // The rounding of the rotated P, a few eps |P| per component, seen in the plane
                // of P_perp (|P| / |P_perp| <= 2.3 here).
                EXPECT_NEAR(angle, -2 * std::atan(t), 32 * eps) << name << " " << step << " " << i;
            }
        }
        // A rotation keeps |P| exactly; each step adds a few roundings of eps |P|.
        for (size_t i = 0; i < protons.size(); ++i) {
            const double p0 = norm(protons[i][1]);
            EXPECT_NEAR(norm(states.back()[i][1]), p0, 4 * steps * eps * p0) << name << " " << i;
        }
    }
}

// With B = 0, BorisPusher::kick adds two half impulses of dt q c E / (2 m) and rotates by zero.
TEST_F(NumericalIntegratorTest, UniformElectricFieldGivesTheBorisImpulse) {
    const double dt       = 1e-11;
    const SelfField field = {.e0 = Vector(1e6, -2e6, 5e6)};
    const Vector impulse  = dt * charge_m * Physics::c / mass_m * field.e0;
    const int steps       = 20;
    for (const std::string name : {"BORIS", "BORIS-PRESTEP"}) {
        load(protons, dt);
        const std::vector<State> states = run(name, field, steps);
        for (int step = 0; step < steps; ++step) {
            for (size_t i = 0; i < protons.size(); ++i) {
                const Vector& p = (step == 0 ? protons : states[step - 1])[i][1];
                const Vector& q = states[step][i][1];
                // Two roundings of the sums, below eps (|p| + |impulse|), and the rounding of
                // the impulse coefficient, a few eps |impulse|.
                for (unsigned d = 0; d < 3; ++d)
                    EXPECT_NEAR(
                            q(d) - p(d), impulse(d),
                            8 * eps * (std::abs(p(d)) + std::abs(impulse(d))))
                            << name << " " << step << " " << i << " " << d;
            }
        }
    }
}

// A self field that does not depend on the position is the same before and after the first
// half drift, so the two schemes do the same arithmetic.
TEST_F(NumericalIntegratorTest, PositionIndependentFieldMakesTheSchemesEqual) {
    const SelfField field = {.e0 = Vector(2e6, 0.0, -1e6), .b0 = Vector(0.3, -0.2, 0.5)};
    load(protons, 1e-10);
    const State boris = run("BORIS", field, 20).back();
    load(protons, 1e-10);
    const State prestep = run("BORIS-PRESTEP", field, 20).back();
    for (size_t i = 0; i < protons.size(); ++i) {
        for (unsigned d = 0; d < 3; ++d) {
            EXPECT_EQ(boris[i][0](d), prestep[i][0](d)) << i << " " << d;
            EXPECT_EQ(boris[i][1](d), prestep[i][1](d)) << i << " " << d;
        }
    }
}

// E = k (x, y, 0) defocuses like the self field of a uniform beam; k gives the growth rate
// Omega = 1/ns, and one proton is tracked over T = 1/Omega (x grows by cosh 1). With
// Omega dt = 1/32 to 1/128, the next order shifts the measured orders by about Omega dt, and the
// errors (3e-9 m to 3e-6 m) are far above the round-off of x (1e-18 m). The reference, BORIS
// with 4096 steps, is about 1e3 times more accurate than the best run measured.
TEST_F(NumericalIntegratorTest, OrderInALinearSelfField) {
    const State start  = {{Vector(1e-3, 0.0, 0.0), Vector(0.0, 0.0, 0.1)}};
    const double omega = 1e9, T = 1 / omega;
    const double gamma    = std::sqrt(1 + dot(start[0][1], start[0][1]));
    const SelfField field = {
            .k = omega * omega * gamma * mass_m / (charge_m * Physics::c * Physics::c)};
    const auto finalX = [&](const std::string& name, int steps) {
        load(start, T / steps);
        return run(name, field, steps).back()[0][0](0);
    };
    const double reference = finalX("BORIS", 4096);
    // RK4 holds the self field of the step start through its stages, like BORIS-PRESTEP.
    for (const auto& [name, order] :
         {std::pair{"BORIS", 2.0}, std::pair{"BORIS-PRESTEP", 1.0}, std::pair{"RK4", 1.0}}) {
        std::array<double, 3> error{};
        for (int j = 0; j < 3; ++j)
            error[j] = std::abs(finalX(name, 32 << j) - reference);
        EXPECT_NEAR(std::log2(error[0] / error[1]), order, 0.2) << name;
        EXPECT_NEAR(std::log2(error[1] / error[2]), order, 0.2) << name;
    }
}

// E_z(t) = E0 sin(omega t + phi) of a VARIABLE_RF_CAVITY around all particles, B = 0: the gain of
// P_z in one step is RK4's quadrature of f(t) = q c E_z(t) / M at its stage times, Simpson's
// rule, and the midpoint rule for BORIS; P_x and P_y do not change. With omega dt = 0.63 the two
// rules differ by 1.6 % of the gain. f is sampled with the element's own formula
// (applyOnHost()) at the times StepTime::fieldTime() forms, so the residual is only the rounding
// of the weighted sum and of its addition to P_z: a few eps (|P_z| + |gain|).
TEST_F(NumericalIntegratorTest, StageTimesGiveSimpsonForRk4AndMidpointForBoris) {
    const double t = 1e-9, dt = 1e-9;
    const auto cavity = placeCavity();
    const auto f = [&](double fraction) {
        Vector E(0.0), B(0.0);
        cavity->applyOnHost(Vector(0.0, 0.0, 0.5), t + fraction * dt, E, B);
        return charge_m * Physics::c / mass_m * E(2);
    };
    const double simpson  = dt / 6 * (f(0.0) + 4 * f(0.5) + f(1.0));
    const double midpoint = dt * f(0.5);
    ASSERT_GT(std::abs(simpson - midpoint), 1e-2 * std::abs(simpson));
    for (const auto& [name, gain] : {std::pair{"RK4", simpson}, std::pair{"BORIS", midpoint}}) {
        load(protons, dt);
        bunch_m->setT(t);
        const State end = run(name, SelfField{}, 1).back();
        for (size_t i = 0; i < protons.size(); ++i) {
            const Vector& p = protons[i][1];
            EXPECT_EQ(end[i][1](0), p(0)) << name << " " << i;
            EXPECT_EQ(end[i][1](1), p(1)) << name << " " << i;
            EXPECT_NEAR(end[i][1](2) - p(2), gain, 4 * eps * (std::abs(p(2)) + std::abs(gain)))
                    << name << " " << i;
        }
    }
}

// One proton in a quadrupole of 10 T/m over T = 1/omega, the inverse betatron frequency, at
// beta = 0.1; the reference is RK4 with 1024 steps. With omega dt = 1/8 to 1/32 (RK4) and 1/32 to
// 1/128 (BORIS) the next order shifts the measured orders by less than 0.2, and the smallest RK4
// error, 8e-12 m, is far above the round-off of the position (1e-17 m per step) and of the
// reference (1e-15 m).
TEST_F(NumericalIntegratorTest, OrderInAQuadrupole) {
    const State start     = {{Vector(1e-3, 5e-4, 0.0), Vector(0.0, 0.0, 0.1)}};
    const double gradient = 10.0;  // T/m
    placeQuadrupole(gradient);
    const double gamma = std::sqrt(1 + dot(start[0][1], start[0][1]));
    const double omega = std::sqrt(
            charge_m * gradient * std::pow(Physics::c, 3) * start[0][1](2)
            / (gamma * gamma * mass_m));
    const auto finalR = [&](const std::string& name, int steps) {
        load(start, 1 / omega / steps);
        return run(name, SelfField{}, steps).back()[0][0];
    };
    const Vector reference = finalR("RK4", 1024);
    for (const auto& [name, order, steps] :
         {std::tuple{"RK4", 4.0, 8}, std::tuple{"BORIS", 2.0, 32}}) {
        std::array<double, 3> error{};
        for (int j = 0; j < 3; ++j)
            error[j] = norm(Vector(finalR(name, steps << j) - reference));
        EXPECT_NEAR(std::log2(error[0] / error[1]), order, 0.2) << name;
        EXPECT_NEAR(std::log2(error[1] / error[2]), order, 0.2) << name;
    }
}

// In a uniform B the held self field is the exact field: P rotates about B_z with
// Omega = q c^2 B / (gamma M), clockwise for q B_z > 0, and P_z stays. RK4's step factor for a
// rotation differs from exp(-i Omega dt) by (Omega dt)^5 / 120, so after n steps P is off by about
// n (Omega dt)^5 / 120 |P_perp|, 1e-7 |P_perp| here; the bound allows twice that.
TEST_F(NumericalIntegratorTest, Rk4RotatesInAUniformHeldMagneticField) {
    const double dt       = 5e-10;  // about 0.05 rad per step in 1 T
    const SelfField field = {.b0 = Vector(0.0, 0.0, 1.0)};
    const int steps       = 50;
    load(protons, dt);
    const State end = run("RK4", field, steps).back();
    for (size_t i = 0; i < protons.size(); ++i) {
        const Vector& p    = protons[i][1];
        const double angle = -charge_m * Physics::c * Physics::c * field.b0(2)
                             / (std::sqrt(1 + dot(p, p)) * mass_m) * dt * steps;
        const Vector exact(
                p(0) * std::cos(angle) - p(1) * std::sin(angle),
                p(0) * std::sin(angle) + p(1) * std::cos(angle), p(2));
        const double perp  = std::hypot(p(0), p(1));
        const double theta = std::abs(angle) / steps;
        EXPECT_LE(norm(Vector(end[i][1] - exact)), 2 * steps * std::pow(theta, 5) / 120 * perp)
                << i;
        EXPECT_EQ(end[i][1](2), p(2)) << i;
    }
}

// At t = 1.7 ns and dt = 0.9 ns, (t + dt) - dt differs from t by 2e-25 s.
TEST_F(NumericalIntegratorTest, ReferenceStepIsTheBunchStepInACavity) {
    placeCavity();
    expectReferenceStepIsBunchStep(
            {Vector(1e-3, -2e-3, 0.0), Vector(0.02, -0.01, 0.1)}, 1.7e-9, 0.9e-9, -0.5);
}

TEST_F(NumericalIntegratorTest, ReferenceStepIsTheBunchStepInAQuadrupole) {
    placeQuadrupole(10.0);
    expectReferenceStepIsBunchStep(
            {Vector(1e-3, 5e-4, 0.0), Vector(0.01, 0.0, 0.1)}, 1.7e-9, 0.9e-9, -0.2);
}

TEST_F(NumericalIntegratorTest, UnknownNameThrows) {
    EXPECT_THROW(run("LF2", SelfField{}, 1), OpalException);
}

// For a drift the start is r - c duration dt_i beta with each particle's own dt_i and the same
// momentum; the coefficient and the difference round by a few eps (|r| + c duration dt_i |beta|).
// A particle at rest starts where it ends. Start views replace both. The times after the kick and
// the times since the momentum are exact here, since duration and f are powers of two; before the
// kick, the time differs from t_b + f dt_i / 2 by the rounding of the step end.
TEST_F(NumericalIntegratorTest, StraightPathGivesStartAndTime) {
    State ends = protons;
    ends.push_back({Vector(1e-3, 2e-3, 3e-3), Vector(0.0)});
    const std::vector<double> dts{1e-10, 4e-11, 2.5e-10, 7e-11, 1e-10};
    const size_t n = ends.size();
    Kokkos::View<Vector*> R("R", n), P("P", n), startR("startR", n), startP("startP", n);
    Kokkos::View<double*> dt("dt", n);
    const auto hostR      = Kokkos::create_mirror_view(R);
    const auto hostP      = Kokkos::create_mirror_view(P);
    const auto hostStartR = Kokkos::create_mirror_view(startR);
    const auto hostStartP = Kokkos::create_mirror_view(startP);
    const auto hostDt     = Kokkos::create_mirror_view(dt);
    State given(n);
    for (size_t i = 0; i < n; ++i) {
        hostR(i)      = ends[i][0];
        hostP(i)      = ends[i][1];
        hostDt(i)     = dts[i];
        given[i]      = {Vector(0.1 * i, -0.2, 0.3), Vector(0.01, 0.02 * i, -0.03)};
        hostStartR(i) = given[i][0];
        hostStartP(i) = given[i][1];
    }
    Kokkos::deep_copy(R, hostR);
    Kokkos::deep_copy(P, hostP);
    Kokkos::deep_copy(startR, hostStartR);
    Kokkos::deep_copy(startP, hostStartP);
    Kokkos::deep_copy(dt, hostDt);

    StraightPath path;
    path.stepEnd    = 3e-9;
    path.duration   = 0.5;
    path.momentumAt = 1.0;

    const State drift = PlaneElement::startsOf(path, R, P, dt, n);
    for (size_t i = 0; i < n; ++i) {
        const Vector& r = ends[i][0];
        const Vector& p = ends[i][1];
        for (unsigned d = 0; d < 3; ++d) {
            const double length =
                    Physics::c * path.duration * dts[i] * p(d) / std::sqrt(1 + dot(p, p));
            EXPECT_NEAR(
                    drift[i][0](d), r(d) - length, 2 * eps * (std::abs(r(d)) + std::abs(length)))
                    << i << " " << d;
            EXPECT_EQ(drift[i][1](d), p(d)) << i << " " << d;
        }
    }
    expectSame({drift.back()}, {ends.back()});

    path.startR = startR;
    path.startP = startP;
    expectSame(PlaneElement::startsOf(path, R, P, dt, n), given);

    for (const double step : dts) {
        EXPECT_EQ(path.timeAt(0.0, step), path.stepEnd - 0.5 * step);
        EXPECT_EQ(path.timeAt(0.5, step), path.stepEnd - 0.25 * step);
        EXPECT_EQ(path.timeAt(1.0, step), path.stepEnd);
    }
    // Before the kick: a particle with the time step dt_i started at stepEnd - dt_i.
    path.remaining  = 0.5;
    path.momentumAt = 0.0;
    for (const double step : dts) {
        const double start = path.stepEnd - step;
        EXPECT_NEAR(path.timeAt(0.0, step), start, eps * path.stepEnd);
        EXPECT_NEAR(path.timeAt(0.5, step), start + 0.25 * step, eps * path.stepEnd);
        EXPECT_NEAR(path.timeAt(1.0, step), start + 0.5 * step, eps * path.stepEnd);
    }
}

// One step in a self field that kicks. BORIS and BORIS-PRESTEP hand over both half drifts, RK4
// its whole step with its start state. The start of a Boris segment is recomputed from its end:
// about ten roundings of eps/2 (|R| + c dt/2 |beta|) on the drift and on its undoing, so 4 eps
// bounds it; 0.55 eps is measured here.
TEST_F(NumericalIntegratorTest, PlaneElementsSeeEveryDrift) {
    const double t = 1.7e-9, dt = 1e-10;
    const SelfField field = {.e0 = Vector(2e6, 0.0, -1e6), .b0 = Vector(0.3, -0.2, 0.5)};
    const auto plane      = std::make_shared<PlaneElement>();
    place(plane, 0.0);
    for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
        SCOPED_TRACE(name);
        plane->calls.clear();
        load(protons, dt);
        bunch_m->setT(t);
        const State end = run(name, field, 1).back();
        ASSERT_NE(end[0][1](0), protons[0][1](0));
        const auto& calls = plane->calls;
        if (name == "RK4") {
            ASSERT_EQ(calls.size(), 1u);
            EXPECT_EQ(calls[0].path.stepEnd, t + dt);
            EXPECT_EQ(calls[0].path.remaining, 0.0);
            EXPECT_EQ(calls[0].path.momentumAt, 1.0);
            EXPECT_EQ(calls[0].path.duration, 1.0);
            EXPECT_TRUE(calls[0].path.startR.is_allocated());
            expectSame(calls[0].start, protons);
            expectSame(calls[0].end, end);
            continue;
        }
        ASSERT_EQ(calls.size(), 2u);
        EXPECT_EQ(calls[0].path.remaining, 0.5);
        EXPECT_EQ(calls[0].path.momentumAt, 0.0);
        EXPECT_EQ(calls[1].path.remaining, 0.0);
        EXPECT_EQ(calls[1].path.momentumAt, 1.0);
        for (const auto& call : calls) {
            EXPECT_EQ(call.path.stepEnd, t + dt);
            EXPECT_EQ(call.path.duration, 0.5);
            EXPECT_FALSE(call.path.startR.is_allocated());
        }
        expectNearAfterDrift(calls[0].start, protons, 0.5 * dt, 4);
        expectNearAfterDrift(calls[1].start, calls[0].end, 0.5 * dt, 4);
        for (size_t i = 0; i < protons.size(); ++i) {
            for (unsigned d = 0; d < 3; ++d) {
                EXPECT_EQ(calls[0].start[i][1](d), protons[i][1](d)) << i << " " << d;
                EXPECT_EQ(calls[1].start[i][1](d), end[i][1](d)) << i << " " << d;
            }
        }
        expectSame(calls[1].end, end);
    }
}

// Proves that at both plane tests of a Boris step E and B of the particles hold the fields the
// elements applied in this step: a cavity (E_z depends on the time) and a quadrupole (B depends
// on the position), at the positions of the first plane test and the middle of the step. The
// element frames are shifted along z only, so the fields are those of applyOnHost() within the
// rounding of z.
TEST_F(NumericalIntegratorTest, PlaneElementsSeeTheFieldsOfTheStep) {
    const double t = 1.7e-9, dt = 1e-10;
    placeCavity();
    placeQuadrupole(10.0);
    const auto plane = std::make_shared<PlaneElement>();
    place(plane, 0.0);
    for (const std::string name : {"BORIS", "BORIS-PRESTEP"}) {
        SCOPED_TRACE(name);
        plane->calls.clear();
        load(protons, dt);
        bunch_m->setT(t);
        run(name, SelfField{}, 1);
        const auto& calls = plane->calls;
        ASSERT_EQ(calls.size(), 2u);
        expectSame(calls[1].fields, calls[0].fields);
        for (size_t i = 0; i < protons.size(); ++i) {
            Vector E(0.0), B(0.0);
            beamline_m.applyOnHost(calls[0].end[i][0], t + 0.5 * dt, E, B);
            EXPECT_NE(E(2), 0.0) << i;
            for (unsigned d = 0; d < 3; ++d) {
                EXPECT_NEAR(calls[0].fields[i][0](d), E(d), 4 * eps * norm(E)) << i << " " << d;
                EXPECT_NEAR(calls[0].fields[i][1](d), B(d), 4 * eps * norm(B)) << i << " " << d;
            }
        }
        EXPECT_NE(calls[0].fields[0][1](1), 0.0);
    }
}

// A plane element adds 0.01 to P_x in the first half drift; the kick and the second half drift
// of both Boris schemes start from that momentum, as in the step done here by hand with
// BorisPusher. The two differ by the rounding of two half drifts done two ways, bounded by
// 8 eps (|R| + c dt |beta|), and of the kick, a few eps |P|; measured: 0.56 eps and 0. Without the
// change the end would be off by about 0.01 in P.
TEST_F(NumericalIntegratorTest, PlaneElementChangesAreSeenByTheRestOfTheStep) {
    const double dt = 1e-10, kick = 0.01;
    const SelfField field = {.e0 = Vector(2e6, 0.0, -1e6), .b0 = Vector(0.3, -0.2, 0.5)};
    const auto plane      = std::make_shared<PlaneElement>();
    plane->kick           = kick;
    place(plane, 0.0);

    const BorisPusher pusher;
    const auto halfDrift = [&](Vector& r, const Vector& p) {
        r += 0.5 * Physics::c * dt / std::sqrt(1 + dot(p, p)) * p;
    };
    State expected = protons;
    for (auto& [r, p] : expected) {
        halfDrift(r, p);
        p(0) += kick;
        pusher.kick(r, p, field.e0, field.b0, dt, mass_m, charge_m);
        halfDrift(r, p);
    }
    for (const std::string name : {"BORIS", "BORIS-PRESTEP"}) {
        SCOPED_TRACE(name);
        plane->calls.clear();
        load(protons, dt);
        const State end = run(name, field, 1).back();
        ASSERT_EQ(plane->calls.size(), 2u);
        expectNearAfterDrift(end, expected, dt, 8);
        for (size_t i = 0; i < protons.size(); ++i)
            for (unsigned d = 0; d < 3; ++d)
                EXPECT_NEAR(end[i][1](d), expected[i][1](d), 4 * eps * norm(expected[i][1]))
                        << i << " " << d;
    }
}

// One proton from the origin with P = (0, 0, 1) drifts 1.06 cm in the first half step of
// dt = 0.1 ns. An element in the middle of that segment lies behind the bunch box at its end but
// within c dt/2 = 1.5 cm of it, so it is still called; one 3 cm behind is not.
TEST_F(NumericalIntegratorTest, PlaneCandidatesCoverTheSegmentBehindTheBunch) {
    const double t = 1e-9, dt = 1e-10;
    const State start = {{Vector(0.0), Vector(0.0, 0.0, 1.0)}};
    const double end  = 0.5 * Physics::c * dt / std::sqrt(2.0);
    const auto near   = std::make_shared<PlaneElement>();
    const auto far    = std::make_shared<PlaneElement>();
    place(near, 0.5 * end);
    place(far, end - Physics::c * dt);
    load(start, dt);
    bunch_m->setT(t);
    run("BORIS", SelfField{}, 1);
    ASSERT_FALSE(near->calls.empty());
    EXPECT_EQ(near->calls[0].path.stepEnd, t + dt);
    EXPECT_EQ(near->calls[0].path.remaining, 0.5);
    EXPECT_TRUE(far->calls.empty());
}

// With an element without planes, a step of each scheme gives the R and P of the same step made
// of the public operations it consists of (PartBunch::pushParticles() and kickParticles(), the
// RK4 kernels), which do not call applyPlanes(), bit for bit; the element is never called.
TEST_F(NumericalIntegratorTest, LineWithoutPlaneElementsDoesNothingNew) {
    const double dt       = 1e-10;
    const SelfField field = {.e0 = Vector(2e6, 0.0, -1e6), .b0 = Vector(0.3, -0.2, 0.5)};
    const auto element    = std::make_shared<PlaneElement>();
    element->planes       = false;
    place(element, 0.0);
    for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
        SCOPED_TRACE(name);
        load(protons, dt);
        const State stepped = run(name, field, 1).back();

        load(protons, dt);
        pc().E = field.e0;
        pc().B = field.b0;
        if (name == "RK4") {
            SpaceChargeSolver solver(std::make_unique<PrescribedField>(pc(), field), 1);
            EmittingSamplers samplers;
            RungeKutta4 scheme(
                    {*bunch_m, beamline_m, solver, samplers, DirichletPlaneConfig{}, 0, false});
            scheme.holdSelfField();
            for (unsigned i = 0; i < 4; ++i) {
                if (i > 0) scheme.restoreSelfField();
                scheme.advanceStage(i);
            }
        } else {
            bunch_m->pushParticles();
            bunch_m->kickParticles();
            bunch_m->pushParticles();
        }
        expectSame(
                PlaneElement::hostState(pc().R.getView(), pc().P.getView(), pc().getLocalNum()),
                stepped);
    }
    EXPECT_TRUE(element->calls.empty());
}

TEST_F(NumericalIntegratorTest, InactiveContainerGetsNoPlaneCalls) {
    const auto plane = std::make_shared<PlaneElement>();
    place(plane, 0.0);
    load(protons, 1e-10);
    StraightPath path;
    path.stepEnd  = 1e-10;
    path.duration = 0.5;
    beamline_m.applyPlanes(*bunch_m, 0, path);
    EXPECT_EQ(plane->calls.size(), 1u);
    bunch_m->setPcAtSStop(0);
    beamline_m.applyPlanes(*bunch_m, 0, path);
    EXPECT_EQ(plane->calls.size(), 1u);
}

// Two plane elements, one nearer than the other along the reference's momentum, are called
// nearer first, whether the line lists it first or second.
TEST_F(NumericalIntegratorTest, PlaneElementsAreCalledInTheOrderTheyArePassed) {
    load(protons, 1e-10);
    pc().setRefPartR(Vector(0.0));
    pc().setRefPartP(Vector(0.0, 0.0, 1.0));
    StraightPath path;
    path.stepEnd  = 1e-10;
    path.duration = 0.5;
    for (const bool nearFirst : {false, true}) {
        SCOPED_TRACE(nearFirst);
        // The line sorts elements at the same position by name, so "A" is the first in it.
        const auto near = std::make_shared<PlaneElement>(nearFirst ? "A" : "B");
        const auto far  = std::make_shared<PlaneElement>(nearFirst ? "B" : "A");
        near->setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector(0.0, 0.0, 3e-3), Quaternion()));
        far->setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector(0.0, 0.0, 6e-3), Quaternion()));
        std::vector<std::string> order;
        OpalBeamline beamline;
        for (const auto& element : nearFirst ? std::vector{near, far} : std::vector{far, near}) {
            element->fixPosition();
            element->order = &order;
            beamline.addElement(element, *bunch_m);
        }
        beamline.placeElements();
        beamline.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
        EXPECT_EQ(beamline.applyPlanes(*bunch_m, 0, path), 0u);
        EXPECT_EQ(order, (std::vector<std::string>{near->getName(), far->getName()}));
    }
}

// A plane element marks particle 1 as lost in its first call: after one step of each scheme
// that particle is deleted and the other three are kept.
TEST_F(NumericalIntegratorTest, ParticleMarkedByAPlaneElementIsDeleted) {
    const auto plane = std::make_shared<PlaneElement>();
    plane->lose      = 1;
    place(plane, 0.0);
    for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
        SCOPED_TRACE(name);
        SetUp();  // a fresh bunch with all particles
        plane->calls.clear();
        load(protons, 1e-10);
        std::vector<int64_t> kept = ids();
        kept.erase(kept.begin() + 1);
        run(name, SelfField{}, 1);
        EXPECT_FALSE(plane->calls.empty());
        EXPECT_EQ(pc().getTotalNum(), protons.size() - 1);
        std::vector<int64_t> left = ids();
        std::sort(left.begin(), left.end());
        std::sort(kept.begin(), kept.end());
        EXPECT_EQ(left, kept);
    }
}

// A plane element that marks nothing deletes nothing: the step keeps every particle and gives
// the R and P of the same step with the element switched off, bit for bit.
TEST_F(NumericalIntegratorTest, PlaneElementThatMarksNothingDeletesNothing) {
    const auto plane = std::make_shared<PlaneElement>();
    place(plane, 0.0);
    for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
        SCOPED_TRACE(name);
        plane->planes = false;
        load(protons, 1e-10);
        const std::vector<int64_t> before = ids();
        const State without               = run(name, SelfField{}, 1).back();
        plane->planes                     = true;
        plane->calls.clear();
        load(protons, 1e-10);
        const State with = run(name, SelfField{}, 1).back();
        EXPECT_FALSE(plane->calls.empty());
        EXPECT_EQ(ids(), before);
        expectSame(with, without);
    }
}

// A uniform self field kicks between the two half drifts. Particle 0 passes the plane of a
// MONITOR in the first half drift and is recorded with the momentum it started with; particle 1
// passes in the second and is recorded with the momentum after the kick, its end momentum. The
// monitor's frame is the bunch frame, so both are bit for bit.
TEST_F(NumericalIntegratorTest, MonitorSeesTheKickBetweenTheHalfDrifts) {
    const double t = 1e-9, dt = 1e-10;
    const SelfField field = {.e0 = Vector(2e6, -1e6, 3e6), .b0 = Vector(0.1, 0.2, 0.3)};
    const Vector p(0.01, 0.0, 0.1);
    const double half  = 0.5 * Physics::c * dt * p(2) / std::sqrt(1 + dot(p, p));
    const State start  = {{Vector(0.0, 0.0, -0.5 * half), p}, {Vector(1e-3, 0.0, -1.5 * half), p}};
    const auto monitor = placeMonitor("M", 0.0);
    for (const std::string name : {"BORIS", "BORIS-PRESTEP"}) {
        SCOPED_TRACE(name);
        records(*monitor).clear();
        load(start, dt);
        bunch_m->setT(t);
        const State end      = run(name, field, 1).back();
        const auto& recorded = records(*monitor);
        ASSERT_EQ(recorded.size(), 2u);
        EXPECT_EQ(recorded[0].getId(), ids()[0]);
        EXPECT_EQ(recorded[1].getId(), ids()[1]);
        for (unsigned d = 0; d < 3; ++d) {
            ASSERT_NE(end[1][1](d), p(d)) << d;
            EXPECT_EQ(recorded[0].getP()(d), p(d)) << d;
            EXPECT_EQ(recorded[1].getP()(d), end[1][1](d)) << d;
        }
        EXPECT_GT(recorded[0].getTime(), t);
        EXPECT_LE(recorded[0].getTime(), t + 0.5 * dt);
        EXPECT_GT(recorded[1].getTime(), t + 0.5 * dt);
        EXPECT_LE(recorded[1].getTime(), t + dt);
    }
}

// Forty particles spread over 2 cm behind the plane, in a field that kicks; dt changes every
// step, between 0.6 and 1.4 times 0.1 ns. After 20 steps, at least 6 cm, every particle has
// passed the plane once and is recorded exactly once.
TEST_F(NumericalIntegratorTest, ChangedTimeStepLeavesNoGapAndNoDoubleCount) {
    const SelfField field = {.e0 = Vector(1e5, -2e5, 3e5), .b0 = Vector(0.0, 0.0, 0.2)};
    const size_t n        = 40;
    State start(n);
    for (size_t i = 0; i < n; ++i)
        start[i] = {
                Vector(1e-4 * i, -5e-5 * i, -0.02 * (i + 0.5) / n),
                Vector(1e-3 * std::sin(i), 0.0, 0.1)};
    const auto monitor = placeMonitor("M", 0.0);
    for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
        SCOPED_TRACE(name);
        records(*monitor).clear();
        load(start, 1e-10);
        bunch_m->setT(0.0);
        for (int step = 0; step < 20; ++step) {
            bunch_m->setTimeStep(1e-10 * (1.0 + 0.4 * std::sin(1.7 * step)));
            run(name, field, 1);
            bunch_m->incrementT();
        }
        std::map<int64_t, int> passages;
        for (const auto& record : records(*monitor))
            ++passages[record.getId()];
        EXPECT_EQ(passages.size(), n);
        for (const int64_t id : ids())
            EXPECT_EQ(passages[id], 1) << id;
    }
}

// Two MONITORs 0.3 and 0.7 of the first half drift from the particle's start, which is a
// straight line in every scheme without a field: both record the particle, at t + 0.15 dt and
// t + 0.35 dt, within the rounding of positions near 1e-3 m.
TEST_F(NumericalIntegratorTest, TwoMonitorsPassedInOneDrift) {
    const double t = 1e-9, dt = 1e-10;
    const Vector p(0.005, -0.002, 0.1);
    const double half = 0.5 * Physics::c * dt * p(2) / std::sqrt(1 + dot(p, p));
    const auto first  = placeMonitor("M1", 0.2 * half);
    const auto second = placeMonitor("M2", 0.6 * half);
    for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
        SCOPED_TRACE(name);
        records(*first).clear();
        records(*second).clear();
        load({{Vector(0.0, 0.0, -0.1 * half), p}}, dt);
        bunch_m->setT(t);
        run(name, SelfField{}, 1);
        ASSERT_EQ(records(*first).size(), 1u);
        ASSERT_EQ(records(*second).size(), 1u);
        const double t1 = records(*first)[0].getTime(), t2 = records(*second)[0].getTime();
        EXPECT_LT(t1, t2);
        EXPECT_NEAR(t1, t + 0.15 * dt, 16 * eps * t);
        EXPECT_NEAR(t2, t + 0.35 * dt, 16 * eps * t);
    }
}

// In a field that bends, RK4 hands over the straight line from the start state to the end state
// of its step. The monitor's frame is the bunch frame, so it records what is computed here: the
// point and the momentum at the fraction f of that line where it meets the plane, and t + f dt.
TEST_F(NumericalIntegratorTest, Rk4MonitorRecordsOnTheStraightLineOfTheStep) {
    const double t = 1e-9, dt = 1e-10;
    const SelfField field = {.e0 = Vector(2e6, 0.0, -1e6), .b0 = Vector(0.3, -0.2, 0.5)};
    const Vector r0(1e-3, 2e-3, -1e-3), p0(0.02, -0.01, 0.1);
    const auto monitor = placeMonitor("M", 0.0);
    load({{r0, p0}}, dt);
    bunch_m->setT(t);
    const auto [r1, p1] = run("RK4", field, 1).back()[0];
    ASSERT_EQ(records(*monitor).size(), 1u);
    const OpalParticle& record = records(*monitor)[0];

    const double f = -r0(2) / (r1(2) - r0(2));
    const Vector point(r0 + f * (r1 - r0)), momentum(p0 + f * (p1 - p0));
    EXPECT_EQ(record.getX(), point(0));
    EXPECT_EQ(record.getY(), point(1));
    EXPECT_EQ(record.getZ(), point(2));
    for (unsigned d = 0; d < 3; ++d)
        EXPECT_EQ(record.getP()(d), momentum(d)) << d;
    EXPECT_EQ(record.getTime(), t + dt - (1 - f) * dt);
}

// Several steps through a quadrupole, first without and then with a MONITOR inside it that
// every particle passes. The monitor's plane is at a z that is not a round number, so moving
// the bunch into its frame and back would change R. R and P are the same bit for bit.
TEST_F(NumericalIntegratorTest, MonitorsDoNotChangeTheTracking) {
    const double dt   = 1e-10;
    const int steps   = 8;
    const State start = {
            {Vector(1e-3, 0.0, -2e-3), Vector(0.01, 0.0, 0.1)},
            {Vector(0.0, -1e-3, -5e-3), Vector(0.0, 0.02, 0.1)},
            {Vector(2e-3, 1e-3, -1e-2), Vector(-0.01, 0.01, 0.2)}};
    const std::vector<std::string> names{"BORIS", "BORIS-PRESTEP", "RK4"};
    placeQuadrupole(10.0);
    std::vector<std::vector<State>> without;
    for (const auto& name : names) {
        load(start, dt);
        without.push_back(run(name, SelfField{}, steps));
    }

    const auto monitor = placeMonitor("M", 3.3e-3);
    for (size_t s = 0; s < names.size(); ++s) {
        SCOPED_TRACE(names[s]);
        records(*monitor).clear();
        load(start, dt);
        const std::vector<State> with = run(names[s], SelfField{}, steps);
        EXPECT_EQ(records(*monitor).size(), start.size());
        for (int step = 0; step < steps; ++step)
            expectSame(with[step], without[s][step]);
    }
}
