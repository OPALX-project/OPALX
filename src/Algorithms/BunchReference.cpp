//
// Class BunchReference
//   The reference particles of the containers of a bunch: their start, the reference pass of the
//   primary beam and their advance in each step.
//
#include "Algorithms/BunchReference.h"

#include "AbsBeamline/RFCavity.h"
#include "Algorithms/CavityAutophaser.h"
#include "Algorithms/GeneralElementMapping.h"
#include "Algorithms/MatchedBeam.h"
#include "Algorithms/PartData.h"
#include "Algorithms/StepSizeConfig.h"
#include "Distribution/EmittingSamplers.h"
#include "Elements/OpalBeamline.h"
#include "Moments/BeamMoments.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "SpaceCharge/KV/KvGradient.h"
#include "Steppers/BorisPusher.h"
#include "Steppers/NumericalIntegrator.h"
#include "Steppers/PhaseSpaceRate.h"
#include "Structure/BoundingBox.h"
#include "Utilities/OpalException.h"
#include "Utilities/Util.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>

extern Inform* gmsg;

using opalx::moments::Moment;

/// @brief Momentary reference particle state during reference pass (prev. Orbit Threading)
struct BunchReference::ReferenceParticle {
    /// Lab position (m).
    Vector_t<double, 3> position;

    /// Momentum (beta gamma).
    Vector_t<double, 3> momentum;

    /// Time (s).
    double time;

    /// Path length (m): the signed sum of the distances moved in the steps.
    double pathLength;
};

/// @brief Momentary state of the reference pass
struct BunchReference::ReferencePass {
    /// Mass and charge of the reference particle of the primary beam.
    const PartData& particle;

    /// A copy of the tracking schedule; checkElementLengths() moves it on to the segment of the
    /// reference.
    StepSizeConfig stepSizes;

    /// Lab box of all elements (GeneralElementMapping::getLabBounds()).
    BoundingBox labBounds;

    /// Path length (m) past which the pass may end: the last ZSTOP plus twice the bunch tail.
    double endPathLength;

    /// The copy of the reference particle that the pass moves.
    ReferenceParticle reference;

    /// The elements at the point half a drift ahead in the last step.
    ElementSet elements = {};

    /// The elements of the last forward step that ran the element length check and autophase.
    ElementSet checkedElements = {};

    /// Names of the elements the reference has passed in forward steps.
    std::set<std::string> visited = {};
};

namespace closed_orbit {
    /// Where a particle of the closed orbit search passed the entrance plane of an element.
    struct EntrancePass {
        /// The element.
        std::shared_ptr<ElementBase> element;
        /// How often the particle passed this element's plane in the turn so far, this pass
        /// included.
        unsigned pass;
        /// Position (m) and momentum (beta gamma) on the plane, in the frame of the element.
        track_reference::State state;
        /// Time since the start of the turn (s).
        double time;
        /// Path length since the start of the turn (m).
        double pathLength;
    };

    /// @brief One turn of a particle in the closed orbit search (BunchReference::trackOneTurn()).
    struct ParticleTurn {
        /// Why the particle did not complete the turn; empty if it did.
        std::string failure;
        /// Lab position and momentum on the launch plane at the end of the turn.
        track_reference::State end;
        /// Time of the turn (s).
        double time = 0.0;
        /// Path length of the turn (m).
        double pathLength = 0.0;
        /// The entrance planes the particle passed, in order; only if they were recorded.
        std::vector<EntrancePass> passes;
        /// The state at the start of every step; only with a SelfField.
        std::vector<track_reference::State> starts;
    };

    /**
     * @brief The self field of the matched beam in every step of a turn: linear from the closed
     *        orbit, on which it is 0, and constant during the step, as in tracking.
     */
    struct SelfField {
        /// The field across the beam in one step.
        struct Step {
            Vector_t<double, 3> centre;        ///< The closed orbit where the field is taken (m).
            Vector_t<double, 3> xAxis, yAxis;  ///< Two directions across the beam.
            opalx::spacecharge::KvGradient gradient;
        };

        /// Time (s) from the start of a step to where the scheme takes the self field
        /// (NumericalIntegrator::selfFieldFraction()).
        double drift = 0.0;
        /// One per step; empty: no field.
        std::vector<Step> steps;

        /// Position of a particle that starts a step at @p start where the field is taken.
        Vector_t<double, 3> position(const track_reference::State& start) const {
            return start.position
                   + (drift * Physics::c / Util::getGamma(start.momentum)) * start.momentum;
        }

        /// The electric field (V/m) in step @p n on a particle that starts it at @p start.
        Vector_t<double, 3> at(const size_t n, const track_reference::State& start) const {
            if (steps.empty()) return Vector_t<double, 3>(0.0);
            // A particle may need one more step than the closed orbit.
            const Step& step                 = steps[std::min(n, steps.size() - 1)];
            const Vector_t<double, 3> offset = position(start) - step.centre;
            const double x = dot(offset, step.xAxis), y = dot(offset, step.yAxis);
            return (step.gradient.xx * x + step.gradient.xy * y) * step.xAxis
                   + (step.gradient.xy * x + step.gradient.yy * y) * step.yAxis;
        }
    };
}  // namespace closed_orbit

namespace {
    using closed_orbit::Vector4;
    using closed_orbit::Vector6;

    /// A launch plane with its axes: x along the x axis of the LINE with its part along the
    /// normal removed, y the normal crossed with x.
    struct LaunchFrame {
        Vector_t<double, 3> origin, xAxis, yAxis, normal;
        /// The reference momentum p0 (beta gamma).
        double momentum;

        LaunchFrame(
                const track_reference::LaunchPlane& plane, const Vector_t<double, 3>& lineX,
                const double p0)
            : origin(plane.origin), normal(plane.normal), momentum(p0) {
            xAxis             = lineX - dot(lineX, normal) * normal;
            const double norm = euclidean_norm(xAxis);
            if (!(norm > 1e-6)) {
                throw OpalException(
                        "BunchReference::findClosedOrbits",
                        "The reference moves along the x axis of the LINE, so its launch plane "
                        "has no x axis.");
            }
            xAxis /= norm;
            yAxis = cross(normal, xAxis);
        }

        /// The particle at @p u with delta = dp/p0 = @p delta; empty if a^2 + b^2 is not below
        /// (1 + delta)^2.
        std::optional<track_reference::State> state(const Vector4& u, const double delta) const {
            const double along2 = (1.0 + delta) * (1.0 + delta) - u[1] * u[1] - u[3] * u[3];
            if (!(along2 > 0.0)) return std::nullopt;
            return track_reference::State{
                    origin + u[0] * xAxis + u[2] * yAxis,
                    momentum * (u[1] * xAxis + u[3] * yAxis + std::sqrt(along2) * normal)};
        }

        /// x, a, y, b, t, delta of @p state at time @p time (s).
        Vector6 coordinates(const track_reference::State& state, const double time) const {
            const Vector_t<double, 3> offset = state.position - origin;
            return {dot(offset, xAxis),
                    dot(state.momentum, xAxis) / momentum,
                    dot(offset, yAxis),
                    dot(state.momentum, yAxis) / momentum,
                    time,
                    euclidean_norm(state.momentum) / momentum - 1.0};
        }
    };

    /// x, a, y, b, t, delta of @p state, given in the frame of an element, at time @p time (s);
    /// @p momentum is p0 (beta gamma).
    Vector6 elementCoordinates(
            const track_reference::State& state, const double time, const double momentum) {
        return {state.position(0),
                state.momentum(0) / momentum,
                state.position(1),
                state.momentum(1) / momentum,
                time,
                euclidean_norm(state.momentum) / momentum - 1.0};
    }

    /// Log the closed orbit of container @p container.
    void logClosedOrbit(const size_t container, const closed_orbit::Result& result) {
        const closed_orbit::Vector4& u     = result.newton.orbit;
        const closed_orbit::Optics& optics = result.optics;
        std::ostringstream out;
        out.precision(10);
        out << "* Closed orbit of beam " << container << " on its launch plane: x = " << u[0]
            << " m, px/p0 = " << u[1] << ", y = " << u[2] << " m, py/p0 = " << u[3] << "; "
            << result.newton.iterations << " Newton iterations, T(u) - u at most "
            << result.newton.residual
            << (result.newton.converged
                        ? ""
                        : " (not 1e-10: no Newton step reduces it; the one-turn map is not "
                          "smooth, as with a field map that ends abruptly)")
            << ".\n"
            << "* One turn: " << result.turnTime << " s, " << result.circumference << " m, "
            << result.rows.size() - 2 << " entrance planes, relative momentum change "
            << result.momentumChange << ".\n"
            << "* One-turn matrix (x, px/p0, y, py/p0, t, delta):\n";
        for (const auto& row : result.rows.back().matrix) {
            out << "*  ";
            for (const double entry : row)
                out << " " << std::setw(18) << entry;
            out << "\n";
        }
        out << "* Tunes: x " << optics.tunes[0] << " (full " << optics.fullTunes[0] << "), y "
            << optics.tunes[1] << " (full " << optics.fullTunes[1] << "); "
            << (optics.stable ? "stable" : "unstable") << ", "
            << (optics.coupled ? "coupled" : "uncoupled") << ". Slip factor " << optics.slipFactor
            << ", momentum compaction " << optics.momentumCompaction << ".";
        *gmsg << level1 << out.str() << endl;
    }

    /// Log the matched beam of container @p container on its launch plane.
    /// @p tunes are the full tunes of the matched beam, with its self field.
    void logMatch(
            const size_t container, const closed_orbit::Match& match,
            const std::array<double, 2>& tunes, const bool hardEdges) {
        const closed_orbit::Matrix4& sigma = match.covariances.front();
        std::ostringstream out;
        out.precision(10);
        out << "* MATCH of beam " << container << ": normalised emittances " << match.emittances[0]
            << " and " << match.emittances[1] << " m rad, current " << match.current
            << " A, rms of dp/p0 " << match.deltaSpread << ".\n";
        if (match.current > 0.0) {
            out << "* Full tunes with the self field: x " << tunes[0] << ", y " << tunes[1]
                << "; without it: x " << match.bareTunes[0] << ", y " << match.bareTunes[1] << ". "
                << match.rounds << " rounds.\n";
        }
        out << "* The particles get these rms sizes on the launch plane, in place of those of "
               "their distribution: x "
            << std::sqrt(sigma[0][0]) << " m, px/p0 " << std::sqrt(sigma[1][1]) << ", y "
            << std::sqrt(sigma[2][2]) << " m, py/p0 " << std::sqrt(sigma[3][3]) << "; <x px/p0> "
            << sigma[0][1] << " m, <y py/p0> " << sigma[2][3] << " m.";
        if (hardEdges) {
            out << "\n* Fields of this ring end abruptly. Tracking does not end its steps there, "
                   "so the tracked sizes repeat only as well as DT resolves the edges.";
        }
        *gmsg << level1 << out.str() << endl;
    }

    /// Whether a field of an element of @p beamline ends abruptly.
    bool hasHardEdges(const OpalBeamline& beamline) {
        const auto elements = beamline.getElements();
        return std::any_of(elements.begin(), elements.end(), [](const auto& element) {
            return element->hasHardEdges();
        });
    }

    /// Speed (m/s) of a particle with momentum @p p (beta gamma).
    double speed(const Vector_t<double, 3>& p) {
        return Physics::c * euclidean_norm(p) / Util::getGamma(p);
    }

    /// A step of length h (s) from a state, h > 0.
    using Step = std::function<track_reference::State(const track_reference::State&, double)>;

    /// A step ends this far (m) before a hard field edge, and the next one starts this far
    /// behind it.
    constexpr double edgeGap = 1e-10;

    /**
     * @brief A step of length @p h (s) from @p start that is divided at every hard field edge it
     *        passes (ElementBase::hasHardEdges()), so that no part of it lies on both sides.
     *
     * Up to edgeGap before the edge the particle takes @p step, from there to edgeGap behind it
     * @p drift, then @p step again for the rest of @p h. The parts add up to @p h, so particles
     * that start together stay at a common time. Without an edge this is step(start, h).
     * @param step The step with the fields of the beamline.
     * @param drift The step without fields. The field missing over 2e-10 m changes neighbouring
     *        particles by the same amount, so it cancels in the transfer matrices.
     * @param tolerance Tolerance of closed_orbit::findPlaneCrossing() (m).
     */
    track_reference::State stepOverHardEdges(
            const OpalBeamline& beamline, const track_reference::State& start, const double h,
            const Step& step, const Step& drift, const double tolerance) {
        track_reference::State state = start;
        double rest                  = h;
        bool hit                     = false;
        // The edges passed in this step, by element and end (false: fieldBegin, true: fieldEnd).
        std::set<std::pair<const ElementBase*, bool>> passed;
        while (true) {
            // 1. The rest of the step without a division, and the first edge on it. The distance
            //    from an edge is counted along the motion: below 0 before it.
            track_reference::State next = step(state, rest);
            std::pair<const ElementBase*, bool> firstEdge{nullptr, false};
            double toEdge = rest, overEdge = 0.0;
            const auto [lower, upper] =
                    BoundingBox::getBoundingBox({state.position, next.position}).getCorners();
            for (const auto& element :
                 beamline.getElementMapping().query(lower, upper, CoordinateSystemTrafo())) {
                if (!element->hasHardEdges()) continue;
                const ElementRegions regions = element->getRegions();
                const CoordinateSystemTrafo toElement =
                        OpalBeamline::getCSTrafoLab2Element(element);
                const auto z = [&](const track_reference::State& at) {
                    return regions.toArcCoords(toElement.transformTo(at.position))(2);
                };
                const double zBefore = z(state), zAfter = z(next);
                const double sign = zAfter > zBefore ? 1.0 : -1.0;
                for (const bool end : {false, true}) {
                    const double edge   = end ? regions.fieldEnd : regions.fieldBegin;
                    const double before = sign * (zBefore - edge);
                    const double after  = sign * (zAfter - edge);
                    if (!(before < edgeGap && after > std::max(before, -edgeGap))
                        || passed.contains({element.get(), end})) {
                        continue;
                    }
                    // A particle already within edgeGap of the edge only takes the drift.
                    const double hEdge =
                            before < -edgeGap
                                    ? closed_orbit::findPlaneCrossing(
                                              [&](const double trial) {
                                                  return sign * (z(step(state, trial)) - edge)
                                                         + edgeGap;
                                              },
                                              rest, before + edgeGap, after + edgeGap, tolerance)
                                    : 0.0;
                    if (firstEdge.first && hEdge >= toEdge) continue;
                    firstEdge = {element.get(), end};
                    toEdge    = hEdge;
                    overEdge  = (edgeGap - std::max(before, -edgeGap)) * rest / (after - before);
                }
            }
            if (!firstEdge.first) {
                next.hitMaterial = next.hitMaterial || hit;
                return next;
            }

            // 2. To the edge and over it, then the rest from there.
            passed.insert(firstEdge);
            if (toEdge > 0.0) {
                state = step(state, toEdge);
                hit   = hit || state.hitMaterial;
                rest -= toEdge;
            }
            overEdge = std::min(overEdge, rest);
            if (overEdge > 0.0) {
                state = drift(state, overEdge);
                rest -= overEdge;
            }
            if (!(rest > 0.0)) {
                state.hitMaterial = hit;
                return state;
            }
        }
    }

    /**
     * @brief The starts (u, delta) of the 11 particles whose turn gives the transfer matrices:
     *        the closed orbit @p orbit (0), then +h and -h in x, a, y and b (1 + 2j and 2 + 2j),
     *        then +h and -h in delta (9 and 10), with h = closed_orbit::differenceStep.
     */
    std::vector<std::pair<Vector4, double>> matrixStarts(const Vector4& orbit) {
        const double h = closed_orbit::differenceStep;
        std::vector<std::pair<Vector4, double>> starts{{orbit, 0.0}};
        for (size_t j = 0; j < 4; ++j) {
            for (const double sign : {1.0, -1.0}) {
                Vector4 u = orbit;
                u[j] += sign * h;
                starts.emplace_back(u, 0.0);
            }
        }
        starts.emplace_back(orbit, h);
        starts.emplace_back(orbit, -h);
        return starts;
    }

    /**
     * @brief The transfer matrix to one plane from the coordinates @p z of the particles of
     *        matrixStarts() there, by central differences. A later start only shifts the times,
     *        because the fields are static, so the t column is the unit vector.
     */
    closed_orbit::Matrix6 transferMatrix(const std::vector<Vector6>& z) {
        const double h = closed_orbit::differenceStep;
        closed_orbit::Matrix6 r{};
        for (size_t i = 0; i < 6; ++i) {
            for (size_t j = 0; j < 4; ++j)
                r[i][j] = (z[1 + 2 * j][i] - z[2 + 2 * j][i]) / (2.0 * h);
            r[i][4] = i == 4 ? 1.0 : 0.0;
            r[i][5] = (z[9][i] - z[10][i]) / (2.0 * h);
        }
        return r;
    }

    /// The covariance of (x, a, y, b, delta) on the launch plane: @p periodic at fixed momentum,
    /// @p dispersion and the rms @p spread of delta.
    closed_orbit::Matrix<5> beamCovariance(
            const closed_orbit::Matrix4& periodic, const Vector4& dispersion, const double spread) {
        closed_orbit::Matrix<5> beam{};
        for (size_t i = 0; i < 4; ++i) {
            for (size_t j = 0; j < 4; ++j)
                beam[i][j] = periodic[i][j] + dispersion[i] * dispersion[j] * spread * spread;
            beam[i][4] = beam[4][i] = dispersion[i] * spread * spread;
        }
        beam[4][4] = spread * spread;
        return beam;
    }

    /**
     * @brief The self field in every step of a turn of a beam with the covariance @p beam on the
     *        launch plane.
     *
     * The positions of a particle at the start of step n are linear in its (x, a, y, b, delta) on
     * the launch plane. The particles of matrixStarts() give the matrix, by central differences,
     * and the matrix gives the covariance of the positions across the closed orbit in step n.
     * @param turns The turns of the particles of matrixStarts(), with their starts recorded.
     * @param drift SelfField::drift.
     */
    closed_orbit::SelfField selfFieldOf(
            const std::vector<closed_orbit::ParticleTurn>& turns,
            const closed_orbit::Matrix<5>& beam, const double current, const double charge,
            const double drift) {
        closed_orbit::SelfField field;
        field.drift       = drift;
        size_t stepsOfAll = turns.front().starts.size();
        for (const closed_orbit::ParticleTurn& turn : turns)
            stepsOfAll = std::min(stepsOfAll, turn.starts.size());
        for (size_t n = 0; n < stepsOfAll; ++n) {
            const Vector_t<double, 3>& momentum = turns[0].starts[n].momentum;
            const double p                      = euclidean_norm(momentum);

            // Two directions across the momentum, the first also across the lab axis that has
            // the largest angle with it.
            size_t axis = 0;
            for (const size_t d : {1, 2})
                if (std::abs(momentum(d)) < std::abs(momentum(axis))) axis = d;
            Vector_t<double, 3> lab(0.0);
            lab(axis) = 1.0;
            closed_orbit::SelfField::Step step;
            step.xAxis = cross(lab, momentum);
            step.xAxis /= euclidean_norm(step.xAxis);
            step.yAxis = cross(momentum, step.xAxis);
            step.yAxis /= p;

            step.centre = field.position(turns[0].starts[n]);
            std::array<double, 5> x, y;
            for (size_t j = 0; j < 5; ++j) {
                const Vector_t<double, 3> change = (field.position(turns[1 + 2 * j].starts[n])
                                                    - field.position(turns[2 + 2 * j].starts[n]))
                                                   / (2.0 * closed_orbit::differenceStep);
                x[j] = dot(change, step.xAxis);
                y[j] = dot(change, step.yAxis);
            }
            double xx = 0.0, xy = 0.0, yy = 0.0;
            for (size_t i = 0; i < 5; ++i)
                for (size_t j = 0; j < 5; ++j) {
                    xx += x[i] * beam[i][j] * x[j];
                    xy += x[i] * beam[i][j] * y[j];
                    yy += y[i] * beam[i][j] * y[j];
                }
            step.gradient = opalx::spacecharge::kvGradient(current, charge, p, xx, xy, yy);
            field.steps.push_back(step);
        }
        return field;
    }

    /**
     * @brief One row per plane the closed orbit passes in @p turns: the launch plane with the
     *        unit matrix, each entrance plane the closed orbit (turns[0]) passes, and the launch
     *        plane after one turn.
     *
     * The passes of the other particles are matched to those of the closed orbit by element and
     * pass number.
     * @param turns The turns of the particles of matrixStarts(), with their passes recorded.
     * @param orbit The closed orbit on the launch plane, for the first row.
     * @param beam "beam <index>", for the error message.
     * @throws OpalException If a particle passes an entrance plane that the closed orbit does
     *         not pass, or the other way round.
     */
    std::vector<closed_orbit::PlaneRow> transferMatrixRows(
            const std::vector<closed_orbit::ParticleTurn>& turns, const LaunchFrame& frame,
            const Vector4& orbit, const std::string& beam) {
        const auto mismatch = [&](const closed_orbit::EntrancePass& pass,
                                  const bool byClosedOrbit) {
            return OpalException(
                    "BunchReference::findClosedOrbits",
                    "Pass " + std::to_string(pass.pass) + " through the entrance of "
                            + pass.element->getName() + " is made by "
                            + (byClosedOrbit ? "the closed orbit of " + beam
                                                       + " but not by a particle 1e-6 off it"
                                             : "a particle 1e-6 off the closed orbit of " + beam
                                                       + " but not by it")
                            + ". An edge of the element is too close to the orbit.");
        };

        // The passes of each particle by element and pass number.
        using PassKey = std::pair<const ElementBase*, unsigned>;
        std::vector<std::map<PassKey, const closed_orbit::EntrancePass*>> passes(turns.size());
        for (size_t k = 0; k < turns.size(); ++k) {
            for (const closed_orbit::EntrancePass& pass : turns[k].passes) {
                passes[k][{pass.element.get(), pass.pass}] = &pass;
                if (k > 0 && !passes[0].contains({pass.element.get(), pass.pass})) {
                    throw mismatch(pass, false);
                }
            }
        }

        // A row from the coordinates of the 11 particles on one plane.
        const auto row = [](const std::string& name, const double pathLength, const double time,
                            const std::vector<Vector6>& z) {
            return closed_orbit::PlaneRow{
                    name,
                    pathLength,
                    time,
                    {z[0][0], z[0][1], z[0][2], z[0][3]},
                    transferMatrix(z)};
        };

        std::vector<closed_orbit::PlaneRow> rows;
        closed_orbit::PlaneRow launch{"LAUNCH", 0.0, 0.0, orbit, {}};
        for (size_t i = 0; i < 6; ++i)
            launch.matrix[i][i] = 1.0;
        rows.push_back(launch);
        for (const closed_orbit::EntrancePass& pass : turns[0].passes) {
            std::vector<Vector6> z;
            for (const auto& byKey : passes) {
                const auto found = byKey.find({pass.element.get(), pass.pass});
                if (found == byKey.end()) throw mismatch(pass, true);
                z.push_back(elementCoordinates(
                        found->second->state, found->second->time, frame.momentum));
            }
            rows.push_back(row(pass.element->getName(), pass.pathLength, pass.time, z));
        }
        std::vector<Vector6> z;
        for (const closed_orbit::ParticleTurn& turn : turns)
            z.push_back(frame.coordinates(turn.end, turn.time));
        rows.push_back(row("LAUNCH", turns[0].pathLength, turns[0].time, z));
        return rows;
    }

    /**
     * @brief Move the particles of @p pc rigidly with its reference onto the closed orbit
     *        @p closed on @p plane: r -> r* + Q (r - r0), with Q the smallest rotation from the
     *        plane normal to the closed orbit momentum. Only the reference-to-lab transform of
     *        @p pc changes, not the particle data; the reference takes the closed orbit position
     *        and momentum.
     */
    void moveOntoClosedOrbit(
            ParticleContainer_t& pc, const track_reference::LaunchPlane& plane,
            const track_reference::State& closed) {
        const CoordinateSystemTrafo move =
                CoordinateSystemTrafo(Vector_t<double, 3>(0.0) - closed.position, Quaternion())
                * CoordinateSystemTrafo(
                        Vector_t<double, 3>(0.0), getQuaternion(plane.normal, closed.momentum))
                * CoordinateSystemTrafo(plane.origin, Quaternion());
        pc.setToLabTrafo(move * pc.getToLabTrafo());
        pc.setRefPartR(closed.position);
        pc.setRefPartP(closed.momentum);
    }
}  // namespace

track_reference::FieldEvaluator track_reference::beamlineFields(OpalBeamline& beamline) {
    return [&beamline](
                   const Vector_t<double, 3>& r, const Vector_t<double, 3>&, double t,
                   Vector_t<double, 3>& electric, Vector_t<double, 3>& magnetic) {
        return beamline.applyOnHost(r, t, electric, magnetic);
    };
}

track_reference::PlaneEvaluator track_reference::beamlinePlanes(
        OpalBeamline& beamline, const PartData& particle, bool record) {
    // A copy of the particle, so the callback does not depend on the lifetime of the argument.
    return [&beamline, particle, record](const Segment& segment, State& end) {
        beamline.applyPlanesOnHost(particle, segment, end, record);
    };
}

BunchReference::BunchReference(
        PartBunch_t& bunch, OpalBeamline& beamline, const NumericalIntegrator& scheme,
        std::vector<std::optional<Vector_t<double, 3>>> beamReferenceMomenta, int autoPhase,
        bool closedLine)
    : bunch_m(bunch),
      beamline_m(beamline),
      scheme_m(scheme),
      beamReferenceMomenta_m(std::move(beamReferenceMomenta)),
      autoPhase_m(autoPhase),
      closedLine_m(closedLine),
      referencePassTimer_m(IpplTimings::getTimer("ReferencePass")) {}

void BunchReference::setInitialPoses(const EmittingSamplers& emittingSamplers) {
    Inform m("BunchReference::setInitialPoses");
    const auto& particleContainers      = bunch_m.getParticleContainers();
    CoordinateSystemTrafo beamlineToLab = beamline_m.getCSTrafoLab2Local().inverted();
    for (size_t ci = 0; ci < particleContainers.size(); ++ci) {
        const auto& pc = particleContainers[ci];
        if (!pc || bunch_m.isFollower(ci)) {
            continue;  // a decay daughter container takes its root's reference below
        }
        if (!pc->getReference()) {
            throw OpalException(
                    "BunchReference::setInitialPoses",
                    "Particle container has null PartData reference during lab-frame init.");
        }
        pc->setToLabTrafo(beamlineToLab);

        // Resolve the reference particle's pose in the beamline frame. Position and
        // momentum follow the same 3-tier rule: the bunch mean when particles already
        // exist; otherwise the input-specified emission offsets (R0, P0) reported by
        // the sampler; otherwise the design pose (lattice origin, beta*gamma along +z).
        Vector_t<double, 3> refR = 0.0;
        Vector_t<double, 3> refP = 0.0;
        if (pc->getTotalNum() > 0) {
            const auto moments =
                    opalx::moments::compute(*pc, Moment::MeanPosition | Moment::MeanMomentum);
            refR = moments.meanR();
            refP = moments.meanP();
        } else {
            // Empty container (e.g. an emitted distribution before its first emission):
            // the bunch mean is undefined, so take the emission offsets from the sampler.
            const auto offsets = emittingSamplers.initialReference(ci);

            // Position: emission offset R0, else the lattice origin.
            refR = offsets.position ? *offsets.position : Vector_t<double, 3>(0.0);

            // Momentum: emission offset P0, else the design beta*gamma along +z.
            if (offsets.momentum) {
                if (dot(*offsets.momentum, *offsets.momentum) <= 0.0) {
                    throw OpalException(
                            "BunchReference::setInitialPoses",
                            "Sampler-provided initial reference momentum is zero.");
                }
                refP = *offsets.momentum;
            } else {
                const PartData& pref = *pc->getReference();
                const double P0      = pref.getP() / pref.getM();  // beta*gamma from BEAM pc
                refP                 = Vector_t<double, 3>(0.0, 0.0, P0);
            }
        }

        // A file distribution with PC, ENERGY or GAMMA on BEAM takes that momentum along
        // REFDIRECTION. The mean of a wide angular spread is much shorter than the particle
        // momenta.
        if (ci < beamReferenceMomenta_m.size() && beamReferenceMomenta_m[ci]) {
            refP = *beamReferenceMomenta_m[ci];
        }

        pc->setRefPartR(beamlineToLab.transformTo(refR));
        pc->setRefPartP(beamlineToLab.rotateTo(refP));
    }

    m << level4
      << "Transformed reference particle position and momentum to lab frame (all containers)."
      << endl;
}

bool BunchReference::findStartPositions(
        double sStart, const StepSizeConfig& stepSizes,
        const std::function<void(double)>& selectTimeStep) {
    // Primary container (index 0) drives segment advances.
    auto primary = bunch_m.getParticleContainer(0);

    if (sStart <= primary->get_sPos()) {
        return false;
    }

    StepSizeConfig stepSizesCopy(stepSizes);

    double t = 0.0;
    bunch_m.setT(t);

    selectTimeStep(stepSizesCopy.getdT());

    const auto& containers = bunch_m.getParticleContainers();

    // The last, fractional step takes every reference to sTarget; the bunch time advances by the
    // primary's share.
    const auto applyLastStep = [&](double sTarget, double speed) {
        const double tauPrimary = (sTarget - primary->get_sPos()) / speed;
        bunch_m.setT(bunch_m.getT() + tauPrimary);
        for (size_t i = 0; i < containers.size(); ++i) {
            const auto& pc = containers[i];
            if (!pc || bunch_m.isFollower(i)) {
                continue;
            }
            Vector_t<double, 3> pv =
                    pc->getRefPartP() * Physics::c / Util::getGamma(pc->getRefPartP());
            double speed_i = euclidean_norm(pv);
            double tau_i   = (sTarget - pc->get_sPos()) / speed_i;
            pc->applyFractionalStep(tau_i, sStart);
        }
    };

    const PartData& primaryParticle =
            primary->requireReference("BunchReference::findStartPositions");
    while (true) {
        // The cavities at the point half a drift ahead of the primary reference, except those
        // whose autophase veto is set.
        const Vector_t<double, 3> primaryR = primary->getRefPartR();
        const Vector_t<double, 3> primaryP = primary->getRefPartP();
        autophaseCavities(
                beamline_m.getElements(halfDriftPoint(primaryR, primaryP, bunch_m.getdT())),
                primaryParticle, primaryR, primaryP, bunch_m.getT(), bunch_m.getdT(), false);

        t += bunch_m.getdT();
        bunch_m.setT(t);

        std::vector<Vector_t<double, 3>> oldRs(containers.size());
        for (size_t i = 0; i < containers.size(); ++i) {
            if (containers[i]) {
                oldRs[i] = containers[i]->getRefPartR();
            }
        }

        updateReferenceParticles(false);

        for (size_t i = 0; i < containers.size(); ++i) {
            if (!containers[i] || bunch_m.isFollower(i)) {
                continue;
            }
            Vector_t<double, 3> dR = containers[i]->getRefPartR() - oldRs[i];
            containers[i]->set_sPos(containers[i]->get_sPos() + euclidean_norm(dR));
        }

        Vector_t<double, 3> tmp =
                primary->getRefPartP() * Physics::c / Util::getGamma(primary->getRefPartP());
        double speed = euclidean_norm(tmp);

        if (primary->get_sPos() > stepSizesCopy.getSStop()) {
            ++stepSizesCopy;

            if (stepSizesCopy.reachedEnd()) {
                --stepSizesCopy;
                applyLastStep(stepSizesCopy.getSStop(), speed);
                break;
            }

            selectTimeStep(stepSizesCopy.getdT());
        }

        if (std::abs(primary->get_sPos() - sStart) <= 0.5 * bunch_m.getdT() * speed) {
            applyLastStep(sStart, speed);
            break;
        }
    }

    // An element the reference hits before the start does not end the run.
    hitElement_m = false;
    return true;
}

void BunchReference::setLaunchPlanes() {
    launchPlanes_m.clear();
    if (!closedLine_m) return;
    const size_t n = bunch_m.getNumParticleContainers();
    launchPlanes_m.resize(n);
    for (size_t i = 0; i < n; ++i) {
        const auto pc = bunch_m.getParticleContainer(i);
        if (!pc || bunch_m.isFollower(i)) {
            continue;  // a decay daughter container copies its root's turn count
        }
        launchPlanes_m[i].emplace(pc->getRefPartR(), pc->getRefPartP());
    }
}

std::vector<std::optional<closed_orbit::Result>> BunchReference::findClosedOrbits(
        const StepSizeConfig& stepSizes,
        const std::vector<std::optional<matched_beam::Request>>& matches) {
    if (!closedLine_m) {
        throw OpalException(
                "BunchReference::findClosedOrbits", "The closed orbit search needs a RING.");
    }
    const double dt = bunch_m.getdT();
    if (!(std::isfinite(dt) && dt > 0.0)) {
        throw OpalException(
                "BunchReference::findClosedOrbits", "The closed orbit search needs a positive DT.");
    }
    std::vector<std::optional<closed_orbit::Result>> results(bunch_m.getNumParticleContainers());
    for (size_t ci = 0; ci < results.size(); ++ci) {
        if (!bunch_m.getParticleContainer(ci) || bunch_m.isFollower(ci)
            || ci >= launchPlanes_m.size() || !launchPlanes_m[ci]) {
            continue;
        }
        results[ci] = findClosedOrbit(
                ci, *launchPlanes_m[ci], dt, stepSizes.getNumStepsFinestResolution(),
                ci < matches.size() ? matches[ci] : std::nullopt);
        // The same plane through the closed orbit point, so the reference starts on it exactly
        // and its first step does not count as a turn.
        const Vector_t<double, 3> normal = launchPlanes_m[ci]->normal;
        launchPlanes_m[ci].emplace(bunch_m.getParticleContainer(ci)->getRefPartR(), normal);
    }
    return results;
}

closed_orbit::Result BunchReference::findClosedOrbit(
        const size_t container, const track_reference::LaunchPlane& plane, const double dt,
        const unsigned long long stepLimit, const std::optional<matched_beam::Request>& request) {
    const std::string where = "BunchReference::findClosedOrbits";
    const std::string beam  = "beam " + std::to_string(container);

    // 1. The beam, its reference particle and the axes of its launch plane. The x axis of the
    //    plane is the x axis of the LINE with its part along the plane normal removed.
    ParticleContainer_t& pc         = *bunch_m.getParticleContainer(container);
    const PartData& particle        = pc.requireReference(where);
    const double startTime          = bunch_m.getT();
    const double p0                 = euclidean_norm(pc.getRefPartP());
    const Vector_t<double, 3> lineX = beamline_m.getCSTrafoLab2Local().inverted().rotateTo(
            Vector_t<double, 3>({1.0, 0.0, 0.0}));
    const LaunchFrame frame(plane, lineX, p0);

    // 2. One turn of a particle that starts on the launch plane at u = (x, a, y, b) with
    //    delta = dp/p0. With record set, it records the entrance planes it passes.
    const auto turnOf = [&](const Vector4& u, const double delta, const bool record,
                            const closed_orbit::SelfField* selfField = nullptr) {
        const std::optional<track_reference::State> start = frame.state(u, delta);
        if (!start) {
            closed_orbit::ParticleTurn failed;
            failed.failure = "has a transverse momentum above its momentum";
            return failed;
        }
        return trackOneTurn(particle, plane, *start, startTime, dt, stepLimit, record, selfField);
    };

    // 3. The reference itself (u = 0) must complete one turn; Newton starts from it.
    const closed_orbit::ParticleTurn reference = turnOf({0.0, 0.0, 0.0, 0.0}, 0.0, false);
    if (!reference.failure.empty()) {
        throw OpalException(
                where, "The reference particle of " + beam + " " + reference.failure
                               + ", so it has no closed orbit.");
    }

    // 4. The closed orbit u* with T(u*) = u*, by Newton's method on the one-turn map T, which
    //    gives u -> the (x, a, y, b) of the particle after one turn.
    closed_orbit::Result result;
    result.momentum = p0;
    try {
        result.newton = closed_orbit::findFixedPoint(
                [&](const Vector4& u) -> std::optional<Vector4> {
                    const closed_orbit::ParticleTurn turn = turnOf(u, 0.0, false);
                    if (!turn.failure.empty()) return std::nullopt;
                    const Vector6 z = frame.coordinates(turn.end, turn.time);
                    return Vector4{z[0], z[1], z[2], z[3]};
                },
                {0.0, 0.0, 0.0, 0.0});
    } catch (const OpalException& error) {
        throw OpalException(where, "Closed orbit of " + beam + ": " + error.what());
    }

    const auto trackOptics = [&](const closed_orbit::SelfField* selfField) {
        // 5. One more turn of the closed orbit and of 10 particles 1e-6 off it in x, a, y, b and
        //    delta (matrixStarts()). Each records where it passes the entrance plane of an
        //    element. The self field is 0 on the closed orbit, so the orbit stays the same.
        std::vector<closed_orbit::ParticleTurn> turns;
        for (const auto& [u, delta] : matrixStarts(result.newton.orbit)) {
            turns.push_back(turnOf(u, delta, true, selfField));
            if (!turns.back().failure.empty()) {
                throw OpalException(
                        where, "A particle 1e-6 off the closed orbit of " + beam
                                       + (selfField && !selfField->steps.empty()
                                                  ? ", with the self field of MATCH, "
                                                  : " ")
                                       + turns.back().failure + ".");
            }
        }

        // 6. The transfer matrix from the launch plane to each plane, from the differences
        //    between these 11 particles there; the turn of the closed orbit gives the turn time,
        //    path length and momentum change.
        result.rows           = transferMatrixRows(turns, frame, result.newton.orbit, beam);
        result.turnTime       = turns[0].time;
        result.circumference  = turns[0].pathLength;
        result.momentumChange = frame.coordinates(turns[0].end, turns[0].time)[5];

        // 7. Tunes, beta, alpha, phase advance, dispersion and slip factor from the matrices.
        std::vector<closed_orbit::Matrix6> matrices;
        for (const closed_orbit::PlaneRow& row : result.rows)
            matrices.push_back(row.matrix);
        result.optics =
                closed_orbit::computeOptics(matrices, result.turnTime, std::sqrt(1.0 + p0 * p0));
        return turns;
    };
    // Without the self field. With a current, the particles also record their steps for it.
    const bool withCurrent = request && request->current > 0.0;
    closed_orbit::SelfField selfField;
    selfField.drift = scheme_m.selfFieldFraction() * dt;
    auto turns      = trackOptics(withCurrent ? &selfField : nullptr);

    // 8. Move the beam with its reference onto the closed orbit, and log the result.
    moveOntoClosedOrbit(pc, plane, *frame.state(result.newton.orbit, 0.0));
    logClosedOrbit(container, result);

    // 9. BEAM MATCH: the covariance on the launch plane that repeats after each turn.
    if (!request) return result;
    closed_orbit::Match match;
    match.emittances  = request->emittances;
    match.current     = request->current;
    match.bareTunes   = result.optics.fullTunes;
    const auto spread = opalx::moments::compute(pc, Moment::Spread).covariance(5, 5);
    match.deltaSpread = std::sqrt(std::max(0.0, spread)) / p0;

    Vector_t<double, 3> electric(0.0), magnetic(0.0);
    beamline_m.applyOnHost(pc.getRefPartR(), startTime, electric, magnetic);
    const double solenoid = particle.getQ() * Physics::c * dot(magnetic, pc.getRefPartP())
                            / (p0 * p0 * particle.getM());
    const auto periodicOf = [&]() {
        return matched_beam::periodicCovariance(
                result.rows.back().matrix, result.optics,
                {match.emittances[0] / p0, match.emittances[1] / p0}, solenoid);
    };
    closed_orbit::Matrix4 periodic = periodicOf();

    // 10. With a current, the sizes and the self field depend on each other. Each round takes the
    //     self field of the last sizes and works out the sizes that repeat in it. The next round
    //     starts half way between the two.
    if (withCurrent) {
        if (result.optics.coupled) {
            throw OpalException(
                    where, "MATCH of " + beam
                                   + " with a CURRENT needs a ring that does not couple x and y.");
        }
        const auto covarianceNow = [&]() {
            return beamCovariance(
                    periodic, result.optics.planes.front().dispersion, match.deltaSpread);
        };
        closed_orbit::Matrix<5> covariance = covarianceNow();
        for (double change = 1.0; change >= matched_beam::sizeTolerance;) {
            if (match.rounds == matched_beam::maxRounds) {
                std::ostringstream error;
                error << "MATCH of " << beam << " found no beam sizes that repeat after "
                      << match.rounds << " rounds; the last one changed them by " << change
                      << " (relative).";
                throw OpalException(where, error.str());
            }
            ++match.rounds;
            selfField =
                    selfFieldOf(turns, covariance, match.current, particle.getQ(), selfField.drift);
            turns = trackOptics(&selfField);
            if (!result.optics.stable) {
                std::ostringstream error;
                error << "In round " << match.rounds << " of MATCH of " << beam
                      << ", the self field of " << match.current
                      << " A moves a tune onto an integer or half integer, where the ring is "
                         "unstable. MATCH finds no beam with a tune shift across it.";
                throw OpalException(where, error.str());
            }
            periodic                               = periodicOf();
            const closed_orbit::Matrix<5> repeated = covarianceNow();
            change                                 = 0.0;
            for (size_t i = 0; i < 5; ++i) {
                for (size_t j = 0; j < 5; ++j) {
                    if (i < 4 && j < 4) {
                        change = std::max(
                                change, std::abs(repeated[i][j] - covariance[i][j])
                                                / std::sqrt(repeated[i][i] * repeated[j][j]));
                    }
                    covariance[i][j] = 0.5 * (covariance[i][j] + repeated[i][j]);
                }
            }
        }
    }

    // 11. The sizes at every plane, and the particles with those on the launch plane.
    for (size_t k = 0; k < result.rows.size(); ++k) {
        match.covariances.push_back(
                matched_beam::covarianceAt(
                        result.rows[k].matrix, periodic, result.optics.planes[k].dispersion,
                        match.deltaSpread));
    }
    setMatchedSizes(
            pc, frame.xAxis, frame.yAxis, periodic, result.optics.planes.front().dispersion);
    logMatch(container, match, result.optics.fullTunes, hasHardEdges(beamline_m));
    result.match = std::move(match);
    return result;
}

void BunchReference::setMatchedSizes(
        ParticleContainer_t& pc, const Vector_t<double, 3>& xAxis, const Vector_t<double, 3>& yAxis,
        const closed_orbit::Matrix4& periodic, const closed_orbit::Vector4& d) const {
    const PartData& particle           = pc.requireReference("BunchReference::setMatchedSizes");
    const Vector_t<double, 3> position = pc.getRefPartR();
    const Vector_t<double, 3> momentum = pc.getRefPartP();
    const double p0                    = euclidean_norm(momentum);

    // 1. The change of the momentum per path length on the closed orbit 1 nm behind and 1 nm
    //    ahead of the launch plane, which may be the edge of a magnet.
    const auto forceAtOrbit = [&](const double ahead) {
        Vector_t<double, 3> electric(0.0), magnetic(0.0);
        beamline_m.applyOnHost(
                position + (ahead / p0) * momentum, bunch_m.getT(), electric, magnetic);
        const PhaseSpaceRate rate =
                phaseSpaceRate(momentum, electric, magnetic, particle.getQ(), particle.getM());
        return pc.getToLabTrafo().rotateFrom(Vector_t<double, 3>(rate.dP / speed(momentum)));
    };
    const Vector_t<double, 3> behind = forceAtOrbit(-1e-9), ahead = forceAtOrbit(1e-9);

    // 2. From the axes of the launch plane to those of the reference frame, which may be turned
    //    about the orbit: x' = c x + s y, y' = -s x + c y, and the same for a and b.
    const Vector_t<double, 3> pcAxis =
            pc.getToLabTrafo().rotateTo(Vector_t<double, 3>({1.0, 0.0, 0.0}));
    const double norm = std::hypot(dot(pcAxis, xAxis), dot(pcAxis, yAxis));
    const double c = dot(pcAxis, xAxis) / norm, s = dot(pcAxis, yAxis) / norm;
    closed_orbit::Matrix6 turn{};
    for (size_t i = 0; i < 2; ++i) {
        turn[i][i] = turn[i + 2][i + 2] = c;
        turn[i][i + 2]                  = s;
        turn[i + 2][i]                  = -s;
    }
    const Vector4 dispersion{
            c * d[0] + s * d[2], c * d[1] + s * d[3], -s * d[0] + c * d[2], -s * d[1] + c * d[3]};

    // 3. The particles.
    matched_beam::matchParticles(
            pc, matched_beam::covarianceAt(turn, periodic, dispersion, 0.0), dispersion, p0,
            {{behind(0), behind(1)}, {ahead(0), ahead(1)}});
}

closed_orbit::ParticleTurn BunchReference::trackOneTurn(
        const PartData& particle, const track_reference::LaunchPlane& plane,
        const track_reference::State& start, const double startTime, const double dt,
        const unsigned long long stepLimit, const bool recordPasses,
        const closed_orbit::SelfField* selfField) const {
    // 1. The step of the turn: the reference step of the scheme with every field taken at the
    //    start time, and the self field of the step (2a). The elements with planes are not
    //    called. The end time handed to the step only has to be finite: the fields do not read
    //    it.
    Vector_t<double, 3> selfElectric(0.0);
    const track_reference::FieldEvaluator frozen =
            [this, startTime, &selfElectric](
                    const Vector_t<double, 3>& r, const Vector_t<double, 3>&, double,
                    Vector_t<double, 3>& electric, Vector_t<double, 3>& magnetic) {
                const bool outside = beamline_m.applyOnHost(r, startTime, electric, magnetic);
                electric += selfElectric;
                return outside;
            };
    const Step wholeStep = [&](const track_reference::State& from, const double h) {
        return scheme_m.advanceReference(
                from, h, startTime + h, particle.getM(), particle.getQ(), frozen);
    };
    const Step drift = [&](const track_reference::State& from, const double h) {
        return scheme_m.advanceReference(
                from, h, startTime + h, particle.getM(), particle.getQ(),
                [](const Vector_t<double, 3>&, const Vector_t<double, 3>&, double,
                   Vector_t<double, 3>&, Vector_t<double, 3>&) {
                    return false;
                });
    };
    // The step is divided at the hard field edges. Otherwise the one-turn map would jump where
    // one more step falls into a magnet, and the search would find no closed orbit.
    const bool hardEdges = hasHardEdges(beamline_m);
    const auto step      = [&](const track_reference::State& from, const double h) {
        return hardEdges
                            ? stepOverHardEdges(beamline_m, from, h, wholeStep, drift, landingTolerance)
                            : wholeStep(from, h);
    };
    // A plane within this distance (m) of the start or the end of the turn is the launch plane.
    constexpr double launchPlaneMargin = 1e-9;

    // 2. Step until the particle passes the launch plane forward again.
    closed_orbit::ParticleTurn turn;
    std::map<const ElementBase*, unsigned> passCounts;
    track_reference::State state = start;
    for (unsigned long long n = 0; n < stepLimit; ++n) {
        // 2a. A full step of dt. The particle starts on the launch plane, so a pass in the
        //     first step does not count.
        if (selfField) {
            turn.starts.push_back(state);
            selfElectric = selfField->at(n, state);
        }
        track_reference::State next = step(state, dt);
        double h                    = dt;
        const bool returned =
                n > 0 && plane.passedForward(state.position, next.position, next.momentum);

        // 2b. Back at the launch plane: shorten the step so that it ends on the plane.
        if (returned) {
            h = closed_orbit::findPlaneCrossing(
                    [&](const double trial) {
                        return plane.distance(step(state, trial).position);
                    },
                    dt, plane.distance(state.position), plane.distance(next.position),
                    landingTolerance);
            next = step(state, h);
        }

        // 2c. A particle that hits an element does not complete the turn.
        if (next.hitMaterial) {
            std::ostringstream failure;
            failure << "hits an element at " << next.position << " m";
            turn.failure = failure.str();
            return turn;
        }

        // 2d. Record the entrance planes the step passes.
        if (recordPasses) {
            // The elements whose box touches the step and whose entrance plane z = 0 the step
            // passes forward: z < 0 before, z >= 0 after, momentum along +z after. A plane at
            // the start or the end of the turn is the launch plane itself and is left out.
            const auto [lower, upper] =
                    BoundingBox::getBoundingBox({state.position, next.position}).getCorners();
            std::vector<std::shared_ptr<ElementBase>> passed;
            for (const auto& element :
                 beamline_m.getElementMapping().query(lower, upper, CoordinateSystemTrafo())) {
                const CoordinateSystemTrafo toElement =
                        OpalBeamline::getCSTrafoLab2Element(element);
                const double zBefore = toElement.transformTo(state.position)(2);
                const double zAfter  = toElement.transformTo(next.position)(2);
                if (!(zBefore < 0.0 && zAfter >= 0.0
                      && toElement.rotateTo(next.momentum)(2) > 0.0)) {
                    continue;
                }
                if ((n == 0 && -zBefore < launchPlaneMargin)
                    || (returned && zAfter < launchPlaneMargin)) {
                    continue;
                }
                passed.push_back(element);
            }

            // In the order the step passes them: land a trial step on each plane and record
            // the state there in the frame of the element, with the time and path length.
            OpalBeamline::sortByPassing(passed, state.position, next.position - state.position);
            for (const auto& element : passed) {
                const CoordinateSystemTrafo toElement =
                        OpalBeamline::getCSTrafoLab2Element(element);
                const auto z = [&](const Vector_t<double, 3>& r) {
                    return toElement.transformTo(r)(2);
                };
                const double hPass = closed_orbit::findPlaneCrossing(
                        [&](const double trial) {
                            return z(step(state, trial).position);
                        },
                        h, z(state.position), z(next.position), landingTolerance);
                const track_reference::State at = step(state, hPass);
                turn.passes.push_back(
                        {element,
                         ++passCounts[element.get()],
                         {toElement.transformTo(at.position), toElement.rotateTo(at.momentum)},
                         turn.time + hPass,
                         turn.pathLength
                                 + 0.5 * hPass * (speed(state.momentum) + speed(at.momentum))});
            }
        }

        // 2e. Take the step: path length from the speeds at both ends, and time.
        turn.pathLength += 0.5 * h * (speed(state.momentum) + speed(next.momentum));
        turn.time += h;
        state = next;

        // 2f. The turn ends on the launch plane. The momentum must not have changed by more
        //     than 1e-6 relative, as it would in a cavity at its frozen phase.
        if (returned) {
            const double change =
                    euclidean_norm(state.momentum) / euclidean_norm(start.momentum) - 1.0;
            if (std::abs(change) > 1e-6) {
                std::ostringstream failure;
                failure << "changes its momentum by " << change
                        << " (relative) in one turn; the search needs fields that do not change "
                           "the energy over a turn";
                turn.failure = failure.str();
                return turn;
            }
            turn.end = state;
            return turn;
        }
    }

    // 3. No return to the launch plane within the step limit.
    turn.failure = "does not return to its launch plane in " + std::to_string(stepLimit) + " steps";
    return turn;
}

void BunchReference::referencePass(const StepSizeConfig& stepSizes, const double minTimeStep) {
    Inform m("BunchReference::referencePass");

    // Global spatial bounds: union over all containers
    Vector_t<double, 3> rmin(0.0), rmax(0.0);
    if (bunch_m.getTotalNumAllContainers() > 0) {
        std::vector<const ParticleContainer_t*> containers;
        for (const auto& pc : bunch_m.getParticleContainers()) {
            if (pc) {
                containers.push_back(pc.get());
            }
        }
        // Empty containers contribute nothing; without any particle the box is a point at the
        // origin.
        const auto bounds = opalx::moments::compute(containers, Moment::Bounds);
        rmin              = bounds.minR();
        rmax              = bounds.maxR();
        m << level4 << "Initial bunch bounds:\n"
          << "  rmin = " << rmin << "\n"
          << "  rmax = " << rmax << endl;
    }

    printInitialContainerRefs(m);

    IpplTimings::startTimer(referencePassTimer_m);

    // The primary beam is the first container with a reference that is not a decay daughter
    // container.
    const auto& containers = bunch_m.getParticleContainers();
    size_t ci              = 0;
    while (ci < containers.size()
           && (!containers[ci] || !containers[ci]->getReference() || bunch_m.isFollower(ci))) {
        ++ci;
    }
    if (ci < containers.size()) {
        if (!(std::isfinite(minTimeStep) && minTimeStep > 0.0)) {
            throw OpalException(
                    "BunchReference::referencePass", "The reference pass needs a positive DT.");
        }
        const ParticleContainer_t& pc = *containers[ci];
        const std::optional<track_reference::LaunchPlane> launchPlane =
                ci < launchPlanes_m.size() ? launchPlanes_m[ci] : std::nullopt;
        const double bunchTail = std::max(0.0, -rmin(2));
        const ReferenceParticle start{
                pc.getRefPartR(), pc.getRefPartP(), bunch_m.getT(), pc.get_sPos()};
        ReferencePass pass{
                *pc.getReference(), stepSizes, beamline_m.getElementMapping().getLabBounds(),
                stepSizes.getFinalSStop() + 2.0 * bunchTail, start};

        // Step back over the bunch tail, so that the checks also cover it.
        const double tail = std::min(start.pathLength, bunchTail);
        while (std::abs(start.pathLength - pass.reference.pathLength) < tail
               && passStep(pass, -minTimeStep)) {
        }

        const double startPathLength       = pass.reference.pathLength;
        const unsigned long long stepLimit = stepSizes.getNumStepsFinestResolution();
        unsigned long long steps           = 0;
        bool hitMaterial                   = false;
        // Behind the launch plane after the backward steps, the first forward pass through the
        // plane is the launch point itself.
        bool skipLaunchPoint = launchPlane && launchPlane->distance(pass.reference.position) < 0.0;
        bool returned        = false;
        do {
            const ReferenceParticle before = pass.reference;
            hitMaterial                    = !passStep(pass, minTimeStep);
            ++steps;
            if (!hitMaterial && launchPlane
                && launchPlane->passedForward(
                        before.position, pass.reference.position, pass.reference.momentum)) {
                if (skipLaunchPoint) {
                    skipLaunchPoint = false;
                } else {
                    returned = true;
                    logReturn(*launchPlane, start, before, pass.reference);
                }
            }
        } while (!hitMaterial && !returned && !reachedPassEnd(pass) && steps < stepLimit);

        *gmsg << level2 << "* Reference pass: path length " << startPathLength << " m to "
              << pass.reference.pathLength << " m in " << steps << " steps of " << minTimeStep
              << " s" << (hitMaterial ? "; stopped where the reference hit an element." : ".")
              << endl;
        if (launchPlane && !returned) {
            *gmsg << level1 << "* Reference pass: the reference did not return to its launch plane."
                  << endl;
        }
    }
    m << level4 << "Reference pass done." << endl;
    IpplTimings::stopTimer(referencePassTimer_m);
}

Vector_t<double, 3> BunchReference::halfDriftPoint(
        const Vector_t<double, 3>& position, const Vector_t<double, 3>& momentum, const double dt) {
    const double scale        = Physics::c * dt;
    Vector_t<double, 3> point = position / scale;
    BorisPusher().push(point, momentum, dt);
    return point * scale;
}

bool BunchReference::passStep(ReferencePass& pass, const double dt) const {
    ReferenceParticle& reference = pass.reference;
    // The Boris step samples the fields half a drift ahead; the checks use the elements there.
    const Vector_t<double, 3> midpoint = halfDriftPoint(reference.position, reference.momentum, dt);
    pass.elements                      = beamline_m.getElements(midpoint);
    if (dt > 0.0 && pass.elements != pass.checkedElements) {
        checkElementLengths(pass);
        if (autoPhase_m != 0) {
            // Each cavity once, when the reference first reaches it.
            ElementSet reached;
            for (const auto& element : pass.elements) {
                if (!pass.visited.contains(element->getName())) reached.insert(element);
            }
            autophaseCavities(
                    reached, pass.particle, reference.position, reference.momentum, reference.time,
                    dt, true);
        }
        pass.checkedElements = pass.elements;
    }

    const double beta = euclidean_norm(reference.momentum) / Util::getGamma(reference.momentum);
    const track_reference::State end = referenceStep(
            pass.particle, {reference.position, reference.momentum}, dt, reference.time + dt,
            false);
    beamline_m.getElementMapping().checkReferencePoint(
            midpoint, reference.pathLength + 0.5 * Physics::c * dt * beta);
    if (end.hitMaterial) return false;

    // The distance moved: half the step at the speed of each end.
    const double betaEnd = euclidean_norm(end.momentum) / Util::getGamma(end.momentum);
    reference.pathLength += 0.5 * Physics::c * dt * (beta + betaEnd);
    reference.position = end.position;
    reference.momentum = end.momentum;
    reference.time += dt;
    if (dt > 0.0) {
        for (const auto& element : pass.elements) {
            pass.visited.insert(element->getName());
        }
    }
    return true;
}

void BunchReference::checkElementLengths(ReferencePass& pass) {
    StepSizeConfig& stepSizes = pass.stepSizes;
    while (!stepSizes.reachedEnd() && pass.reference.pathLength > stepSizes.getSStop()) {
        ++stepSizes;
    }
    if (stepSizes.reachedEnd()) return;

    const Vector_t<double, 3>& momentum = pass.reference.momentum;
    const double driftLength = Physics::c * std::abs(stepSizes.getdT()) * euclidean_norm(momentum)
                               / Util::getGamma(momentum);
    for (const auto& element : pass.elements) {
        double fieldBegin = 0.0;
        double fieldEnd   = 0.0;
        element->getFieldExtent(fieldBegin, fieldEnd);

        const double length = std::abs(fieldEnd - fieldBegin);
        const int numSteps  = element->getRequiredNumberOfTimeSteps();
        if (length < numSteps * driftLength) {
            throw OpalException(
                    "BunchReference::checkElementLengths",
                    "The time step is too long compared to the length of the\n"
                    "element '" + element->getName() + "'\n"
                    "The field-support extent of the element is: " + std::to_string(length)
                            + "\n"
                              "The distance the particles drift in "
                            + std::to_string(numSteps)
                            + " time step(s) is: " + std::to_string(numSteps * driftLength));
        }
    }
}

bool BunchReference::reachedPassEnd(const ReferencePass& pass) {
    if (!pass.elements.empty()) return false;
    if (pass.reference.pathLength >= pass.endPathLength) return true;
    return !pass.labBounds.isInside(pass.reference.position)
           && !pass.labBounds.isHitByRay(pass.reference.position, pass.reference.momentum);
}

void BunchReference::logReturn(
        const track_reference::LaunchPlane& plane, const ReferenceParticle& start,
        const ReferenceParticle& before, const ReferenceParticle& after) {
    const double behind   = plane.distance(before.position);
    const double fraction = behind / (behind - plane.distance(after.position));
    const Vector_t<double, 3> crossing =
            before.position + fraction * (after.position - before.position);
    const Vector_t<double, 3> momentum =
            before.momentum + fraction * (after.momentum - before.momentum);
    // From where the reference started on the plane, and in the direction it started; without a
    // closed orbit search that is the plane origin and normal.
    const Vector_t<double, 3> offset    = crossing - start.position;
    const Vector_t<double, 3> direction = start.momentum / euclidean_norm(start.momentum);
    const double along                  = dot(momentum, direction);
    const Vector_t<double, 3> across    = momentum - along * direction;
    const double pathLength = before.pathLength + fraction * (after.pathLength - before.pathLength)
                              - start.pathLength;
    const double time = before.time + fraction * (after.time - before.time) - start.time;
    *gmsg << level1 << "* Reference pass: the reference returned to its launch plane after "
          << pathLength << " m and " << time << " s, " << euclidean_norm(offset)
          << " m from the launch point, at " << std::atan2(euclidean_norm(across), along)
          << " rad to the start direction." << endl;
}

void BunchReference::advance() {
    Inform m("BunchReference::advance");
    if (bunch_m.getT() > 0.0) {
        updateReferenceParticles(true);
        updateRefToLabCSTrafo();
    }

    const auto& particleContainers = bunch_m.getParticleContainers();
    for (size_t i = 0; i < particleContainers.size(); ++i) {
        const auto& pc = particleContainers[i];
        if (!pc || !bunch_m.isPcActive(i)) {
            continue;
        }
        m << level4 << "Current path length (container " << i << ") is " << pc->get_sPos() << "."
          << endl;
    }
}

double BunchReference::stepToLaunchPlane(
        const double dt, const std::optional<unsigned long long> turns) const {
    if (!turns || launchPlanes_m.empty() || !launchPlanes_m[0] || !(dt > 0)) return dt;
    const auto pc = bunch_m.getParticleContainer(0);
    if (!pc || pc->getTurns() + 1 != *turns) return dt;

    // The last turn: from here on every rank ends in the reduction below.
    const track_reference::LaunchPlane& plane = *launchPlanes_m[0];
    const double time                         = bunch_m.getT();
    const double behind                       = plane.distance(pc->getRefPartR());
    double step                               = dt;
    // advance() moves the reference only while referenceMoves(0) and the bunch time after the
    // step is positive; the step can pass the plane only if it starts behind it, within c * dt.
    if (bunch_m.referenceMoves(0) && time + dt > 0 && behind < 0 && -behind <= Physics::c * dt) {
        const track_reference::State full = trialStep(dt);
        double ahead                      = plane.distance(full.position);
        if (plane.passedForward(pc->getRefPartR(), full.position, full.momentum)
            && ahead > landingTolerance) {
            // Halve the bracket (shorter, step]: a step of length shorter ends behind the plane,
            // one of length step on or ahead of it.
            double shorter = 0.0;
            for (int i = 0; i < 64 && ahead > landingTolerance; ++i) {
                const double h        = 0.5 * (shorter + step);
                const double distance = plane.distance(trialStep(h).position);
                if (distance >= 0) {
                    step  = h;
                    ahead = distance;
                } else {
                    shorter = h;
                }
            }
        }
    }
    ippl::Comm->allreduce(step, 1, std::less<double>());
    return step;
}

double BunchReference::stepToKineticEnergy(
        const double dt, const std::optional<double> kineticEnergy) const {
    if (!kineticEnergy || !(dt > 0)) return dt;
    const auto pc = bunch_m.getParticleContainer(0);
    // advance() moves the reference only while referenceMoves(0) and the bunch time after the
    // step is positive.
    if (!pc || !bunch_m.referenceMoves(0) || !(bunch_m.getT() + dt > 0)) return dt;

    const double mass  = pc->requireReference("BunchReference::stepToKineticEnergy").getM();
    const double start = Util::getKineticEnergy(pc->getRefPartP(), mass);
    if (start >= *kineticEnergy) {
        throw OpalException(
                "BunchReference::stepToKineticEnergy",
                "EKINSTOP must be above the kinetic energy of the reference particle at the start, "
                        + std::to_string(start * Units::eV2MeV) + " MeV.");
    }
    // Whether the energy is at or above the value after a step of length h.
    const auto reached = [&](const double h) {
        return Util::getKineticEnergy(trialStep(h).momentum, mass) >= *kineticEnergy;
    };
    double upper = dt;
    if (reached(dt)) {
        // Halve the bracket (lower, upper]: after a step of length lower the energy is below
        // the value, after one of length upper at or above it.
        const double resolution = landingTolerance / Physics::c;
        double lower            = 0.0;
        for (int i = 0; i < 64 && upper - lower >= resolution; ++i) {
            const double h = 0.5 * (lower + upper);
            if (h == lower || h == upper) break;
            if (reached(h)) {
                upper = h;
            } else {
                lower = h;
            }
        }
    }
    ippl::Comm->allreduce(upper, 1, std::less<double>());
    return upper;
}

track_reference::State BunchReference::trialStep(const double h) const {
    const auto pc        = bunch_m.getParticleContainer(0);
    const double endTime = bunch_m.getT() + h;
    // advance() does not move the reference while the bunch time is not positive.
    if (!(endTime > 0)) return {pc->getRefPartR(), pc->getRefPartP()};
    return referenceStep(
            pc->requireReference("BunchReference::trialStep"),
            {pc->getRefPartR(), pc->getRefPartP()}, std::min(endTime, h), endTime, false);
}

void BunchReference::copyFollowers() {
    const size_t n = bunch_m.getNumParticleContainers();
    for (size_t i = 0; i < n; ++i) {
        if (!bunch_m.isFollower(i)) {
            continue;
        }
        auto pc     = bunch_m.getParticleContainer(i);
        auto rootPc = bunch_m.getParticleContainer(bunch_m.getPcRoot(i));
        if (pc && rootPc) {
            pc->copyReferenceOf(*rootPc);
        }
    }
}

void BunchReference::updateReferenceParticles(const bool record) {
    const double dt = std::min(bunch_m.getT(), bunch_m.getdT());

    const size_t n = bunch_m.getNumParticleContainers();
    for (size_t i = 0; i < n; ++i) {
        // A decay daughter container has no reference particle of its own. Its root keeps
        // moving while any of its daughter containers is tracked, even when the root is empty.
        if (bunch_m.isFollower(i) || !bunch_m.referenceMoves(i)) {
            continue;
        }
        auto pcPtr = bunch_m.getParticleContainer(i);
        if (!pcPtr) {
            continue;
        }
        auto& pc                         = *pcPtr;
        const Vector_t<double, 3> before = pc.getRefPartR();
        const auto end                   = referenceStep(
                pc.requireReference("BunchReference::updateReferenceParticles"),
                {pc.getRefPartR(), pc.getRefPartP()}, dt, bunch_m.getT(), record);
        pc.setRefPartR(end.position);
        pc.setRefPartP(end.momentum);
        if (end.hitMaterial) {
            *gmsg << level1 << "The reference particle hit an element" << endl;
            hitElement_m = true;
        }
        if (i < launchPlanes_m.size() && launchPlanes_m[i]
            && launchPlanes_m[i]->passedForward(before, end.position, end.momentum)) {
            pc.incrementTurns();
            *gmsg << level1 << "* Beam " << i << ": reference passed its launch plane, turn "
                  << pc.getTurns() << ", t = " << Util::getTimeString(bunch_m.getT()) << endl;
        }
    }
}

track_reference::State BunchReference::referenceStep(
        const PartData& particle, const track_reference::State& start, double dt, double endTime,
        bool record) const {
    return scheme_m.advanceReference(
            start, dt, endTime, particle.getM(), particle.getQ(),
            track_reference::beamlineFields(beamline_m),
            track_reference::beamlinePlanes(beamline_m, particle, record));
}

void BunchReference::updateRefToLabCSTrafo() {
    // Map the lab-frame reference position and momentum into the current bunch frame, then
    // move and turn the bunch frame onto them. Momentum is only rotated, not translated.
    const double bunchDT = bunch_m.getdT();
    const size_t n       = bunch_m.getNumParticleContainers();
    std::vector<CoordinateSystemTrafo> updates(n);  // identity unless the container moved
    for (size_t i = 0; i < n; ++i) {
        if (bunch_m.isFollower(i) || !bunch_m.referenceMoves(i)) {
            continue;
        }
        auto pc = bunch_m.getParticleContainer(i);
        if (pc) {
            updates[i] = pc->updateRefToLabCSTrafo(bunchDT);
        }
    }
    // Decay daughter containers take the same frame change as their root, active or not, so
    // daughters created in this step end up in the root's new frame too.
    for (size_t i = 0; i < n; ++i) {
        if (!bunch_m.isFollower(i)) {
            continue;
        }
        const size_t root = bunch_m.getPcRoot(i);
        auto pc           = bunch_m.getParticleContainer(i);
        auto rootPc       = bunch_m.getParticleContainer(root);
        if (pc && rootPc) {
            pc->followFrameOf(*rootPc, updates[root]);
        }
    }
}

void BunchReference::autophaseCavities(
        const ElementSet& elements, const PartData& particle, const Vector_t<double, 3>& position,
        const Vector_t<double, 3>& momentum, const double time, const double dt,
        const bool logVetoed) const {
    for (const auto& element : elements) {
        // A TravelingWave is an RFCavity.
        if (element->getType() != ElementType::TRAVELINGWAVE
            && element->getType() != ElementType::RFCAVITY) {
            continue;
        }
        if (!logVetoed && static_cast<const RFCavity*>(element.get())->getAutophaseVeto()) {
            continue;
        }
        CavityAutophaser autophaser(particle, element, autoPhase_m);
        autophaser.getPhaseAtMaxEnergy(
                beamline_m.transformToLocalCS(element, position),
                beamline_m.rotateToLocalCS(element, momentum), time, dt);
    }
}

void BunchReference::printInitialContainerRefs(Inform& m) const {
    const auto& particleContainers = bunch_m.getParticleContainers();
    for (size_t i = 0; i < particleContainers.size(); ++i) {
        const auto& pc = particleContainers[i];
        if (!pc) {
            m << level3 << "ParallelTrack: container " << i << " is null." << endl;
            continue;
        }
        if (pc->getTotalNum() > 0) {
            // Collective; evaluated on every rank before the rank-filtered log line.
            const double meanPz = opalx::moments::compute(*pc, Moment::MeanMomentum).meanP()(2);
            m << level3 << "ParallelTrack (container " << i << "): momentum z = " << meanPz << "\n"
              << "RefPartR (container " << i << ") = " << pc->getRefPartR() << "\n"
              << "RefPartP (container " << i << ") = " << pc->getRefPartP() << endl;
        } else {
            m << level3 << "ParallelTrack: container " << i
              << " empty; total particles = " << bunch_m.getTotalNumAllContainers() << "\n"
              << "RefPartR (container " << i << ") = " << pc->getRefPartR() << "\n"
              << "RefPartP (container " << i << ") = " << pc->getRefPartP() << endl;
        }
    }
}
