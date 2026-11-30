// Copyright (c) 2026, Paul Scherrer Institute, Villigen PSI, Switzerland
#include "Algorithms/ExternalFieldRayTracker.h"
#include <algorithm>
#include <cmath>
#include "AbsBeamline/CyclotronSector.h"
#include "Algorithms/CompensatedSum.h"
#include "Algorithms/OrbitThreaderDiagnostics.h"
#include "Algorithms/PartData.h"
#include "Algorithms/RungeKuttaTableau.h"
#include "Elements/OpalBeamline.h"
#include "Utilities/OpalException.h"

namespace {
    using State  = ExternalFieldRayTracker::State;
    using Fields = ExternalFieldRayTracker::FieldEvaluator;

    // Independently transformed half-open ends can both contain a point by a few
    // ulps. Recognize only an aligned exit/entrance pair at machine resolution;
    // resolved overlap and intersecting/tilted support planes are still rejected.
    bool roundoffJoin(
            const State& ray, const ElementBase& exit, const ElementBase& entrance, bool body) {
        const auto ordinary = [](ElementType type) {
            return type == ElementType::DRIFT || type == ElementType::MULTIPOLE
                   || type == ElementType::SBEND || type == ElementType::RBEND;
        };
        if (!ordinary(exit.getType()) || !ordinary(entrance.getType())) return false;
        struct End {
            double distance;
            Vector_t<double, 3> normal;
        };
        const double tolerance = 64 * std::numeric_limits<double>::epsilon()
                                 * std::max(1., euclidean_norm(ray.position));
        const auto endpoint = [&](const ElementBase& element, bool atExit) {
            double begin = 0, end = element.getGeometry().getElementLength();
            if (!body) element.getFieldExtent(begin, end);
            const auto transform = element.getCSTrafoGlobal2Local();
            const auto local     = transform.transformTo(ray.position);
            const auto& geometry = element.getGeometry();
            const bool bend      = geometry.kind() == GeometryKind::SBend;
            const auto arc =
                    bend ? GeometryHelper::toBendArcCoords(
                                   local, geometry.getCurvature(), geometry.getElementLength())
                         : local;
            const double s     = atExit ? end : begin;
            const double angle = bend ? geometry.getCurvature() * s : 0;
            return End{
                    arc[2] - s, transform.rotateFrom(
                                        Vector_t<double, 3>(-std::sin(angle), 0, std::cos(angle)))};
        };
        const auto left = endpoint(exit, true), right = endpoint(entrance, false);
        return std::abs(left.distance) <= tolerance && std::abs(right.distance) <= tolerance
               && euclidean_norm(Vector_t<double, 3>(left.normal - right.normal))
                          <= 64 * std::numeric_limits<double>::epsilon();
    }

    // Each k holds h*f for (r[3], u[3], s), avoiding sums of large SI derivatives.
    template <unsigned Stages>
    State rkAdvance(
            const State& initial, double h, const Fields& fields, const PartData& reference,
            const external_field_rk::Tableau<Stages>& table, bool& hitMaterial,
            State* midpoint = nullptr) {
        constexpr unsigned WorkStages = Stages == 12 ? 16 : Stages;
        std::array<std::array<double, 7>, WorkStages> k{};
        const auto sum = [&](const auto& weights, unsigned count) {
            std::array<double, 7> increment{}, correction{};
            for (unsigned j = 0; j < count; ++j)
                for (unsigned d = 0; d < 7; ++d)
                    compensated::add(weights[j] * k[j][d], increment[d], correction[d]);
            for (unsigned d = 0; d < 7; ++d)
                increment[d] -= correction[d];
            return increment;
        };
        const auto displace = [&](const auto& increment, double fraction) {
            State ray = initial;
            for (unsigned d = 0; d < 3; ++d) {
                compensated::add(increment[d], ray.position(d), ray.positionCorrection(d));
                ray.momentum(d) += increment[d + 3];
            }
            compensated::add(increment[6], ray.pathLength, ray.pathLengthCorrection);
            compensated::add(fraction * h, ray.time, ray.timeCorrection);
            return ray;
        };
        const double force  = h * reference.getQ() * Physics::c / reference.getM();
        const auto evaluate = [&](const State& ray, unsigned i) {
            Vector_t<double, 3> electric(0.0), magnetic(0.0);
            orbit_threader_diagnostics::count(&orbit_threader_diagnostics::Work::fieldSamples);
            if (fields(ray, electric, magnetic)) {
                hitMaterial = true;
                return;
            }
            const double gamma                 = std::sqrt(1.0 + dot(ray.momentum, ray.momentum));
            const Vector_t<double, 3> velocity = (Physics::c / gamma) * ray.momentum;
            const Vector_t<double, 3> du       = force * (electric + cross(velocity, magnetic));
            for (unsigned d = 0; d < 3; ++d) {
                k[i][d]     = h * velocity(d);
                k[i][d + 3] = du(d);
            }
            k[i][6] = h * euclidean_norm(velocity);
        };
        for (unsigned i = 0; i < Stages; ++i) {
            const State ray = displace(sum(table.a[i], i), table.c[i]);
            evaluate(ray, i);
            if (hitMaterial) return ray;
        }
        const auto delta = sum(table.b, Stages);
        const State end  = displace(delta, 1.0);
        if constexpr (Stages == 12) {
            if (midpoint) {
                // Standard seventh-order DOP853 dense output: one endpoint RHS
                // and three extra stages reuse the twelve endpoint stages.
                evaluate(end, 12);
                if (hitMaterial) return end;
                for (unsigned i = 13; i < 16; ++i) {
                    const State ray = displace(
                            sum(external_field_rk::dop853DenseA[i - 13], i),
                            external_field_rk::dop853DenseC[i - 13]);
                    evaluate(ray, i);
                    if (hitMaterial) return ray;
                }
                std::array<std::array<double, 7>, 7> f{};
                f[0] = delta;
                for (unsigned d = 0; d < 7; ++d) {
                    f[1][d] = k[0][d] - delta[d];
                    f[2][d] = 2 * delta[d] - (k[0][d] + k[12][d]);
                }
                for (unsigned i = 0; i < 4; ++i)
                    f[3 + i] = sum(external_field_rk::dop853DenseD[i], 16);
                std::array<double, 7> half{};
                // At theta=1/2 both alternating Horner factors equal 1/2.
                for (int i = 6; i >= 0; --i)
                    for (unsigned d = 0; d < 7; ++d)
                        half[d] = 0.5 * (half[d] + f[i][d]);
                *midpoint = displace(half, 0.5);
            }
        }
        return end;
    }
}  // namespace

ExternalFieldRayTracker::IntegrationMethod ExternalFieldRayTracker::parseIntegrationMethod(
        const std::string& name) {
    if (name == "BORIS" || name == "LF2") return IntegrationMethod::BORIS;
    if (name == "RK4") return IntegrationMethod::RK4;
    if (name == "DOP853") return IntegrationMethod::DOP853;
    throw OpalException(
            "ExternalFieldRayTracker::parseIntegrationMethod",
            "Unsupported external-field ray integrator '" + name
                    + "'. Use BORIS (alias LF2), RK4 or DOP853.");
}

std::string ExternalFieldRayTracker::integrationMethodName(const IntegrationMethod method) {
    switch (method) {
        case IntegrationMethod::BORIS:
            return "BORIS";
        case IntegrationMethod::RK4:
            return "RK4";
        case IntegrationMethod::DOP853:
            return "DOP853";
    }
    throw OpalException(
            "ExternalFieldRayTracker::integrationMethodName", "Unsupported ray integrator enum.");
}

ExternalFieldRayTracker::ExternalFieldRayTracker(
        OpalBeamline& beamline, const PartData& reference, const IntegrationMethod method,
        bool requireIsolatedFields)
    : beamline_m(beamline),
      reference_m(reference),
      integrationMethod_m(method),
      requireIsolatedFields_m(requireIsolatedFields) {
    integrationMethodName(method);  // Validate even when no ray will be advanced.
    for (const auto& element : beamline_m.getElements()) {
        if (element->getType() == ElementType::MARKER || element->getType() == ElementType::MONITOR)
            continue;
        double begin = 0.0, end = 0.0;
        element->getFieldExtent(begin, end);
        const double length = std::abs(end - begin);
        if (length > 0.0) maximumStep_m = std::min(maximumStep_m, length / (4.0 * Physics::c));
        // Reference samples must also resolve nominal map-ownership intervals when a field
        // extends far beyond a short body. This cap does not truncate the field itself.
        const double bodyLength = element->getGeometry().getArcLength();
        if (bodyLength > 0.0)
            maximumStep_m = std::min(maximumStep_m, bodyLength / (4.0 * Physics::c));
    }
}

bool ExternalFieldRayTracker::evaluateFields(
        const State& ray, const ElementSet& selected, Vector_t<double, 3>& electric,
        Vector_t<double, 3>& magnetic) const {
    using namespace orbit_threader_diagnostics;
    const auto diagnostic = [](const auto& element) {
        return element->getType() == ElementType::MARKER
               || element->getType() == ElementType::MONITOR;
    };
    if (requireIsolatedFields_m) {
        const auto check = [&](const ElementSet& elements, const char* selection, bool body) {
            std::array<const ElementBase*, 2> pair{};
            unsigned size = 0;
            for (const auto& element : elements)
                if (!diagnostic(element)) {
                    if (size < 2) pair[size] = element.get();
                    ++size;
                }
            if (size == 2
                && (roundoffJoin(ray, *pair[0], *pair[1], body)
                    || roundoffJoin(ray, *pair[1], *pair[0], body)))
                return;
            unsigned count = 0;
            for (const auto& element : elements) {
                if (diagnostic(element)) continue;
                if (++count > 1 || element->getType() == ElementType::RFCAVITY
                    || element->getType() == ElementType::TRAVELINGWAVE) {
                    std::string names;
                    for (const auto& member : elements)
                        if (!diagnostic(member)) names += " " + member->getName();
                    throw OpalException(
                            "ExternalFieldRayTracker",
                            std::string(
                                    "Analytic SC transport requires isolated non-RF elements; "
                                    "overlaps are deferred. ")
                                    + selection + " rejected at (" + std::to_string(ray.position[0])
                                    + "," + std::to_string(ray.position[1]) + ","
                                    + std::to_string(ray.position[2]) + ") elements:" + names);
                }
            }
        };
        check(selected, "Field support", false);
        check(beamline_m.getBodyElements(ray.position), "Nominal body", true);
    }
    for (const auto& element : selected) {
        if (diagnostic(element)) continue;
        const auto localR = beamline_m.transformToLocalCS(element, ray.position);
        const auto localP = beamline_m.rotateToLocalCS(element, ray.momentum);
        Vector_t<double, 3> localE(0.0), localB(0.0);
        count(&Work::elementFields);
        if (element->applyToReferenceParticle(localR, localP, ray.time, localE, localB))
            return true;
        electric += beamline_m.rotateFromLocalCS(element, localE);
        magnetic += beamline_m.rotateFromLocalCS(element, localB);
    }
    return false;
}

void ExternalFieldRayTracker::sampleExternalFields(
        const State& ray, Vector_t<double, 3>& electric, Vector_t<double, 3>& magnetic) const {
    electric = magnetic = Vector_t<double, 3>(0.0);
    orbit_threader_diagnostics::count(&orbit_threader_diagnostics::Work::fieldSamples);
    if (evaluateFields(ray, beamline_m.getElements(ray.position), electric, magnetic))
        throw OpalException(
                "ExternalFieldRayTracker::sampleExternalFields", "Reference hits material.");
}

ExternalFieldRayTracker::Step ExternalFieldRayTracker::step(
        const State& initial, const double dt, const FieldEvaluator& fields) const {
    orbit_threader_diagnostics::count(&orbit_threader_diagnostics::Work::trials);
    if (!std::isfinite(dt))
        throw OpalException("ExternalFieldRayTracker::step", "The ray time step must be finite.");
    switch (integrationMethod_m) {
        case IntegrationMethod::BORIS:
            return borisStep(initial, dt, fields);
        case IntegrationMethod::RK4:
        case IntegrationMethod::DOP853:
            return rungeKuttaStep(initial, dt, fields);
    }
    throw OpalException("ExternalFieldRayTracker::step", "Unsupported ray integrator enum.");
}

ExternalFieldRayTracker::Step ExternalFieldRayTracker::rungeKuttaStep(
        const State& initial, const double dt, const FieldEvaluator& fields) const {
    Step result;
    result.midpoint = result.end = initial;
    result.duration              = dt;
    if (dt == 0.0) return result;
    if (integrationMethod_m == IntegrationMethod::DOP853) {
        result.end = rkAdvance(
                initial, dt, fields, reference_m, external_field_rk::dop853, result.hitMaterial,
                &result.midpoint);
    } else {
        result.end = rkAdvance(
                initial, dt, fields, reference_m, external_field_rk::rk4, result.hitMaterial);
        if (result.hitMaterial) return result;
        // Independent RK4 half solve; it is not composed into the endpoint.
        result.midpoint = rkAdvance(
                initial, 0.5 * dt, fields, reference_m, external_field_rk::rk4, result.hitMaterial);
    }
    if (result.hitMaterial) return result;
    orbit_threader_diagnostics::count(&orbit_threader_diagnostics::Work::fieldSamples);
    result.hitMaterial = fields(result.midpoint, result.electric, result.magnetic);
    return result;
}

ExternalFieldRayTracker::Step ExternalFieldRayTracker::borisStep(
        const State& initial, const double dt, const FieldEvaluator& fields) const {
    Step result;
    result.midpoint = result.end = initial;
    result.duration              = dt;
    if (dt == 0.0) return result;
    const auto halfDrift = [dt](State& ray) {
        const double momentum2 = dot(ray.momentum, ray.momentum);
        const double factor    = (0.5 * Physics::c * dt) / std::sqrt(1.0 + momentum2);
        for (unsigned component = 0; component < 3; ++component)
            compensated::add(
                    factor * ray.momentum(component), ray.position(component),
                    ray.positionCorrection(component));
        compensated::add(factor * std::sqrt(momentum2), ray.pathLength, ray.pathLengthCorrection);
        compensated::add(0.5 * dt, ray.time, ray.timeCorrection);
    };
    auto& ray = result.midpoint;
    halfDrift(ray);
    orbit_threader_diagnostics::count(&orbit_threader_diagnostics::Work::fieldSamples);
    result.hitMaterial = fields(ray, result.electric, result.magnetic);
    result.end         = ray;
    if (result.hitMaterial) return result;
    // BorisPusher::kick does not use its position argument. Keep the shared kick;
    // only the host drift/bookkeeping changes, not TRACK's particle kernel.
    integrator_m.kick(
            ray.position, result.end.momentum, result.electric, result.magnetic, dt,
            reference_m.getM(), reference_m.getQ());
    halfDrift(result.end);
    return result;
}

ExternalFieldRayTracker::State ExternalFieldRayTracker::advanceToPathLength(
        const State& initial, const double dt, const double target) const {
    const auto distance = [target](const State& ray) {
        return compensated::difference(ray.pathLength, ray.pathLengthCorrection, target, 0.0);
    };
    if (!std::isfinite(target))
        throw OpalException(
                "ExternalFieldRayTracker::advanceToPathLength", "Non-finite path target.");
    State trial            = advance(initial, dt);
    const double direction = std::copysign(1.0, dt);
    if (direction * distance(initial) > 0.0 || direction * distance(trial) < 0.0)
        throw OpalException(
                "ExternalFieldRayTracker::advanceToPathLength", "Path target is not bracketed.");
    if (distance(initial) == 0.0) return initial;
    if (distance(trial) == 0.0) return trial;
    const double timeTolerance = std::max(
            1.e-12 * std::abs(dt), 64.0 * std::numeric_limits<double>::epsilon()
                                           * std::max(1.0, euclidean_norm(initial.position))
                                           / Physics::c);
    double lower = 0.0, upper = dt;
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        const double middle = 0.5 * (lower + upper);
        trial               = advance(initial, middle);
        if (distance(trial) == 0.0) break;
        if (direction * distance(trial) >= 0.0)
            upper = middle;
        else
            lower = middle;
        if (std::abs(upper - lower) <= timeTolerance) break;
    }
    return trial;
}

ExternalFieldRayTracker::State ExternalFieldRayTracker::advance(
        const State& initial, const double dt, std::vector<Step>* accepted) const {
    using namespace orbit_threader_diagnostics;
    count(&Work::advances);
    if (activeWork) activeWork->stepCap = std::min(activeWork->stepCap, maximumStep_m);
    if (!std::isfinite(dt)) {
        throw OpalException(
                "ExternalFieldRayTracker::advance", "The ray time step must be finite.");
    }
    if (dt == 0.0) return initial;
    return advanceRecursive(initial, dt, 1.0e-12 * std::abs(dt), accepted, 0);
}

ExternalFieldRayTracker::State ExternalFieldRayTracker::advanceRecursive(
        const State& initial, const double dt, const double tolerance, std::vector<Step>* accepted,
        const unsigned depth, const ElementSet* initialElements,
        std::optional<ElementSet>* finalElements) const {
    using namespace orbit_threader_diagnostics;
    if (activeWork) activeWork->maxDepth = std::max(activeWork->maxDepth, depth);
    const double timeFloor = 64.0 * std::numeric_limits<double>::epsilon()
                             * std::max(1.0, euclidean_norm(initial.position)) / Physics::c;
    const bool resolved = std::abs(dt) <= std::max(tolerance, timeFloor);
    const auto split    = [&](const ElementSet* knownInitial) {
        if (depth >= 64) {
            throw OpalException(
                    "ExternalFieldRayTracker::advance",
                    "Field-boundary refinement did not converge.");
        }
        std::optional<ElementSet> middleElements;
        const auto middle = advanceRecursive(
                initial, 0.5 * dt, tolerance, accepted, depth + 1, knownInitial, &middleElements);
        return advanceRecursive(
                middle, 0.5 * dt, tolerance, accepted, depth + 1,
                middleElements ? &*middleElements : nullptr, finalElements);
    };
    if (!resolved && std::abs(dt) > maximumStep_m) {
        count(&Work::capSplits);
        return split(initialElements);
    }

    std::optional<ElementSet> selectedInitial;
    if (!initialElements) {
        selectedInitial = beamline_m.getElements(initial.position);
        initialElements = &*selectedInitial;
    } else {
        count(&Work::membershipReuses);
    }
    const auto& initialSet = *initialElements;
    bool crossedSupport = false, crossedInterpolation = false;
    const auto differentCell = [&](const State& ray) {
        if (integrationMethod_m == IntegrationMethod::BORIS) return false;
        for (const auto& element : initialSet) {
            if (const auto* sector = dynamic_cast<const CyclotronSector*>(element.get())) {
                const auto a = sector->interpolationCell(
                        beamline_m.transformToLocalCS(element, initial.position));
                const auto b = sector->interpolationCell(
                        beamline_m.transformToLocalCS(element, ray.position));
                if (a[0] != b[0] || a[1] != b[1]) return true;
            }
        }
        return false;
    };
    const auto trial = step(initial, dt, [&](const State& ray, auto& electric, auto& magnetic) {
        const auto stageSet = beamline_m.getElements(ray.position);
        crossedSupport      = crossedSupport || stageSet != initialSet;
        // Bilinear maps are smooth only within a grid cell. Resolve derivative breaks
        // with existing event subdivision so FD rays do not accumulate different
        // unresolved quadrature errors inside one element. Particle Boris is unchanged.
        if (!resolved && !crossedSupport && !crossedInterpolation)
            crossedInterpolation = differentCell(ray);
        return evaluateFields(ray, stageSet, electric, magnetic);
    });
    // Preserve the original lookup short circuit and accepted-endpoint cache.
    // RK4's last stage is not its true endpoint; check the endpoint cell as well.
    std::optional<ElementSet> endElements;
    if (!resolved && !crossedSupport && !crossedInterpolation) {
        endElements    = beamline_m.getElements(trial.end.position);
        crossedSupport = initialSet != *endElements;
        if (!crossedSupport) crossedInterpolation = differentCell(trial.end);
    }
    if (!resolved && (crossedSupport || crossedInterpolation)) {
        count(crossedSupport ? &Work::supportSplits : &Work::interpolationSplits);
        return split(initialElements);
    }
    if (trial.hitMaterial) {
        throw OpalException(
                "ExternalFieldRayTracker::advance",
                "A ray reached material while evaluating external fields.");
    }
    if (accepted) accepted->push_back(trial);
    if (finalElements) *finalElements = std::move(endElements);
    orbit_threader_diagnostics::accepted(dt);
    return trial.end;
}
