// Copyright (c) 2026, Paul Scherrer Institute, Villigen PSI, Switzerland
#include "Algorithms/TrackReferenceStep.h"
#include "Algorithms/ExternalFieldRayTracker.h"
#include "Algorithms/PartData.h"
#include "Elements/OpalBeamline.h"
#include "Steppers/CollectiveRK4.h"
#include "Utilities/OpalException.h"

namespace {
    bool sampleReferenceFields(
            OpalBeamline& beamline, const Vector_t<double, 3>& r, const Vector_t<double, 3>& p,
            double t, Vector_t<double, 3>& electric, Vector_t<double, 3>& magnetic,
            bool diagnostics) {
        bool hit = false;
        for (const auto& element : beamline.getElements(r)) {
            if (!diagnostics && element->getType() == ElementType::MONITOR) continue;
            const auto& transform = beamline.getCSTrafoLab2Local(element);
            const auto localR     = transform.transformTo(r);
            const auto localP     = transform.rotateTo(p);
            Vector_t<double, 3> localE(0), localB(0);
            hit = element->applyToReferenceParticle(localR, localP, t, localE, localB) || hit;
            electric += transform.rotateFrom(localE);
            magnetic += transform.rotateFrom(localB);
        }
        return hit;
    }
}  // namespace

track_reference::State track_reference::advanceInBeamline(
        OpalBeamline& beamline, const PartData& reference, State state, double dt, double endTime,
        bool diagnostics) {
    return advance(
            state, dt, endTime, reference.getM(), reference.getQ(),
            [&](const auto& r, const auto& p, double t, auto& electric, auto& magnetic) {
                return sampleReferenceFields(beamline, r, p, t, electric, magnetic, diagnostics);
            });
}

track_reference::State track_reference::advanceRK4InBeamline(
        OpalBeamline& beamline, const PartData& reference, State state, double dt, double endTime) {
    if (!std::isfinite(dt) || dt == 0 || !std::isfinite(endTime))
        throw std::invalid_argument("Invalid TRACK reference step duration/time");
    using collective_rk4::stageTime;
    using collective_rk4::stageWeight;
    const Vector_t<double, 3> zero(0.0);
    collective_rk4::StageState step{{state.position, state.momentum}, {zero, zero}};
    auto current = step.initial;
    bool hit     = false;
    for (std::size_t i = 0; i < stageTime.size(); ++i) {
        Vector_t<double, 3> e(0.0), b(0.0);
        const double time = endTime - (1.0 - stageTime[i]) * dt;
        hit               = sampleReferenceFields(
                      beamline, current.position, current.momentum, time, e, b, i == 1)
              || hit;
        const auto slope = collective_rk4::rate(current, e, b, reference.getQ(), reference.getM());
        const bool last  = i + 1 == stageTime.size();
        current = step.advance(slope, dt, stageWeight[i], last ? 0.0 : stageTime[i + 1], last);
    }
    return {current.position, current.momentum, hit};
}

track_reference::State track_reference::advanceResolvedInBeamline(
        OpalBeamline& beamline, const PartData& reference, State state, double dt, double endTime,
        bool diagnostics) {
    if (!std::isfinite(dt) || dt == 0 || !std::isfinite(endTime))
        throw std::invalid_argument("Invalid resolved TRACK step duration/time");
    ExternalFieldRayTracker tracker(beamline, reference);
    ExternalFieldRayTracker::State start;
    start.position = state.position;
    start.momentum = state.momentum;
    start.time     = endTime - dt;
    std::vector<ExternalFieldRayTracker::Step> accepted;
    const auto end = tracker.advance(start, dt, diagnostics ? &accepted : nullptr);
    if (diagnostics) {
        for (const auto& step : accepted) {
            for (const auto& element : beamline.getElements(step.midpoint.position)) {
                if (element->getType() != ElementType::MONITOR) continue;
                Vector_t<double, 3> electric(0), magnetic(0);
                state.hitMaterial =
                        element->applyToReferenceParticle(
                                beamline.transformToLocalCS(element, step.midpoint.position),
                                beamline.rotateToLocalCS(element, step.midpoint.momentum),
                                step.midpoint.time, electric, magnetic)
                        || state.hitMaterial;
            }
        }
    }
    state.position = end.position;
    state.momentum = end.momentum;
    return state;
}

double track_reference::collectiveTerminalStep(
        MPI_Comm communicator, const std::function<double()>& search) {
    return collectiveTerminalStep(communicator, search, {});
}

double track_reference::collectiveTerminalStep(
        MPI_Comm communicator, const std::function<double()>& search,
        const std::function<void()>& onFailure) {
    int rank = 0;
    MPI_Comm_rank(communicator, &rank);
    double duration = 0;
    std::string error;
    if (rank == 0) {
        try {
            duration = search();
            if (!(duration > 0) || !std::isfinite(duration))
                throw std::runtime_error("Invalid terminal-event duration");
        } catch (const OpalException& exception) {
            error = exception.where() + ": " + exception.what();
        } catch (const std::exception& exception) {
            error = exception.what();
            if (error.empty()) error = "Terminal-event reference trial failed";
        } catch (...) {
            error = "Unknown failure during terminal-event reference trial";
        }
    }
    int length = static_cast<int>(error.size());
    MPI_Bcast(&length, 1, MPI_INT, 0, communicator);
    if (length > 0) {
        error.resize(length);
        MPI_Bcast(error.data(), length, MPI_CHAR, 0, communicator);
        if (onFailure) onFailure();
        throw OpalException("ParallelTracker::terminalEvent", error);
    }
    MPI_Bcast(&duration, 1, MPI_DOUBLE, 0, communicator);
    return duration;
}
