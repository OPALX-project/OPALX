/**
 * @file BeamBeamReport.cpp
 * @brief What a BEAMBEAM element reports about one run: the BB-DIAG lines and the animation.
 */
#include "AbsBeamline/BeamBeamReport.h"

#include "AbsBeamline/ElementBase.h"
#include "Algorithms/CoordinateSystemTrafo.h"
#include "PartBunch/PartBunch.h"
#include "SpaceCharge/SelfFieldRequest.h"
#include "Utilities/OpalException.h"

#include <array>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

namespace {
    const char* flag(bool value) { return value ? "TRUE" : "FALSE"; }
}  // namespace

void BeamBeamReport::start(const PartBunch_t* bunch, bool visualize) {
    *this       = BeamBeamReport();
    bunch_m     = bunch;
    visualize_m = visualize;
}

bool BeamBeamReport::askSnapshot() {
    const bool first = !snapshotAsked_m;
    snapshotAsked_m  = true;
    return first;
}

void BeamBeamReport::record(
        const SelfFieldQuery& query, double length,
        const opalx::spacecharge::SelfFieldRequest& request) {
    if (visualize_m && bunch_m != nullptr) drawFrame(query, length, request.mirror.has_value());

    const StepTime& time = query.time;
    ++stepsAsked_m;
    if (request.mirror.has_value()) ++stepsMirror_m;

    std::ostringstream state;
    state << "mirror=" << flag(request.mirror.has_value())
          << " source_receives=" << flag(request.sourceReceives) << " witness_states=";
    if (request.witnesses.empty()) state << "NONE";
    for (std::size_t n = 0; n < request.witnesses.size(); ++n) {
        const std::size_t index = request.witnesses[n];
        state << (n == 0 ? "" : ",") << 'c' << index;
        if (bunch_m == nullptr) continue;
        if (index >= bunch_m->getNumParticleContainers()) {
            state << ":missing";
            continue;
        }
        const auto container = bunch_m->getParticleContainer(index);
        state << ':' << (bunch_m->isPcActive(index) ? "active" : "inactive")
              << ":n=" << (container ? container->getTotalNum() : 0);
    }
    if (lastState_m == state.str()) return;
    lastState_m = state.str();

    std::ostringstream line;
    line << "step=" << time.step << " t=" << std::scientific << std::setprecision(6) << time.t
         << ' ' << state.str();
    Inform m("BB-DIAG");
    m << level1 << line.str() << endl;
}

void BeamBeamReport::finish() {
    if (finished_m) return;
    finished_m = true;
    Inform m("BB-DIAG");
    m << level1 << "end steps_asked=" << stepsAsked_m << " steps_with_mirror=" << stepsMirror_m
      << endl;
}

std::optional<BeamBeamReport::Extent> BeamBeamReport::longitudinalExtent(
        const ParticleContainer_t& container, const CoordinateSystemTrafo& labToElement) {
    container.requireReferenceFrame("BeamBeamReport::longitudinalExtent");
    // Reference frame of the container to the lab, then into the element frame.
    const RigidTransform toElement = (labToElement * container.getToLabTrafo()).rigid();
    const auto positions           = container.R.getView();
    double tail                    = std::numeric_limits<double>::max();
    double head                    = std::numeric_limits<double>::lowest();
    Kokkos::parallel_reduce(
            "BeamBeamReport::longitudinalExtent", Kokkos::RangePolicy<>(0, container.getLocalNum()),
            KOKKOS_LAMBDA(const std::size_t i, double& lowest, double& highest) {
                const double z = toElement.pointTo(positions(i))[2];
                lowest         = Kokkos::min(lowest, z);
                highest        = Kokkos::max(highest, z);
            },
            Kokkos::Min<double>(tail), Kokkos::Max<double>(head));

    // One reduction for both ends: the minimum of tail and of -head.
    const std::array<double, 2> local{tail, -head};
    std::array<double, 2> global = local;
    ippl::Comm->allreduce(local.data(), global.data(), 2, std::less<double>());
    if (!(global[0] <= -global[1])) return std::nullopt;
    return Extent{global[0], -global[1]};
}

void BeamBeamReport::drawFrame(const SelfFieldQuery& query, double length, bool mirror) {
    const auto source = bunch_m->getParticleContainer(0);
    if (!source) return;
    const std::optional<Extent> extent = longitudinalExtent(*source, query.labToElement);
    if (!extent || extent->head < 0.0 || extent->tail > length) return;
    if (ippl::Comm->rank() != 0 || animationFailed_m) return;
    try {
        if (!animation_m) animation_m = std::make_unique<BeamBeamWindowAnimation>();
        animation_m->render(
                0.5 * (extent->tail + extent->head), extent->tail, extent->head, 0.0, length,
                0.5 * length, mirror, false);
    } catch (const OpalException& error) {
        // Output of rank 0 only must not stop the other ranks in a later collective.
        std::cerr << "BeamBeam visualization disabled: " << error.what() << '\n';
        animationFailed_m = true;
        animation_m.reset();
    }
}
