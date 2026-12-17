/**
 * @file BeamBeamReport.cpp
 * @brief What a BEAMBEAM element reports about one run: the BB-DIAG lines.
 */
#include "AbsBeamline/BeamBeamReport.h"

#include "AbsBeamline/ElementBase.h"
#include "PartBunch/PartBunch.h"
#include "SpaceCharge/SelfFieldRequest.h"

#include <iomanip>
#include <sstream>

namespace {
    const char* flag(bool value) { return value ? "TRUE" : "FALSE"; }
}  // namespace

void BeamBeamReport::start(const PartBunch_t* bunch) {
    *this   = BeamBeamReport();
    bunch_m = bunch;
}

bool BeamBeamReport::askSnapshot() {
    const bool first = !snapshotAsked_m;
    snapshotAsked_m  = true;
    return first;
}

void BeamBeamReport::record(
        const StepTime& time, const opalx::spacecharge::SelfFieldRequest& request) {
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
