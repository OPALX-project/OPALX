#include "PartBunch/BunchStateHandler.h"

#include "Ippl.h"

#include <functional>

namespace {
    // Converge a local bool across all MPI ranks using logical-OR: any rank reporting the
    // unitless state forces the whole bunch to adopt it.
    inline bool syncOr(bool v) {
        bool out = v;
        ippl::Comm->allreduce(v, out, 1, std::logical_or<bool>());
        return out;
    }
}  // namespace

// -- BunchStateHandler::ContainerState -------------------------------------

void BunchStateHandler::ContainerState::setUnitlessPositions(bool v) {
    unitlessPositions = aggressiveSync ? syncOr(v) : v;
}

// -- BunchStateHandler -----------------------------------------------------

std::shared_ptr<BunchStateHandler::ContainerState> BunchStateHandler::registerContainer() {
    auto state            = std::make_shared<ContainerState>();
    state->aggressiveSync = aggressiveSync_m;
    registered_m.emplace_back(state);
    return state;
}
