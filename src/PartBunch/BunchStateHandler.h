#ifndef BUNCH_STATE_HANDLER_H
#define BUNCH_STATE_HANDLER_H

#include <memory>
#include <vector>

#include "PartBunch/ParticleFrame.h"

/**
 * @class BunchStateHandler
 * @brief Centralised tracking of mutable bunch-level and per-container status flags.
 *
 * One instance is owned by PartBunch. Per-container coordinate flags live in registered slots
 * whose lifetime follows each ParticleContainer.
 *
 * `unitlessPositions` describes the representation @f$R/(c\Delta t)@f$.
 * OPTION AGGRESSIVE_STATE_SYNC optionally converges it across MPI ranks. `frame` is the frame the
 * container's particle data is in; only ParticleContainer::enterFrame() changes it. Every rank is
 * back in the reference frame at the same points of a step, so it needs no synchronization.
 */
class BunchStateHandler {
public:
    /** @brief Per-container coordinate-representation state. */
    struct ContainerState {
        bool unitlessPositions = false;
        ParticleFrame frame;
        bool aggressiveSync = false;  ///< The handler's flag, see BunchStateHandler().

        void setUnitlessPositions(bool v);
    };

    /// @param aggressiveSync Converge setUnitlessPositions() across MPI ranks (OPTION
    ///        AGGRESSIVE_STATE_SYNC).
    explicit BunchStateHandler(bool aggressiveSync = false) : aggressiveSync_m(aggressiveSync) {}

    /** @brief Allocate a slot whose strong ownership is transferred to the container. */
    std::shared_ptr<ContainerState> registerContainer();

private:
    bool aggressiveSync_m = false;
    std::vector<std::weak_ptr<ContainerState>> registered_m;
};

#endif
