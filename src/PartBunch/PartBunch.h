/**
 * @file PartBunch.h
 * @brief All beams of one RUN: one particle container per BEAM and what they share.
 */

#ifndef PARTBUNCH_H
#define PARTBUNCH_H

#include <cstddef>
#include <functional>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "Algorithms/PartData.h"
#include "Moments/BeamMoments.h"
#include "PartBunch/BunchStateHandler.h"
#include "PartBunch/CartesianDomain.h"
#include "PartBunch/CartesianDomainConfig.h"
#include "PartBunch/ParticleContainer.hpp"

/// What PartBunch needs to know about one beam; one entry per particle container.
struct BunchBeam {
    double chargePerParticle = 0;      ///< Macro charge per particle (C).
    double massPerParticle   = 0;      ///< Macro mass per particle (GeV/c^2).
    PartData reference;                ///< Charge, rest mass and start momentum of the species.
    std::string particleName;          ///< PARTICLE of the BEAM.
    bool hasSpin             = false;  ///< Store Pol and track spin (POLARIZATION is set).
    std::size_t numParticles = 0;      ///< Particles to reserve room for.
};

/**
 * @brief All beams of one RUN.
 *
 * PartBunch owns one ParticleContainer per BEAM and what the beams share: the mesh and field
 * layout (CartesianDomain), one time, one time step and one step counter. Per container it keeps
 * whether the container is active, whether its beam has passed its ZSTOP, and which container's
 * reference particle it follows (for decays).
 *
 * Each ParticleContainer contains its species':
 *      - Macro charge
 *      - Macro mass
 *      - Reference particle
 *      - Path length
 *      - Bunch-to-lab transformation
 *
 * The step functions (pushParticles(), kickAndPushParticles(), ...) loop over the containers and
 * skip those that are not active.
 *
 * @tparam T   Floating-point type for positions/fields (typically double).
 * @tparam Dim Spatial dimension (3 for OPALX).
 */
template <typename T, unsigned Dim>
class PartBunch {
public:
    using ParticleContainer_t = ParticleContainer<T, Dim>;
    using CartesianDomain_t   = opalx::spacecharge::CartesianDomain<T, Dim>;
    using binIndex_t          = typename ParticleContainer_t::bin_index_type;

    /**
     * @brief Make one empty particle container per beam on one shared mesh and field layout,
     *        with room reserved for each beam's particles.
     *
     * @param beams                One entry per container, in container order.
     * @param domainConfig         Mesh, decomposition and particle layout, from the space-charge
     *                             configuration.
     * @param qmAttributes         Store Q and M per particle (OPTION QM_MODE = ATTRIBUTES).
     * @param aggressiveStateSync  OPTION AGGRESSIVE_STATE_SYNC, see BunchStateHandler.
     */
    PartBunch(
            const std::vector<BunchBeam>& beams,
            opalx::spacecharge::CartesianDomainConfig<T, Dim> domainConfig,
            bool qmAttributes = false, bool aggressiveStateSync = false);

    /// @brief Global number of particles in all containers.
    size_t getTotalNumAllContainers() const {
        size_t total = 0;
        for (const auto& pc : pcontainers_m) {
            total += pc->getTotalNum();
        }
        return total;
    }

    /**
     * @brief Make every non-empty container active whose beam has not passed its ZSTOP, and
     *        every other container inactive. Called at the start of each DT segment.
     */
    void resetPcActive();

    /// @brief Whether container @p i takes part in the current segment.
    bool isPcActive(size_t i) const { return pcActive_m.at(i); }

    /// @brief True if any container is active.
    bool anyPcActive() const {
        for (bool a : pcActive_m) {
            if (a) {
                return true;
            }
        }
        return false;
    }

    /**
     * @brief Make container @p i active, also if it is empty, unless its beam has passed its
     *        ZSTOP. Used for containers whose samplers still emit.
     */
    void setPcActive(size_t i) { pcActive_m.at(i) = !pcAtSStop_m.at(i); }

    /// @brief Whether the beam of container @p i has passed its ZSTOP.
    bool pcAtSStop(size_t i) const { return pcAtSStop_m.at(i); }

    /**
     * @brief Mark the beam of container @p i as past its ZSTOP and make the container inactive
     *        for the rest of the run. Called by BeamStops and by a checkpoint restore.
     */
    void setPcAtSStop(size_t i);

    /**
     * @brief Make every non-empty container active whose beam has not passed its ZSTOP. Called
     *        after emission and after a decay.
     */
    void refreshPcActiveAfterEmit();

    /// @brief Make container @p i use the reference particle of container @p root.
    void setPcRoot(size_t i, size_t root) {
        if (root >= pcRoot_m.size()) {
            throw std::out_of_range("PartBunch::setPcRoot: root index out of range");
        }
        pcRoot_m.at(i) = root;
    }

    /// @brief Index of the container whose reference particle container @p i uses.
    size_t getPcRoot(size_t i) const { return pcRoot_m.at(i); }

    /**
     * @brief Whether container @p i is a decay daughter that uses another container's
     *        reference particle, frame and path length.
     */
    bool isFollower(size_t i) const { return getPcRoot(i) != i; }

    /**
     * @brief Whether the reference particle of container @p i must be advanced: container
     *        @p i is active, or a container that uses its reference particle is active.
     */
    bool referenceMoves(size_t i) const {
        if (isPcActive(i)) {
            return true;
        }
        for (size_t f = 0; f < pcRoot_m.size(); ++f) {
            if (f != i && pcRoot_m[f] == i && isPcActive(f)) {
                return true;
            }
        }
        return false;
    }

    /**
     * @brief Stop with an error, reported from @p where, if a container's particles are not in
     *        its reference frame.
     */
    void requireReferenceFrame(const std::string& where) const {
        for (const auto& pc : pcontainers_m) {
            pc->requireReferenceFrame(where);
        }
    }

    // --- Particle push, fields and loss over the containers ---

    /// @brief First half of the leapfrog step: half drift of every active container.
    void pushParticles();

    /**
     * @brief Second half of the leapfrog step for every active container: kick, second half of
     *        the spin rotation with the momentum after the kick, half drift; then each
     *        container's particle dt is set to the bunch time step.
     */
    void kickAndPushParticles();

    /**
     * @brief First half of the Thomas-BMT spin rotation for every active container that stores
     *        Pol, with the momentum before the kick. kickAndPushParticles() does the second
     *        half, so the spin update is second order in dt. Call after the external and
     *        space-charge fields at the half-step position have been accumulated.
     */
    void evolveSpinHalfStep();

    /// @brief Zero E and B on every active container.
    void resetFields();

    /**
     * @brief Apply the global processes (e.g. decay) of every container whose beam has not
     *        passed its ZSTOP, over the bunch time step getdT(), and switch on daughter
     *        containers that received particles. Every container must be in its reference
     *        frame, since decay writes into the daughter container. Collective. Returns the
     *        global number of particles the processes marked invalid.
     */
    size_t applyGlobalProcesses();

    /**
     * @brief Mark the particles of each active, non-empty container outside the box of
     *        @p sigmas rms sizes around its mean position (OPTION BOUNDPDESTROY);
     *        deleteInvalidParticles() deletes them later. Adds the global number of newly
     *        marked particles to @p nMarked. Returns per container the moments computed for the
     *        box, with the moment groups @p request adds so the caller can reuse them; empty for
     *        a container without box, and for all if @p sigmas is not positive. Collective.
     */
    std::vector<opalx::moments::BeamMoments> markOutliers(
            double sigmas,
            const std::function<opalx::moments::Request(const ParticleContainer_t&)>& request,
            size_t& nMarked);

    /**
     * @brief Delete the particles marked invalid in every container, or only in the active
     *        ones if @p activeOnly, and log the count per container to @p m with @p reason.
     *        Collective.
     */
    void deleteInvalidParticles(bool activeOnly, Inform& m, const std::string& reason);

    /// @brief The state all containers share: their frames and the fixed solver bounds.
    std::shared_ptr<BunchStateHandler> getBunchStateHandler() { return bunchState_m; }
    std::shared_ptr<const BunchStateHandler> getBunchStateHandler() const { return bunchState_m; }

    /// @brief The mesh and field layout all containers use.
    [[nodiscard]] CartesianDomain_t& cartesianDomain() { return *cartesianDomain_m; }
    [[nodiscard]] const CartesianDomain_t& cartesianDomain() const { return *cartesianDomain_m; }

    /// @brief The first particle container.
    [[nodiscard]] std::shared_ptr<ParticleContainer_t> getParticleContainer() const {
        return pcontainers_m.front();
    }

    /// @brief Particle container @p index.
    [[nodiscard]] std::shared_ptr<ParticleContainer_t> getParticleContainer(size_t index) const {
        return pcontainers_m.at(index);
    }

    /// @brief All containers, in TRACK BEAMS order.
    [[nodiscard]] const std::vector<std::shared_ptr<ParticleContainer_t>>& getParticleContainers()
            const {
        return pcontainers_m;
    }

    /// @brief Number of particle containers.
    [[nodiscard]] size_t getNumParticleContainers() const { return pcontainers_m.size(); }

    /**
     * @brief Print to @p os a summary of each container: particles, charge, energy, sizes, mesh
     *        and covariance matrix. @p moments holds one snapshot per container with at least
     *        printedMoments.
     */
    Inform& print(Inform& os, std::span<const opalx::moments::BeamMoments> moments) const;

    /// Moment groups print() reads.
    static constexpr opalx::moments::Request printedMoments =
            opalx::moments::Moment::Bounds | opalx::moments::Moment::MeanPosition
            | opalx::moments::Moment::MeanMomentum | opalx::moments::Moment::Spread;

    /// @brief Particle species name of container @p i (BEAM PARTICLE).
    std::string getParticleName(size_t i) const { return particleNames_m.at(i); }

    /**
     * @brief Set the time step of the bunch to @p dt (s); the particle dt in the containers is
     *        not changed (see setTimeStep()).
     */
    void setdT(double dt) { dt_m = dt; }

    /**
     * @brief Set the time step of the bunch and the particle dt of every particle in every
     *        container to @p dt (s).
     */
    void setTimeStep(double dt);

    /// @brief The time step of the bunch (s).
    double getdT() const { return dt_m; }

    /// @brief Set the bunch time to @p t (s).
    void setT(double t) { t_m = t; }

    /// @brief Advance the bunch time by one time step.
    void incrementT() { t_m += dt_m; }

    /// @brief The bunch time (s).
    double getT() const { return t_m; }

    /// @brief Set the step counter to @p n, e.g. from a checkpoint.
    void setGlobalTrackStep(long long n) { globalTrackStep_m = n; }

    /// @brief The number of steps done since the start of the run.
    long long getGlobalTrackStep() const { return globalTrackStep_m; }

    /// @brief Count one more step.
    void incTrackSteps() { globalTrackStep_m++; }

private:
    /// Time step (s); 0 until setdT() or setTimeStep().
    double dt_m;

    /// Per container: it is pushed, kicked and checked.
    std::vector<bool> pcActive_m;

    /// Per container: its beam has passed its ZSTOP.
    std::vector<bool> pcAtSStop_m;

    /// Per container: PARTICLE of its BEAM.
    std::vector<std::string> particleNames_m;

    ///Per-container index of the container whose reference particle it uses:
    std::vector<size_t> pcRoot_m;

    /// The state all containers share: their frames and the fixed solver bounds.
    std::shared_ptr<BunchStateHandler> bunchState_m;

    /// Mesh and field layout
    std::unique_ptr<CartesianDomain_t> cartesianDomain_m;

    /// One particle container per BEAM.
    std::vector<std::shared_ptr<ParticleContainer_t>> pcontainers_m;

    /// Bunch time (s).
    double t_m;

    /// Steps done since the start of the run.
    long long globalTrackStep_m;
};

/// Explicit instantiation for 3D double-precision
extern template class PartBunch<double, 3>;

#endif  // PARTBUNCH_H
