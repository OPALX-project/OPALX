//
// Header BeamStop
//   When a beam stops being tracked: its ZSTOP plane, its TURNS, its EKINSTOP and its
//   UNTILMAXSTEPS flag, and the stop rules of a run.
//
// Copyright (c) 2026, Paul Scherrer Institut, Villigen PSI, Switzerland
// All rights reserved
//
// This file is part of OPALX.
//
// OPALX is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// You should have received a copy of the GNU General Public License
// along with OPALX. If not, see <https://www.gnu.org/licenses/>.
//
#ifndef OPALX_BEAM_STOP_H
#define OPALX_BEAM_STOP_H

#include "OPALTypes.h"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

class StepSizeConfig;

/**
 * @brief Stopping state of one beam (one particle container).
 *
 * A beam with a ZSTOP is tracked until its last particle has passed the plane through the
 * reference particle at path length ZSTOP, normal to the reference momentum there. The primary
 * beam takes its ZSTOP from the last TRACK ZSTOP entry, every other beam from its BEAM ZSTOP.
 * On a RING the primary beam can also have RUN TURNS: it is tracked until its reference particle
 * has passed its launch plane that many times (ParticleContainer::getTurns()). The primary beam
 * can also have TRACK EKINSTOP: it is tracked until the kinetic energy of its reference particle
 * is at or above it. A beam with more than one of these stops at whichever comes first. A beam
 * with UNTILMAXSTEPS keeps the run going until MAXSTEPS is used up. A beam with none of these is
 * tracked while the run lasts.
 */
struct BeamStop {
    /// RUN TURNS: forward passes of the reference through its launch plane; empty without TURNS.
    std::optional<unsigned long long> turns;
    /// TRACK or BEAM ZSTOP: path length [m] of the stop plane; empty without ZSTOP.
    std::optional<double> zStop;
    /// TRACK EKINSTOP: kinetic energy [eV] of the reference at which the beam stops; empty
    /// without EKINSTOP.
    std::optional<double> ekinStop;
    /// UNTILMAXSTEPS: keep the run going until MAXSTEPS for this beam.
    bool untilMaxSteps = false;
    /// The reference reached zStop; planeOrigin and planeNormal are set.
    bool planeSet = false;
    /// Lab position [m] of the stop plane.
    Vector_t<double, 3> planeOrigin = Vector_t<double, 3>(0.0);
    /// Lab unit vector normal to the stop plane.
    Vector_t<double, 3> planeNormal = Vector_t<double, 3>(0.0);
    /// Tracking of this beam is done
    bool done = false;
};

namespace beam_stop {

    /// Whether a reference at path length @p sPos has reached @p zStop, to half a step @p drift.
    inline bool reached(const double sPos, const double zStop, const double drift) {
        return sPos > zStop - 0.5 * drift;
    }

    /**
     * @brief Put the stop plane at path length zStop.
     *
     * The reference is within half a step of zStop; the plane origin is moved along the
     * reference momentum by the remaining path length.
     * @param stop Beam whose zStop is set.
     * @param position Reference position in the lab [m].
     * @param momentum Reference momentum in the lab (beta gamma), nonzero.
     * @param sPos Reference path length [m].
     */
    inline void setPlane(
            BeamStop& stop, const Vector_t<double, 3>& position,
            const Vector_t<double, 3>& momentum, const double sPos) {
        const Vector_t<double, 3> normal = momentum / euclidean_norm(momentum);
        stop.planeNormal                 = normal;
        stop.planeOrigin                 = position + (*stop.zStop - sPos) * normal;
        stop.planeSet                    = true;
    }

    /**
     * @brief Smallest signed distance (r - origin) . normal of the first @p count positions.
     * @return Infinity when @p count is zero, so an empty beam counts as passed.
     */
    template <class View>
    double minDistanceToPlane(
            const View& positions, const std::size_t count, const Vector_t<double, 3>& origin,
            const Vector_t<double, 3>& normal) {
        double minimum = std::numeric_limits<double>::infinity();
        Kokkos::parallel_reduce(
                "beam_stop::minDistanceToPlane", count,
                KOKKOS_LAMBDA(const std::size_t i, double& local) {
                    const Vector_t<double, 3> d = positions(i) - origin;
                    const double distance = d(0) * normal(0) + d(1) * normal(1) + d(2) * normal(2);
                    local                 = distance < local ? distance : local;
                },
                Kokkos::Min<double>(minimum));
        return minimum;
    }

    /**
     * @brief Whether the run ends before MAXSTEPS is used up.
     *
     * True when at least one beam has a ZSTOP, TURNS or EKINSTOP, every beam with one of them is
     * done, and no beam has UNTILMAXSTEPS. Without any of them the run ends by MAXSTEPS.
     */
    inline bool runFinished(const std::vector<BeamStop>& stops) {
        bool anyStopRule = false;
        for (const BeamStop& stop : stops) {
            if (stop.untilMaxSteps) return false;
            if (stop.zStop || stop.turns || stop.ekinStop) {
                anyStopRule = true;
                if (!stop.done) return false;
            }
        }
        return anyStopRule;
    }

}  // namespace beam_stop

/**
 * @brief The stop rules of a run: the DT segment switch of the primary reference, the ZSTOP
 *        plane, the TURNS and the EKINSTOP of each beam, the beams that are done and the end of
 *        the run.
 *
 * BeamStops holds one BeamStop per particle container in stops_m; buildTracking() makes them from
 * the input. ParallelTracker owns the BeamStops and passes in the bunch and the step-size
 * schedule, which BeamStops only reads.
 */
class BeamStops {
public:
    /// What applyStopRules() decided after a step.
    struct StopRules {
        /// The primary reference reached the sStop of its DT segment.
        bool switchSegment = false;
        /// Every beam with a ZSTOP, TURNS or EKINSTOP is done, or a reference particle hit an
        /// element.
        bool runFinished = false;
    };

    explicit BeamStops(std::vector<BeamStop> stops) : stops_m(std::move(stops)) {}

    /// Keep one stop per container and print when each beam stops.
    void announce(std::size_t nContainers);

    /**
     * @brief After a step: the DT segment switch of the primary reference, the ZSTOP planes the
     *        references reached, the beams whose last particle passed their plane or whose
     *        reference made its TURNS or reached its EKINSTOP, and whether the run ends, with the
     *        messages that say why.
     *        Collective.
     * @param referenceHit Whether a reference particle hit an element on this rank; reduced over
     *        the ranks here.
     */
    StopRules applyStopRules(
            PartBunch_t& bunch, const StepSizeConfig& stepSizes, bool referenceHit);

    /// When tracking ends: say, for each beam that is not done, how many of its TURNS it made
    /// and which kinetic energy its reference reached of its EKINSTOP.
    void reportUnfinishedStops(const PartBunch_t& bunch) const;

    /// Per container.
    [[nodiscard]] const std::vector<BeamStop>& stops() const { return stops_m; }

private:
    /**
     * @brief Mark a beam done once its reference has made its TURNS, its reference's kinetic
     *        energy is at or above its EKINSTOP, or every particle has passed its stop plane.
     *        Collective.
     */
    void updateBeamStops(PartBunch_t& bunch);

    /**
     * @brief The kinetic energy [eV] of the reference particle of @p pc.
     * @param where Named in the error if @p pc has no reference particle data.
     */
    static double kineticEnergy(const ParticleContainer_t& pc, const std::string& where);

    std::vector<BeamStop> stops_m;
};

#endif  // OPALX_BEAM_STOP_H
