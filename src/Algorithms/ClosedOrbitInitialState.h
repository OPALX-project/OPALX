#ifndef OPAL_CLOSED_ORBIT_INITIAL_STATE_H
#define OPAL_CLOSED_ORBIT_INITIAL_STATE_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include "Algorithms/CoordinateSystemTrafo.h"
#include "Algorithms/PartData.h"
#include "Utilities/OpalException.h"

class Beamline;

/** Immutable-by-value COF launch snapshot, in laboratory metres and p/(mc).
 * section maps laboratory coordinates to the COF Poincare section. The bunch
 * frame is the shortest rotation from section +z to the solved momentum; local
 * particle momenta include their full longitudinal momentum, not a delta-p.
 * This rigid placement changes neither momentum norms nor internal distances.
 * It supplies an external-field orbit, not a space-charge matched distribution.
 */
struct ClosedOrbitInitialState {
    ippl::Vector<double, 3> position{0.0, 0.0, 0.0}, momentum{0.0, 0.0, 0.0};
    CoordinateSystemTrafo section;
    double time = 0, massEV = 0, chargeE = 0;
    std::string line, species, json;

    /** Capture/compare the live static-magnetic lattice at the COF/TRACK handoff.
     * Compares ordered native configuration values, including nested placement,
     * apertures, field strengths and fringe models. Occurrence cloning, diagnostic
     * output settings, preparation-assigned member tags and runtime map caches do not change the
     * signature. The outer sequence topology remains part of the comparison. Immutable loaded map
     * identity is pinned by plain-memory tokens in the snapshot; changing a cached file alone does
     * not reload it. This process-local signature is not serialized as physics data.
     * Unsupported field models fail closed until their configuration is covered.
     */
    void captureLattice(const Beamline& lattice);
    void validateLattice(const Beamline& lattice) const;

    /// Validate species, charge, mass and reference momentum without changing BEAM.
    void validate(
            const std::string& ring, const std::string& particle, const PartData& reference) const {
        const auto equal = [](double a, double b) {
            return std::isfinite(a) && std::isfinite(b)
                   && std::abs(a - b) <= 64 * std::numeric_limits<double>::epsilon()
                                                 * std::max(std::abs(a), std::abs(b));
        };
        if (ring != line || particle != species || !equal(massEV, reference.getM())
            || !equal(chargeE, reference.getQ())
            || !equal(
                    std::hypot(momentum[0], momentum[1], momentum[2]),
                    reference.getP() / reference.getM()))
            throw OpalException(
                    "INITIALORBIT", "COF lattice, species or energy does not match TRACK.");
    }

private:
    std::string latticeConfiguration_m;
    std::vector<std::shared_ptr<const void>> latticeTokens_m;

public:
    /// Laboratory-to-orbit rigid frame; forward momentum fixes its transverse roll.
    CoordinateSystemTrafo frame() const {
        const ippl::Vector<double, 3> p = section.rotateTo(momentum);
        const double norm               = std::hypot(p[0], p[1], p[2]);
        if (!std::isfinite(norm) || norm <= 0 || p[2] <= 0 || !std::isfinite(time))
            throw OpalException("INITIALORBIT", "Invalid forward COF launch state.");
        for (unsigned d = 0; d < 3; ++d)
            if (!std::isfinite(position[d]))
                throw OpalException("INITIALORBIT", "Nonfinite COF launch position.");
        Quaternion align(1 + p[2] / norm, -p[1] / norm, p[0] / norm, 0);
        align.normalize();
        return CoordinateSystemTrafo(position, align.conjugate() * section.getRotation());
    }
};
#endif
