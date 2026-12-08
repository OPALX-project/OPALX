#ifndef OPALX_OpalProbe_HH
#define OPALX_OpalProbe_HH

#include <memory>

#include "Elements/OpalElement.h"

class Monitor;

/**
 * @class OpalProbe
 * @brief The PROBE element: a MONITOR with a range, which records the particles that pass a line
 *        in the horizontal plane of a ring or a cyclotron (Monitor).
 *
 * The probe is the plane z = 0 of the element's frame, passed toward +z. x runs along the probe
 * and y is vertical and not limited. A particle is recorded if it passes the plane at
 * RMIN <= x <= RMAX. It is placed with X, Y, Z, THETA, PHI, PSI or with ELEMEDGE, as any element.
 * TYPE, L and APERTURE are rejected: the probe records single particles, has no length and
 * deletes no particles.
 */
class OpalProbe : public OpalElement {
public:
    /// The attributes of class OpalProbe.
    enum {
        RMIN = COMMON,  // Start of the range along x.
        RMAX,           // End of the range along x.
        SIZE
    };

    /// @brief Exemplar constructor.
    OpalProbe();

    ~OpalProbe() override;

    /// @brief Build the runtime element of one occurrence from its attribute values.
    static std::shared_ptr<ElementBase> build(const ObjectValues& values, double p0);

private:
    /// @brief Check @p values and set the fields of @p element from them, in SI units.
    static void fill(Monitor& element, const ObjectValues& values);

    // Not implemented.
    OpalProbe(const OpalProbe&);
    void operator=(const OpalProbe&);
};

#endif  // OPALX_OpalProbe_HH
