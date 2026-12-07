#ifndef OPALX_OpalCyclotronSector_HH
#define OPALX_OpalCyclotronSector_HH

#include <memory>

#include "Elements/OpalElement.h"

class CyclotronSector;

/**
 * @class OpalCyclotronSector
 * @brief The CYCLOTRONSECTOR element: one magnet sector of a cyclotron, given by a PSI sector
 *        map of the vertical field in the median plane.
 *
 * The element's origin is the machine centre, so it is placed with a 6D pose (X, Y, Z, THETA,
 * PHI, PSI); ELEMEDGE and L are rejected. The field ends at VMIN, VMAX and at the radial range
 * of the map; APERTURE is rejected because the element deletes no particles. TRIMCOIL lists
 * the trim coils (OpalTrimCoil) that act on the sector.
 */
class OpalCyclotronSector : public OpalElement {
public:
    /// The attributes of class OpalCyclotronSector.
    enum {
        FMAPFN = COMMON,  // The field map filename.
        SYM,              // Number of equal sectors in the full circle, checked if given.
        RMIN,             // First radius of the map, checked if given.
        RMAX,             // Last radius of the map, checked if given.
        VMIN,             // Lower end of the vertical range.
        VMAX,             // Upper end of the vertical range.
        BSCALE,           // Multiplier on the map's field.
        TRIMCOIL,         // Names of the trim coils that act on the sector.
        SIZE
    };

    /// @brief Exemplar constructor.
    OpalCyclotronSector();

    ~OpalCyclotronSector() override;

    /// @brief Build the runtime element of one occurrence from its attribute values.
    static std::shared_ptr<ElementBase> build(const ObjectValues& values, double p0);

private:
    /// @brief Check @p values and set the fields of @p element from them.
    static void fill(CyclotronSector& element, const ObjectValues& values);

    // Not implemented.
    OpalCyclotronSector(const OpalCyclotronSector&);
    void operator=(const OpalCyclotronSector&);
};

#endif  // OPALX_OpalCyclotronSector_HH
