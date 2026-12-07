#ifndef OPALX_OpalTrimCoil_HH
#define OPALX_OpalTrimCoil_HH

#include "AbsBeamline/CyclotronSector.h"
#include "AbstractObjects/Definition.h"

#include <map>
#include <optional>
#include <string>

class ObjectValues;

/**
 * @class OpalTrimCoil
 * @brief The TRIMCOIL definition: a correction coil of a cyclotron. A CYCLOTRONSECTOR lists the
 *        coils that act on it by name.
 *
 * At RUN, registerModel() checks the values of each TRIMCOIL and stores them by name, where
 * OpalCyclotronSector::build() looks them up.
 */
class OpalTrimCoil : public Definition {
public:
    /// The attributes of class OpalTrimCoil.
    enum {
        TYPE,   // The coil type.
        RMIN,   // Inner radius of the profile.
        RMAX,   // Outer radius of the profile.
        BMAX,   // Strength.
        SLPTC,  // Slope of the profile.
        SIZE
    };

    /// @brief Exemplar constructor.
    OpalTrimCoil();

    ~OpalTrimCoil() override;

    /**
     * @brief Check the values of input object @p values and store the coil under its name.
     *        Called by buildElements() at RUN.
     * @throws OpalException naming the coil and the value if TYPE is not PSI-BFIELD-MIRRORED,
     *         a value is not finite, RMIN <= 0, RMAX <= RMIN or SLPTC <= 0.
     */
    static void registerModel(const ObjectValues& values);

    /// @brief The coil stored under @p name, or none.
    static std::optional<TrimCoil> getCoil(const std::string& name);

    /// @brief Remove every stored coil; a RUN starts with it.
    static void clearCoils();

private:
    /// The coils by name.
    static std::map<std::string, TrimCoil> coils_m;

    // Not implemented.
    OpalTrimCoil(const OpalTrimCoil&);
    void operator=(const OpalTrimCoil&);
};

#endif  // OPALX_OpalTrimCoil_HH
