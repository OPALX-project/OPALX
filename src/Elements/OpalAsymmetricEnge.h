#ifndef OPALX_OpalAsymmetricEnge_HH
#define OPALX_OpalAsymmetricEnge_HH

#include "AbstractObjects/Definition.h"

class ObjectValues;

/**
 * @class OpalAsymmetricEnge
 * @brief The ASYMMETRIC_ENGE definition: an Enge end field model with different parameters at
 *        the start and at the end. A SCALINGFFAMAGNET names it in END_FIELD_MODEL.
 *
 * At RUN, registerModel() makes the model and stores it by name in the
 * endfieldmodel::EndFieldModelManager, where OpalScalingFFAMagnet::build() looks it up.
 */
class OpalAsymmetricEnge : public Definition {
public:
    /// The attributes of class OpalAsymmetricEnge.
    enum {
        START_HALF_LENGTH,    // Offset of the central region from the start.
        START_FRINGE_LENGTH,  // E-fold length at the entrance.
        START_COEFFICIENTS,   // Enge coefficients at the entrance.
        END_HALF_LENGTH,      // Offset of the central region from the end.
        END_FRINGE_LENGTH,    // E-fold length at the exit.
        END_COEFFICIENTS,     // Enge coefficients at the exit.
        SIZE
    };

    /// @brief Exemplar constructor.
    OpalAsymmetricEnge();

    ~OpalAsymmetricEnge() override;

    /**
     * @brief Make the asymmetric Enge model of input object @p values, with the half lengths as
     *        given, and store it under its name. Called by buildElements() at RUN.
     * @param values The attribute values of the ASYMMETRIC_ENGE definition.
     */
    static void registerModel(const ObjectValues& values);

private:
    // Not implemented.
    OpalAsymmetricEnge(const OpalAsymmetricEnge&);
    void operator=(const OpalAsymmetricEnge&);
};

#endif  // OPALX_OpalAsymmetricEnge_HH
