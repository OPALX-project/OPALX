#ifndef OPALX_OpalEnge_HH
#define OPALX_OpalEnge_HH

#include "AbstractObjects/Definition.h"

class ObjectValues;

/**
 * @class OpalEnge
 * @brief The ENGE definition: an Enge end field model. A SCALINGFFAMAGNET names it in
 *        END_FIELD_MODEL.
 *
 * At RUN, registerModel() makes the model and stores it by name in the
 * endfieldmodel::EndFieldModelManager, where OpalScalingFFAMagnet::build() looks it up.
 */
class OpalEnge : public Definition {
public:
    /// The attributes of class OpalEnge.
    enum {
        LENGTH,         // Length of the central region.
        FRINGE_LENGTH,  // E-fold length of the fringe field.
        COEFFICIENTS,   // Polynomial coefficients of the Enge function.
        SIZE
    };

    /// @brief Exemplar constructor.
    OpalEnge();

    ~OpalEnge() override;

    /**
     * @brief Make the Enge model of input object @p values, with x0 = LENGTH / 2, and store it
     *        under its name. Called by buildElements() at RUN.
     * @param values The attribute values of the ENGE definition.
     */
    static void registerModel(const ObjectValues& values);

private:
    // Not implemented.
    OpalEnge(const OpalEnge&);
    void operator=(const OpalEnge&);
};

#endif  // OPALX_OpalEnge_HH
