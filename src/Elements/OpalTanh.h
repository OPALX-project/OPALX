#ifndef OPALX_OpalTanh_HH
#define OPALX_OpalTanh_HH

#include "AbstractObjects/Definition.h"

class ObjectValues;

/**
 * @class OpalTanh
 * @brief The TANH definition: a tanh end field model. A SCALINGFFAMAGNET names it in
 *        END_FIELD_MODEL.
 *
 * At RUN, registerModel() makes the model and stores it by name in the
 * endfieldmodel::EndFieldModelManager, where OpalScalingFFAMagnet::build() looks it up.
 */
class OpalTanh : public Definition {
public:
    /// The attributes of class OpalTanh.
    enum {
        LENGTH,         // Length of the central region.
        FRINGE_LENGTH,  // Decay length of the fringe region.
        SIZE
    };

    /// @brief Exemplar constructor.
    OpalTanh();

    ~OpalTanh() override;

    /**
     * @brief Make the tanh model of input object @p values, with x0 = LENGTH / 2, and store it
     *        under its name. Called by buildElements() at RUN.
     * @param values The attribute values of the TANH definition.
     */
    static void registerModel(const ObjectValues& values);

private:
    // Not implemented.
    OpalTanh(const OpalTanh&);
    void operator=(const OpalTanh&);
};

#endif  // OPALX_OpalTanh_HH
