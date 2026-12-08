#ifndef OPALX_OpalSingleGap_HH
#define OPALX_OpalSingleGap_HH

#include <memory>

#include "Elements/OpalElement.h"

class SingleGap;

/**
 * @class OpalSingleGap
 * @brief The SINGLEGAP element: the accelerating slit of a cyclotron cavity, a plane that changes
 *        the momentum of each particle that passes it once (SingleGap).
 *
 * The gap is the plane z = 0 of the element's frame, x runs along it and y is vertical. It is
 * placed with X, Y, Z, THETA, PHI, PSI or with ELEMEDGE, as any element. L and APERTURE are
 * rejected: the gap has no length and deletes no particles.
 */
class OpalSingleGap : public OpalElement {
public:
    /// The attributes of class OpalSingleGap.
    enum {
        FMAPFN = COMMON,  // The profile file.
        VOLT,             // Peak voltage.
        FREQ,             // Frequency.
        PHI0,             // Phase.
        GAPWIDTH,         // Width of the gap.
        RMIN,             // Start of the profile along x.
        RMAX,             // End of the profile along x.
        SIZE
    };

    /// @brief Exemplar constructor.
    OpalSingleGap();

    ~OpalSingleGap() override;

    /// @brief Build the runtime element of one occurrence from its attribute values.
    static std::shared_ptr<ElementBase> build(const ObjectValues& values, double p0);

private:
    /// @brief Check @p values and set the fields of @p element from them, in SI units.
    static void fill(SingleGap& element, const ObjectValues& values);

    // Not implemented.
    OpalSingleGap(const OpalSingleGap&);
    void operator=(const OpalSingleGap&);
};

#endif  // OPALX_OpalSingleGap_HH
