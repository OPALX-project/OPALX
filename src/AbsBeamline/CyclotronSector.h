#ifndef OPALX_CYCLOTRONSECTOR_H
#define OPALX_CYCLOTRONSECTOR_H

#include "AbsBeamline/FieldmapElement.h"
#include "Fields/PSI2DMagnetoStatic.h"

#include <Kokkos_Core.hpp>
#include <Kokkos_DualView.hpp>

#include <optional>
#include <string>
#include <vector>

/**
 * @brief A trim coil of type PSI-BFIELD-MIRRORED: a correction coil that adds a fixed radial
 *        profile to the field of a cyclotron sector.
 *
 * rmin and rmax shape the profile; they are not limits, the profile has tails on both sides.
 * The profile is mirrored about the middle of rmin and rmax.
 */
struct TrimCoil {
    /// Inner radius of the profile [m].
    double rmin = 0.0;
    /// Outer radius of the profile [m].
    double rmax = 0.0;
    /// Strength [T]; 0 adds nothing.
    double bmax = 0.0;
    /// Slope of the profile [1/m].
    double slope = 0.0;

    /**
     * @brief Add the coil's field at radius @p r and height @p y.
     *
     * With q = slope*(r - rmin) below the middle of rmin and rmax and slope*(rmax - r) above it,
     * u = 1/(1 + 10^(0.03*(q - 4))) and v = 1/(1 + 10^(-0.2*(q - 8))):
     * @code
     * dB_y = bmax*(-3 + 3u + 5v)/2.78
     * dB_r = y*bmax*slope*ln(10)*(-0.09*u*(1 - u) + v*(1 - v))/2.78
     * @endcode
     * dB_r keeps its sign on the outer half, as in OPAL, so there it is not the derivative of
     * dB_y.
     *
     * @param r Radius [m].
     * @param y Height above the median plane [m].
     * @param br Radial field [T], added to.
     * @param by Vertical field [T], added to.
     */
    KOKKOS_INLINE_FUNCTION void add(double r, double y, double& br, double& by) const {
        if (bmax == 0) return;
        const double q = (2 * r < rmin + rmax ? r - rmin : rmax - r) * slope;
        const double u = 1 / (1 + Kokkos::pow(10.0, 0.03 * (q - 4)));
        const double v = 1 / (1 + Kokkos::pow(10.0, -0.2 * (q - 8)));
        by += bmax * (-3 + 3 * u + 5 * v) / 2.78;
        br += y * bmax * slope * Kokkos::log(10.0) * (-0.09 * u * (1 - u) + v * (1 - v)) / 2.78;
    }
};

/**
 * @class CyclotronSector
 * @brief One magnet sector of a cyclotron: a PSI sector map of the vertical field in the
 *        median plane (PSI2DMagnetoStatic).
 *
 * The element's frame is the map's frame: origin at the machine centre, y up, and the sector
 * covers the angles theta = atan2(z, x) from 0 to the end of the map's angle range, up to the
 * full circle. All sectors of a machine share X, Z and differ in THETA. The field acts for
 * VMIN < y < VMAX within the map's radial range; nothing is deleted.
 *
 * Field, lookup box and placement are those of FieldmapElement. This class adds the checks of
 * SYM, RMIN and RMAX against the map where they are given, the vertical range through
 * getFieldMapRange(), and the trim coils: inside the field region and the map's range, each coil
 * adds its profile. The coils are not scaled by BSCALE.
 */
class CyclotronSector : public FieldmapElement {
public:
    /// @param name The element name.
    explicit CyclotronSector(const std::string& name);

    ElementType getType() const override;

    /// @brief The map's field as FieldmapElement adds it, then the trim coils.
    void apply(const std::shared_ptr<ParticleContainer_t>& pc, const StepTime& time) override;

    /// @brief The map's field as FieldmapElement adds it, then the trim coils.
    void applyOnHost(
            const Vector_t<double, 3>& R, double t, Vector_t<double, 3>& E,
            Vector_t<double, 3>& B) override;

    /**
     * @brief Load the map as FieldmapElement does, then check it against SYM, RMIN and RMAX.
     * @throws GeneralOpalException naming the element if SYM is given and the map's angle range
     *         differs from 2*pi/SYM by more than 1e-8 rad, or if RMIN or RMAX is given and
     *         differs from the map's first or last radius by more than 1e-10 m.
     */
    void initialise(PartBunch_t* bunch) override;

    /// @brief The map's range with y from VMIN to VMAX.
    std::optional<ApertureShape> getFieldMapRange() const override;

    /**
     * @brief Number of equal sectors in the full circle; if given, the map must cover
     *        2*pi/symmetry. An empty value is not checked.
     */
    void setSymmetry(std::optional<int> symmetry);

    /// @brief Vertical range [m] of the field.
    void setVerticalRange(double vmin, double vmax);

    /// @brief First and last radius [m] the map must have; an empty value is not checked.
    void setRadii(std::optional<double> rmin, std::optional<double> rmax);

    /// @brief The trim coils that act on this sector.
    void setTrimCoils(const std::vector<TrimCoil>& coils);

private:
    /**
     * @brief Add the field of @p coils at @p R to @p B if @p R is in @p regions' field region
     *        and in the map's range. Used by the kernel of apply() and by applyOnHost().
     * @param coils The coils, host or device view.
     * @param grid The map's grid.
     * @param regions The element's regions.
     * @param R Position in the element's frame [m].
     * @param B Magnetic field [T], added to.
     */
    template <class View>
    KOKKOS_INLINE_FUNCTION static void addCoils(
            const View& coils, const PSI2DMagnetoStatic::Grid& grid, const ElementRegions& regions,
            const Vector_t<double, 3>& R, Vector_t<double, 3>& B) {
        double r = 0.0, theta = 0.0;
        if (!regions.inFieldRegion(R) || !grid.polar(R, r, theta)) return;
        double br = 0.0, by = 0.0;
        for (size_t k = 0; k < coils.extent(0); ++k) {
            coils(k).add(r, R(1), br, by);
        }
        B(0) += br * R(0) / r;
        B(1) += by;
        B(2) += br * R(2) / r;
    }

    /// @brief The map's grid; the map must be loaded.
    PSI2DMagnetoStatic::Grid grid() const;

    /// Number of equal sectors in the full circle, if given.
    std::optional<int> symmetry_m;

    /// Lower end of the vertical range [m].
    double vmin_m = -0.05;

    /// Upper end of the vertical range [m].
    double vmax_m = 0.05;

    /// First radius the map must have [m], if given.
    std::optional<double> rmin_m;

    /// Last radius the map must have [m], if given.
    std::optional<double> rmax_m;

    /// The trim coils, for host and device.
    Kokkos::DualView<TrimCoil*> coils_m;
};

#endif  // OPALX_CYCLOTRONSECTOR_H
