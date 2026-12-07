#ifndef OPALX_PSI2DMAGNETOSTATIC_H
#define OPALX_PSI2DMAGNETOSTATIC_H

#include "Fields/Fieldmap.h"
#include "Physics/Physics.h"

#include <Kokkos_Core.hpp>
#include <Kokkos_DualView.hpp>

#include <istream>
#include <string>

/**
 * @class PSI2DMagnetoStatic
 * @brief Reader for PSI sector maps: the vertical field F(r, theta) of one cyclotron sector in the
 *        median plane, on a polar grid.
 *
 * The file gives radii in mm, angles in degrees and the field in kG; a negative step means
 * 1/|step|. The first angle must be 0. Per radius the file has four blocks of nt values; only
 * the first, F, is kept. dF/dr and dF/dtheta at the nodes come from a five-point stencil over F,
 * one-sided at the ends of both axes (the angle is not treated as periodic).
 *
 * The map's frame has its origin at the machine centre and y up, with r = sqrt(x^2 + z^2) and
 * theta = atan2(z, x), plus 2*pi where atan2 is negative. The map has field where
 * rmin <= r <= rmin + (nr - 1)*dr and 0 <= theta < nt*dtheta, at any y. nt*dtheta is at most
 * 2*pi; a map that covers the full circle has field at every angle. With s the scale, F and its
 * derivatives interpolated linearly in r and theta:
 * @code
 * B_y = s*F    B_r = s*y*dF/dr    B_theta = s*(y/r)*dF/dtheta
 * @endcode
 *
 * @note The file has no keyword line, so Fieldmap::getFieldmap() must be given the format
 *       TPSI2DMagnetoStatic.
 */
class PSI2DMagnetoStatic : public Fieldmap {
public:
    /**
     * @brief The polar grid of the map.
     */
    struct Grid {
        /// Smallest radius [m].
        double rmin = 0.0;
        /// Radial step [m].
        double dr = 0.0;
        /// Angle step [rad].
        double dtheta = 0.0;
        /// Number of radii.
        int nr = 0;
        /// Number of angles in the file.
        int nt = 0;

        /**
         * @brief r and theta of a point, and whether it is inside the map's range.
         * @param R Position in the map's frame [m].
         * @param r Output radius [m].
         * @param theta Output angle [rad], from atan2(z, x), plus 2*pi where that is negative.
         * @return true if rmin <= r <= rmin + (nr - 1)*dr and theta < nt*dtheta. If nt*dtheta is
         * within fullCircleTolerance of 2*pi, every angle is inside. NaN and infinite positions
         * are outside.
         */
        KOKKOS_INLINE_FUNCTION bool polar(
                const Vector_t<double, 3>& R, double& r, double& theta) const {
            r     = Kokkos::sqrt(R(0) * R(0) + R(2) * R(2));
            theta = Kokkos::atan2(R(2), R(0));
            if (theta < 0.0) theta += Physics::two_pi;
            const double angleRange = nt * dtheta;
            return r >= rmin && r <= rmin + (nr - 1) * dr
                   && (theta < angleRange || angleRange >= Physics::two_pi - fullCircleTolerance)
                   && Kokkos::isfinite(R(1));
        }
    };

    /**
     * @brief How far [m] the reported box reaches beyond the sector, on every side but z = 0.
     *
     * An element's field region leaves out both x edges and the upper z edge of its box
     * (ElementRegions), but the map has field on or next to them. 1e-9 m is far above the
     * rounding of positions of a few metres (about 1e-15 m) and far below a grid step.
     */
    static constexpr double boxMargin = 1e-9;

    /**
     * @brief How far [rad] the angle range nt*dtheta may be above 2*pi; a map whose angle range
     *        is this close to 2*pi covers the full circle.
     */
    static constexpr double fullCircleTolerance = 1e-8;

    /// @brief The map's grid.
    Grid getGrid() const { return grid_m; }

    /**
     * @brief The stored values, (radius i, angle j, k) with k = 0, 1, 2 for F [T], dF/dr [T/m]
     *        and dF/dtheta [T/rad]. Column j = nt repeats column 0. Empty until readMap().
     */
    const Kokkos::DualView<double***>& getData() const { return data_m; }

    void applyField(
            std::shared_ptr<ParticleContainer_t> pc, double scale = 1.0, double escale = 1.0,
            const ElementRegions& regions = ElementRegions()) override;

    bool getFieldstrength(
            const Vector_t<double, 3>& R, Vector_t<double, 3>& E,
            Vector_t<double, 3>& B) const override;

    /// @note Not implemented, throws.
    bool getFieldDerivative(
            const Vector_t<double, 3>& R, Vector_t<double, 3>& E, Vector_t<double, 3>& B,
            const DiffDirection& dir) const override;

    /// @brief The z range of the box around the sector, see getBox().
    void getFieldDimensions(double& zBegin, double& zEnd) const override;

    /// @brief The box around the sector, see getBox(); y has no limit.
    void getFieldDimensions(
            double& xIni, double& xFinal, double& yIni, double& yFinal, double& zIni,
            double& zFinal) const override;

    /// @brief A rectangle in x as in getBox(); y has no limit.
    std::optional<ApertureShape> getTransverseRange() const override;

    /// @brief Same test as Grid::polar().
    bool isInside(const Vector_t<double, 3>& r) const override;

    /// @brief True: the field does not change with time.
    bool isStatic() const override { return true; }

    /// @note Does nothing.
    void swap() override;

    void getInfo(Inform* msg) override;

    /// @note Not implemented, throws.
    double getFrequency() const override;

    /// @note Not implemented, throws.
    void setFrequency(double freq) override;

private:
    /// @param aFilename Path to the map file.
    explicit PSI2DMagnetoStatic(const std::string& aFilename);
    ~PSI2DMagnetoStatic();

    void readMap() override;
    void freeMap() override;

    /**
     * @brief Read the header from @p in into grid_m and check it.
     *
     * Leaves @p in at the first value of the first radius.
     */
    void readGrid(std::istream& in);

    /**
     * @brief Throw the error for a file that does not have the PSI sector map layout.
     */
    [[noreturn]] void invalidFile() const;

    /**
     * @brief Read and drop @p n words from @p in; invalidFile() if the file ends first.
     */
    void skipTokens(std::istream& in, int n) const;

    /**
     * @brief Add the map's field at @p R to @p B.
     *
     * Used by the device kernel in applyField() and by getFieldstrength() on the host.
     *
     * @param data F [T], dF/dr [T/m], dF/dtheta [T/rad] as returned by getData(), host or device.
     * @param grid The map's grid.
     * @param scale Multiplier on the field.
     * @param R Position in the map's frame [m].
     * @param B Magnetic field [T], added to.
     * @return false, with @p B unchanged, if @p R is outside the map's range.
     */
    template <class View>
    KOKKOS_INLINE_FUNCTION static bool computeField(
            const View& data, const Grid& grid, double scale, const Vector_t<double, 3>& R,
            Vector_t<double, 3>& B) {
        double r = 0.0, theta = 0.0;
        if (!grid.polar(R, r, theta)) {
            return false;
        }
        const double u      = (r - grid.rmin) / grid.dr;
        const double v      = theta / grid.dtheta;
        const double y      = R(1);
        const double bY     = scale * interpolate(data, 0, u, v, grid.nr, grid.nt);
        const double bR     = scale * y * interpolate(data, 1, u, v, grid.nr, grid.nt);
        const double bTheta = scale * y / r * interpolate(data, 2, u, v, grid.nr, grid.nt);
        B(0) += bR * R(0) / r - bTheta * R(2) / r;
        B(1) += bY;
        B(2) += bR * R(2) / r + bTheta * R(0) / r;
        return true;
    }

    /**
     * @brief Bilinear interpolation of channel @p channel at fractional indices @p u (radius)
     *        and @p v (angle). The caller checks the range.
     */
    template <class View>
    KOKKOS_INLINE_FUNCTION static double interpolate(
            const View& data, int channel, double u, double v, int nr, int nt) {
        int i = static_cast<int>(u), j = static_cast<int>(v);
        if (i >= nr - 1) i = nr - 2;
        if (j >= nt) j = nt - 1;
        const double a = u - i, b = v - j;
        return (1 - a) * (1 - b) * data(i, j, channel) + a * (1 - b) * data(i + 1, j, channel)
               + (1 - a) * b * data(i, j + 1, channel) + a * b * data(i + 1, j + 1, channel);
    }

    /**
     * @brief The box around the sector [m]: the smallest and largest x and z over the radii
     *        rmin .. rmax and the angles 0 .. alpha, alpha = nt*dtheta, grown by boxMargin on
     *        every side but z = 0. For alpha <= pi the box starts at z = 0, on the edge
     *        theta = 0, and the field region includes its start.
     */
    void getBox(double& xMin, double& xMax, double& zMin, double& zMax) const;

    /// The map's grid.
    Grid grid_m;

    /// F [T], dF/dr [T/m], dF/dtheta [T/rad] of size (nr, nt + 1, 3).
    Kokkos::DualView<double***> data_m;

    friend class Fieldmap;
};

#endif  // OPALX_PSI2DMAGNETOSTATIC_H
