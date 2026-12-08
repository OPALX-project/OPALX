/*
 *  Copyright (c) 2017, Chris Rogers
 *  All rights reserved.
 *  Redistribution and use in source and binary forms, with or without
 *  modification, are permitted provided that the following conditions are met:
 *  1. Redistributions of source code must retain the above copyright notice,
 *     this list of conditions and the following disclaimer.
 *  2. Redistributions in binary form must reproduce the above copyright notice,
 *     this list of conditions and the following disclaimer in the documentation
 *     and/or other materials provided with the distribution.
 *  3. Neither the name of STFC nor the names of its contributors may be used to
 *     endorse or promote products derived from this software without specific
 *     prior written permission.
 *
 *  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 *  AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 *  IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 *  ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
 *  LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 *  CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 *  SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 *  INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 *  CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 *  ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 *  POSSIBILITY OF SUCH DAMAGE.
 */

#ifndef OPALX_ScalingFFAMagnet_HH
#define OPALX_ScalingFFAMagnet_HH

#include "AbsBeamline/ElementBase.h"
#include "AbsBeamline/EndFieldModel/EndFieldModel.h"

#include <Kokkos_Core.hpp>

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <vector>

/**
 * @brief The parameters of a ScalingFFAMagnet that its field needs. The kernels take a copy.
 *
 * psi = phi - tanDelta * ln(r / |R0|) - phiStart is the angle measured from the spiral line
 * through the middle of the magnet.
 */
struct ScalingFFAMagnetConfig {
    /// Highest power of y the field expansion can hold.
    static constexpr size_t MaxOrder = 20;
    /// Number of stored expansion coefficients, (MaxOrder + 1) * (MaxOrder + 1).
    static constexpr size_t CoefficientCount = (MaxOrder + 1) * (MaxOrder + 1);

    /// tan(delta), with delta the spiral angle.
    double tanDelta_m = 0.;
    /// Radius R0 [m]. Positive: the magnet bends to the left (-x); negative: to the right (+x).
    double r0_m = 1.;
    /// Smallest radius with field [m].
    double rMin_m = 0.;
    /// Largest radius with field [m].
    double rMax_m = 0.;
    /// Angle phi of the middle of the magnet, psi = 0, at r = |R0| [rad].
    double phiStart_m = 0.;
    /// Largest |psi| with field [rad].
    double azimuthalExtent_m = 0.;
    /// Largest |y| with field [m].
    double verticalExtent_m = 0.;
    /// Highest power of y used in the field expansion.
    size_t maxOrder_m = 0;
    /// Field index k.
    double k_m = 0.;
    /// Dipole constant B0: the vertical field at r = |R0|, y = 0 where the end field is 1 [T].
    double Bz_m = 0.;
    /// Entry n * (MaxOrder + 1) + i is the factor of the i-th derivative of the end field in the
    /// term of the field expansion with (y / r)^n.
    Kokkos::Array<double, CoefficientCount> dfCoefficients_m{};

    /**
     * @brief Convert a point of the element frame to the five numbers the field needs.
     *
     * The centre of the ring is at (-R0, 0, 0). (0, y, 0) has the radius |R0| and phi = 0.
     * @param point Position (x, y, z) in the element frame [m].
     * @param cylindrical Set to [r, y, phi, |r / R0|, psi].
     */
    KOKKOS_INLINE_FUNCTION void getCylindricalCoordinates(
            const Vector_t<double, 3>& point, Vector_t<double, 5>& cylindrical) const {
        const double x          = point(0) + r0_m;
        const double r          = Kokkos::sqrt(x * x + point(2) * point(2));
        const double normalized = Kokkos::abs(r / r0_m);
        const double phi        = Kokkos::atan2(point(2), x * Kokkos::copysign(1., r0_m));
        cylindrical             = {
                r, point(1), phi, normalized,
                phi - tanDelta_m * Kokkos::log(normalized) - phiStart_m};
    }
};

/**
 * @class ScalingFFAMagnet
 * @brief Sector magnet of a scaling FFA with spiral ends.
 *
 * In the element frame the centre of the ring is at (-R0, 0, 0). A point has the radius r, the
 * height y and the angle phi around that centre; phi = 0 at the entrance z = 0 and grows along
 * +z. On the midplane the field is
 * @code
 * B_y = B0 (r / |R0|)^k f(psi),   psi = phi - tanDelta * ln(r / |R0|) - phiStart
 * @endcode
 * with f the end field model. Off the midplane the field is a power series in y / r up to the
 * power maxOrder (calculateDfCoefficients()).
 *
 * The field acts where getRegions().fieldAppliesAt() holds for the coordinates of
 * regionCoordinates(): rMin < r < rMax, |y| < verticalExtent and
 * -azimuthalExtent <= psi < azimuthalExtent. The magnet deletes no particles.
 */
class ScalingFFAMagnet : public ElementBase {
public:
    /**
     * @brief Constructor with given name. The geometry is an arc of length 1 m and radius 1 m
     *        until setupEndField() sets it.
     * @param name The element name.
     */
    explicit ScalingFFAMagnet(const std::string& name);

    /**
     * @brief Get the element type.
     * @return ElementType::SCALINGFFAMAGNET.
     */
    ElementType getType() const override;

    /**
     * @brief Store the bunch, call initialise() and mark the element as online.
     * @param bunch The reference particle bunch.
     */
    void initialise(PartBunch_t* bunch) override;

    /**
     * @brief Compute the field expansion coefficients and tell the end field model the highest
     *        derivative it must give. Call after changing any field parameter.
     * @throws GeneralOpalException if no end field model is set.
     */
    void initialise();

    /**
     * @brief Add this magnet's field to the magnetic field of every particle.
     *
     * Does nothing if the dipole constant is 0.
     * @param pc The particles, in the element frame.
     * @param time Not used: the field is static.
     */
    void apply(const std::shared_ptr<ParticleContainer_t>& pc, const StepTime& time) override;

    /**
     * @brief Add this magnet's field at one point to B; see ElementBase::applyOnHost().
     * @param R Position in the element frame [m].
     * @param t Not used: the field is static.
     * @param E Electric field, not changed.
     * @param B Magnetic field [T], added to.
     */
    void applyOnHost(
            const Vector_t<double, 3>& R, double t, Vector_t<double, 3>& E,
            Vector_t<double, 3>& B) override;

    /**
     * @brief Set B to this magnet's field at R.
     *
     * B is zero outside the field region or when the dipole constant is 0.
     * @param R Position in the element frame [m].
     * @param B Set to the magnetic field (Bx, By, Bz) [T].
     */
    void getFieldValue(const Vector_t<double, 3>& R, Vector_t<double, 3>& B) const;

    /**
     * @brief Convert a point of the element frame to [r, y, phi, |r / R0|, psi].
     *
     * (0, y, 0) has the radius |R0| and phi = 0. If R0 is positive the magnet bends to the left
     * (anticlockwise), if negative to the right (clockwise).
     * @param R Position (x, y, z) in the element frame [m].
     * @param Rcyl Set to [r, y, phi, |r / R0|, psi].
     */
    void getCylindricalCoordinates(const Vector_t<double, 3>& R, Vector_t<double, 5>& Rcyl) const;

    /**
     * @brief The field window in the z of regionCoordinates(): |R0| (phiStart - azimuthalExtent)
     *        to |R0| (phiStart + azimuthalExtent).
     * @param zBegin Set to the start of the window [m].
     * @param zEnd Set to the end of the window [m].
     */
    void getFieldExtent(double& zBegin, double& zEnd) const override;

    /**
     * @brief The field range across, in the x and y of regionCoordinates(): x from rMin - |R0|
     *        to rMax - |R0|, |y| up to verticalExtent. Nothing outside it is deleted.
     * @return A rectangle.
     */
    std::optional<ApertureShape> getFieldMapRange() const override;

    /**
     * @brief Whether the field acts at r: getRegions().fieldAppliesAt() in the coordinates of
     *        regionCoordinates().
     * @param r Position in the element frame [m].
     */
    bool isInside(const Vector_t<double, 3>& r) const override;

    /**
     * @brief Boxes in the element frame that together contain every point where isInside()
     *        holds.
     *
     * The radius range is cut into bands in which the spiral turns the ends by at most 0.1 rad;
     * getAnnularSupportBoxes() covers each band. All boxes are 1e-6 m larger in radius, height
     * and length than the region. If rMin <= 0 it is one box around the disc of radius rMax.
     * @param reach Not used: the magnet deletes no particles.
     * @return The boxes; none if the region is empty.
     */
    std::vector<SupportBox> getLocalSupportBoxes(double reach) const override;

    /**
     * @brief The coordinates in which getRegions() tests a point.
     *
     * x = r - |R0| (radial offset from R0, positive outward), y = y, and
     * z = |R0| (phi - tanDelta * ln(r / |R0|)) = |R0| (psi + phiStart), the length along the
     * circle of radius |R0| from the entrance with the spiral taken out.
     * @param config The magnet parameters.
     * @param cylindrical [r, y, phi, |r / R0|, psi] from getCylindricalCoordinates().
     * @return (x, y, z) [m].
     */
    KOKKOS_INLINE_FUNCTION static Vector_t<double, 3> regionCoordinates(
            const ScalingFFAMagnetConfig& config, const Vector_t<double, 5>& cylindrical) {
        const double r0 = Kokkos::abs(config.r0_m);
        return Vector_t<double, 3>(
                {cylindrical[0] - r0, cylindrical[1], r0 * (cylindrical[4] + config.phiStart_m)});
    }

    /**
     * @brief The field in cylindrical components at a point, without any range test.
     *
     * The caller tests the range (getRegions()).
     * @param config The magnet parameters.
     * @param derivatives Derivatives 0 to maxOrder of the end field at psi; a host or device
     *        view, or a row of one (its type depends on the view).
     * @param rCyl [r, y, phi, |r / R0|, psi] from getCylindricalCoordinates().
     * @param B Set to (Br, By, Bphi) [T].
     */
    template <class C>
    KOKKOS_INLINE_FUNCTION static void getFieldValueCylindrical(
            const ScalingFFAMagnetConfig& config, const C& derivatives,
            const Vector_t<double, 5>& rCyl, Vector_t<double, 3>& B) {
        double r          = rCyl[0];
        double z          = rCyl[1];
        double normRadius = rCyl[3];
        B                 = {0.0, 0.0, 0.0};
        double h          = Kokkos::pow(normRadius, config.k_m) * config.Bz_m;
        if (z == 0) {
            B[1] = (config.dfCoefficients_m[0] * derivatives(0)) * h;
            return;
        }
        const double verticalRatio = z / r;
        double verticalPower       = 1;
        for (size_t n = 0; n <= config.maxOrder_m; n += 2) {
            double f2n = 0;
            Vector_t<double, 3> deltaB({0., 0., 0.});
            for (size_t i = 0; i <= n; ++i) {
                f2n += config.dfCoefficients_m[n * (ScalingFFAMagnetConfig::MaxOrder + 1) + i]
                       * derivatives(i);
            }
            deltaB[1] = f2n * h * verticalPower;
            if (config.maxOrder_m >= n + 1) {
                double f2nplus1 = 0;
                for (size_t i = 0; i <= n + 1; ++i) {
                    f2nplus1 += config.dfCoefficients_m
                                        [(n + 1) * (ScalingFFAMagnetConfig::MaxOrder + 1) + i]
                                * derivatives(i);
                }
                deltaB[0] = (f2n * (config.k_m - n) / (n + 1) - config.tanDelta_m * f2nplus1) * h
                            * (verticalPower * verticalRatio);  // Br
                deltaB[2] = f2nplus1 * h * (verticalPower * verticalRatio);
            }
            B += deltaB;
            verticalPower *= verticalRatio * verticalRatio;
        }
    }

    /**
     * @brief Turn a field in cylindrical components into the element frame.
     * @param config The magnet parameters.
     * @param Rcyli [r, y, phi, |r / R0|, psi] of the point.
     * @param Bcyli The field (Br, By, Bphi) [T].
     * @param Bi Set to the field (Bx, By, Bz) [T].
     */
    KOKKOS_INLINE_FUNCTION static void rotateBfield(
            const ScalingFFAMagnetConfig& config, const Vector_t<double, 5>& Rcyli,
            const Vector_t<double, 3>& Bcyli, Vector_t<double, 3>& Bi) {
        double phi = Rcyli[2];
        Bi[1]      = Bcyli[1];
        Bi[0]      = Kokkos::copysign(1.0, config.r0_m)
                * (Bcyli[0] * Kokkos::cos(phi) - Bcyli[2] * Kokkos::sin(phi));
        Bi[2] = Bcyli[0] * Kokkos::sin(phi) + Bcyli[2] * Kokkos::cos(phi);
    }

    /**
     * @brief Set up the end field from a named end field model and the geometry from it.
     *
     * The magnet keeps a copy of @p model, rescaled from metres along R0 to radians and
     * initialised. If the azimuthal extent is negative it becomes 5 end lengths plus half the
     * centre length. The geometry becomes an arc of the centre length times |R0| with the
     * curvature 1 / R0, and phiStart half the centre length.
     * @param model The end field model in metres, as defined in the input.
     */
    void setupEndField(const endfieldmodel::EndFieldModel& model);

    /**
     * @brief Get the end field model.
     * @return The model, in radians; empty if none was set.
     */
    std::shared_ptr<endfieldmodel::EndFieldModel> getEndField() const { return efm_m; }

    /**
     * @brief Set the end field model as given; nothing is rescaled.
     * @param endField The model, already in radians.
     */
    void setEndField(std::shared_ptr<endfieldmodel::EndFieldModel> endField);

    /**
     * @brief Get the field parameters.
     * @return A copy of them.
     */
    ScalingFFAMagnetConfig getConfig() const { return config_m; }

    /**
     * @brief Get tan(delta), with delta the spiral angle.
     * @return tan(delta).
     */
    double getTanDelta() const { return config_m.tanDelta_m; }

    /**
     * @brief Set tan(delta), with delta the spiral angle.
     * @param tanDelta tan(delta).
     */
    void setTanDelta(double tanDelta) { config_m.tanDelta_m = tanDelta; }

    /**
     * @brief Get the field index k.
     * @return k.
     */
    double getFieldIndex() const { return config_m.k_m; }

    /**
     * @brief Set the field index k.
     * @param k The field index.
     */
    void setFieldIndex(double k) { config_m.k_m = k; }

    /**
     * @brief Get the dipole constant B0.
     * @return B0 [T].
     */
    double getDipoleConstant() const { return config_m.Bz_m; }

    /**
     * @brief Set the dipole constant B0.
     * @param Bz B0 [T].
     */
    void setDipoleConstant(double Bz) { config_m.Bz_m = Bz; }

    /**
     * @brief Get the radius R0.
     * @return R0 [m], signed.
     */
    double getR0() const { return config_m.r0_m; }

    /**
     * @brief Set the radius R0.
     * @param r0 R0 [m]; positive bends to the left, negative to the right.
     */
    void setR0(double r0) { config_m.r0_m = r0; }

    /**
     * @brief Get the highest power of y used in the field expansion.
     * @return The order.
     */
    size_t getMaxOrder() const { return config_m.maxOrder_m; }

    /**
     * @brief Set the highest power of y used in the field expansion.
     * @param maxOrder The order, at most ScalingFFAMagnetConfig::MaxOrder.
     * @throws GeneralOpalException if @p maxOrder is larger than 20.
     */
    void setMaxOrder(size_t maxOrder);

    /**
     * @brief Get the angle of the middle of the magnet from the entrance.
     * @return phiStart [rad].
     */
    double getPhiStart() const { return config_m.phiStart_m; }

    /**
     * @brief Set the angle of the middle of the magnet from the entrance.
     * @param phiStart phiStart [rad].
     */
    void setPhiStart(double phiStart) { config_m.phiStart_m = phiStart; }

    /**
     * @brief Get the smallest radius with field.
     * @return rMin [m].
     */
    double getRMin() const { return config_m.rMin_m; }

    /**
     * @brief Set the smallest radius with field.
     * @param rMin rMin [m].
     */
    void setRMin(double rMin) { config_m.rMin_m = rMin; }

    /**
     * @brief Get the largest radius with field.
     * @return rMax [m].
     */
    double getRMax() const { return config_m.rMax_m; }

    /**
     * @brief Set the largest radius with field.
     * @param rMax rMax [m].
     */
    void setRMax(double rMax) { config_m.rMax_m = rMax; }

    /**
     * @brief Get the largest |psi| with field.
     * @return The azimuthal extent [rad].
     */
    double getAzimuthalExtent() const { return config_m.azimuthalExtent_m; }

    /**
     * @brief Set the largest |psi| with field.
     * @param azimuthalExtent The azimuthal extent [rad]; negative lets setupEndField() set it.
     */
    void setAzimuthalExtent(double azimuthalExtent) {
        config_m.azimuthalExtent_m = azimuthalExtent;
    }

    /**
     * @brief Get the largest |y| with field.
     * @return The vertical extent [m].
     */
    double getVerticalExtent() const { return config_m.verticalExtent_m; }

    /**
     * @brief Set the largest |y| with field.
     * @param verticalExtent The vertical extent [m].
     */
    void setVerticalExtent(double verticalExtent) { config_m.verticalExtent_m = verticalExtent; }

    /**
     * @brief Get the field expansion coefficients.
     * @return Row n holds the factors of the derivatives 0 to MaxOrder of the end field in the
     *         term with (y / r)^n.
     */
    std::vector<std::vector<double>> getDfCoefficients() const;

private:
    /**
     * @brief Compute the field expansion coefficients from k, tan(delta) and maxOrder.
     *
     * Must be called after any change of the field parameters.
     */
    void calculateDfCoefficients();

    /**
     * @brief Set B to the field at a point given by getCylindricalCoordinates(); zero outside
     *        the field region or when the dipole constant is 0.
     * @param cylindrical [r, y, phi, |r / R0|, psi].
     * @param B Set to the magnetic field (Bx, By, Bz) [T].
     */
    void getFieldValueFromCylindrical(
            const Vector_t<double, 5>& cylindrical, Vector_t<double, 3>& B) const;

    /// The field parameters.
    ScalingFFAMagnetConfig config_m;
    /// The end field model, in radians of psi.
    std::shared_ptr<endfieldmodel::EndFieldModel> efm_m;
};

#endif  // OPALX_ScalingFFAMagnet_HH
