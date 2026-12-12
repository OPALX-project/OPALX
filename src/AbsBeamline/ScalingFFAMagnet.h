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

#ifndef ABSBEAMLINE_ScalingFFAMagnet_H
#define ABSBEAMLINE_ScalingFFAMagnet_H

#include "AbsBeamline/ElementBase.h"
#include "AbsBeamline/EndFieldModel/AsymmetricEnge.h"
#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbsBeamline/EndFieldModel/Enge.h"
#include "AbsBeamline/EndFieldModel/Tanh.h"
#include "AbsBeamline/ScalingFFASupport.h"
#include "BeamlineGeometry/Geometry.h"
#include "PartBunch/PartBunch.h"
#include "Utilities/ExternalFieldTiming.h"

/** Sector bending magnet with an FFA-style field index and spiral end shape
 *
 *  Note about placement and end field; in order to get a user-defined end field
 *  shape, we do a lookup from user defined end fields, which is pulled from
 *  the EndFieldModel object and done by setupEndField(). Because end fields tie
 *  into the geometry, this has to be done before placements; but it also needs
 *  to be done after parsing has finished. setupEndField() is called by e.g.
 *  ParallelCyclotronTracker just before the object is handed to OpalRing for
 *  placement.
 *
 *  Note about ScalingFFAMagnetConfig; GPU can't handle member data well so I
 *  make a struct to hold member data which we hand off for the actual field
 *  lookup.
 */

struct ScalingFFAMagnetConfig : ScalingFFASupport {
    static constexpr size_t MaxOrder         = 20;
    static constexpr size_t CoefficientCount = (MaxOrder + 1) * (MaxOrder + 1);

    size_t maxOrder_m         = 0;
    double k_m                = 0.;
    double Bz_m               = 0.;
    const double fp_tolerance = 1e-18;
    Kokkos::Array<double, CoefficientCount> dfCoefficients_m{};
};

namespace scaling_ffa_detail {
    struct FieldEvaluator;
}

class ScalingFFAMagnet : public ElementBase {
public:
    /** Construct a new ScalingFFAMagnet
     *
     *  \param name User-defined name of the ScalingFFAMagnet
     */
    explicit ScalingFFAMagnet(const std::string& name);

    /** Destructor - deletes map */
    ~ScalingFFAMagnet() override = default;

    /** Inheritable copy constructor */
    ScalingFFAMagnet* clone() const override;

    /** Add this element's field to each particle's magnetic-field accumulator.
     *
     * Positions are local Cartesian coordinates [m] and magnetic fields are [T].
     * Existing contributions are preserved, including outside this element's
     * support, where its own contribution is zero. The electric field is unchanged.
     * A zero dipole constant bypasses particle field arithmetic; geometry and
     * aperture traversal remain active. Raw batch getters still overwrite B.
     * This superposition contract matches the scalar/reference apply path.
     * \param pc the particle container holding positions and field accumulators
     */
    void apply(const std::shared_ptr<ParticleContainer_t>& pc) override;

    /** Add this element's local Cartesian magnetic field to B.
     *
     * Outside support this adds zero, preserving other elements' contributions.
     * \param R local Cartesian position [m]
     * \param P not used
     * \param t not used
     * \param E electric-field accumulator [V/m], unchanged
     * \param B magnetic-field accumulator [T], incremented by this element
     */
    void apply(
            const Vector_t<double, 3>& R, const Vector_t<double, 3>& P, const double& t,
            Vector_t<double, 3>& E, Vector_t<double, 3>& B) override;

    /** Add the reference field and report native aperture loss, including zero-field elements.
     * Angular ownership is independent of radial/vertical aperture containment,
     * so an excluded field candidate cannot silently turn an aperture loss into
     * free drift. Outside aperture this leaves existing field contributions unchanged.
     */
    bool applyToReferenceParticle(
            const Vector_t<double, 3>& R, const Vector_t<double, 3>&, const double&,
            Vector_t<double, 3>&, Vector_t<double, 3>& B) override {
        Vector_t<double, 5> cylindrical;
        config_m.getCylindricalCoordinates(R, cylindrical);
        if (config_m.outsideAperture(cylindrical)) return true;
        if (config_m.contains(cylindrical)) {
            Vector_t<double, 3> contribution;
            getFieldValueFromChart(cylindrical, contribution);
            B += contribution;
        }
        return false;
    }
    bool isReferenceParticleLost(
            const Vector_t<double, 3>& R, const Vector_t<double, 3>&, double) override {
        return config_m.outsideAperture(R);
    }
    /** Replace B with this element's field for the supplied local positions.
     *
     * Unlike apply(), this raw getter overwrites every output, including zero
     * outside support. It shares the same device calculation as accumulation.
     * \param config field parameters in SI units (angles in radians)
     * \param endField azimuthal fringe-field model
     * \param R local Cartesian positions [m] in device-accessible memory
     * \param B local Cartesian magnetic fields [T], overwritten
     */
    static void getFieldValue(
            const ScalingFFAMagnetConfig& config,
            const std::shared_ptr<endfieldmodel::EndFieldModel> endField,
            const Kokkos::View<Vector_t<double, 3>*> R, const Kokkos::View<Vector_t<double, 3>*> B);

    /** Calculate the field at some arbitrary position in cartesian coordinates
     *
     *  \param R position in the local coordinate system of the bend, in
     *           cartesian coordinates defined like (x, y, z)
     *  \param B calculated magnetic field defined like (Bx, By, Bz)
     *  \returns true if particle is outside the field map, else false
     */
    template <class EFM>
    KOKKOS_INLINE_FUNCTION static void getFieldValue(
            const ScalingFFAMagnetConfig& config, const EFM& endField, const Vector_t<double, 3>& R,
            Vector_t<double, 3>& B);

    /** Calculate the field at some arbitrary position in cylindrical coordinates
     *
     *  \param R position in the local coordinate system of the bend, in
     *           cylindrical polar coordinates defined like (r, y, phi)
     *  \param B calculated magnetic field defined like (Br, By, Bphi)
     *  \returns true if particle is outside the field map, else false
     *
     *  The function is templated because we can't determine at compile time what
     *  is the output of a Kokkos subview (it depends on the number of threads).
     *  See the code in getFieldValue(...)
     */
    template <class C>
    KOKKOS_INLINE_FUNCTION static void getFieldValueCylindrical(
            const ScalingFFAMagnetConfig& config, const C& derivatives,
            const Vector_t<double, 5>& Rcyl, Vector_t<double, 3>& B);

    /** Replace B with this element's local Cartesian magnetic field.
     * \param R local Cartesian position [m]
     * \param B local Cartesian magnetic field [T], overwritten, zero outside support
     */
    void getFieldValue(const Vector_t<double, 3>& R, Vector_t<double, 3>& B) const;

    /** Transform to cylindrical coordinates
     *
     *  \param R position in cartesian coordinates
     *  \param Rcyl value overwritten with the position in cylindrical coordinates
     *         like [r, y, phi, rnorm, phiSpiral] where rnorm is the normalised
     *         radius r/r0 and phiSpiral is the azimuthal coordinate in the
     *         spiral coordinate system.
     *
     *  Note that 0,y,0 in cartesian coordinates is r0,y,0 in cylindrical; if r0
     *  is positive a bend to the left is described i.e. anticlockwise
     *  coordinates. If r0 is negative a bend to the right is described i.e.
     *  clockwise coordinates.
     */
    void getCylindricalCoordinates(const Vector_t<double, 3>& R, Vector_t<double, 5>& Rcyl) const;

    /** Transform to cartesian coordinates
     *
     *  \param Rcyl position in cylindrical coordinates [r, y, phi]
     *  \param Rcart value overwritten with the position in cartesian coordinates
     *         like [x, y, z].
     *
     *  See the note on the coordinate system above
     */
    void getCartesianCoordinates(const Vector_t<double, 3>& Rcyl, Vector_t<double, 3>& Rcart) const;

    /** Initialise the ScalingFFAMagnet
     *
     *  \param bunch the global bunch object
     */
    void initialise(PartBunch_t* bunch) override;

    /** Initialise the ScalingFFAMagnet
     *
     *  Sets up the field expansion and the geometry; call after changing any
     *  field parameters
     */
    void initialise();

    /** Finalise the ScalingFFAMagnet - sets bunch to nullptr */
    void finalise() override;

    /** calls finalise() */
    void goOffline() override;

    /** call initialise() */
    void goOnline(const double& kineticEnergy) override;

    /** Get the field extent
     *
     *  \param zBegin sets start z coordinate in the local coordinate system of
     *         the bend. Azimuthal coordinate is azimuthalExtent-centreLength/2
     *         at radius maxR
     *  \param zEnd sets end z coordinate in the local coordinate system of
     *         the bend. Azimuthal coordinate is azimuthalExtent+centreLength/2
     *         at radius maxR
     */
    void getFieldExtent(double& zBegin, double& zEnd) const override;

    /** Return the cell geometry */
    Geometry& getGeometry() override;

    /** Return the cell geometry */
    const Geometry& getGeometry() const override;

    /** Accept a beamline visitor */
    void accept(BeamlineVisitor& visitor) const override;

    /** Return the field lookup configuration */
    ScalingFFAMagnetConfig getConfig() const { return config_m; }

    /** Get tan delta - delta is the spiral angle */
    double getTanDelta() const { return config_m.tanDelta_m; }

    /** Set tan delta - delta is the spiral angle */
    void setTanDelta(double tanDelta) { config_m.tanDelta_m = tanDelta; }

    /** Get the field index k */
    double getFieldIndex() const { return config_m.k_m; }

    /** Set the field index k */
    void setFieldIndex(double k) const { config_m.k_m = k; }

    /** Get the dipole constant B_0 */
    double getDipoleConstant() const { return config_m.Bz_m; }

    /** Set the dipole constant B_0 */
    void setDipoleConstant(double Bz) { config_m.Bz_m = Bz; }

    /** Get the radius constant R_0 */
    double getR0() const { return config_m.r0_m; }

    /** Set the radius constant R_0 */
    void setR0(double r0) { config_m.r0_m = r0; }

    /** Get the fringe field
     *
     *  Returns the fringe field model.
     */
    std::shared_ptr<endfieldmodel::EndFieldModel> getEndField() const { return efm_m; }

    /** Set the fringe field
     *
     * - endField: the new fringe field.
     */
    void setEndField(std::shared_ptr<endfieldmodel::EndFieldModel> endField);

    /** Get the maximum power of y modelled in the off-midplane expansion;
     */
    size_t getMaxOrder() const { return config_m.maxOrder_m; }

    /** Set the maximum power of y modelled in the off-midplane expansion;
     */
    void setMaxOrder(size_t maxOrder);

    /** Get the offset of the magnet centre from the start
     */
    double getPhiStart() const { return config_m.phiStart_m; }

    /** Set the offset of the magnet centre from the start
     */
    void setPhiStart(double phiStart) { config_m.phiStart_m = phiStart; }

    /** Get the maximum radius
     */
    double getRMin() const { return config_m.rMin_m; }

    /** Set the maximum radius
     */
    void setRMin(double rMin) { config_m.rMin_m = rMin; }

    /** Get the maximum radius
     */
    double getRMax() const { return config_m.rMax_m; }

    /** Set the maximum radius
     */
    void setRMax(double rMax) { config_m.rMax_m = rMax; }

    /** Get the maximum azimuthal displacement from \psi=0
     */
    double getAzimuthalExtent() const { return config_m.azimuthalExtent_m; }

    /** Set the maximum azimuthal displacement from \psi=0
     */
    void setAzimuthalExtent(double azimuthalExtent) {
        config_m.azimuthalExtent_m = azimuthalExtent;
    }

    /** Get the maximum vertical displacement from the midplane
     */
    double getVerticalExtent() const { return config_m.verticalExtent_m; }

    /** Set the maximum vertical displacement from the midplane
     */
    void setVerticalExtent(double verticalExtent) { config_m.verticalExtent_m = verticalExtent; }

    /** setupEndField does some end field and geometry set-up
     *
     *  This is normally called just before the magnet is placed; can only set
     *  up the end field after everything has been parsed from input (otherwise
     *  OPAL may not know about an end field model).
     *
     *  sets PhiStart, PhiEnd, AzimuthalExtent and the end field model itself.
     */
    void setupEndField() const;

    /** Set the end field name.
     *
     *  Called during parsing of the input file; OPAL looks for the endFieldName
     *  when setupEndField() is called.
     */
    void setEndFieldName(const std::string& name) { endFieldName_m = name; }

    /** Return the end field name. */
    std::string getEndFieldName() const { return endFieldName_m; }

    ElementType getElementType() const { return ElementType::SCALINGFFAMAGNET; }
    std::string getTypeString() const { return "SCALINGFFAMAGNET"; }
    ElementType getType() const override { return ElementType::SCALINGFFAMAGNET; }

    std::vector<std::vector<double> > getDfCoefficients() const;

    bool isInside(const Vector_t<double, 3>& r) const override;

private:
    friend struct scaling_ffa_detail::FieldEvaluator;

    /** Calculate the df coefficients, ready for field generation
     *
     *  Must be called following any update to the the field parameters, in
     *  order for correct field to be calculated.
     */
    void calculateDfCoefficients();

    void getZMin(double& zBegin) const;

    void getZMax(double& zEnd) const;

    KOKKOS_INLINE_FUNCTION static void getCylindricalCoordinates(
            const ScalingFFAMagnetConfig& config, const Vector_t<double, 3> Ri,
            Vector_t<double, 5>& Rcyli);

    KOKKOS_INLINE_FUNCTION static void rotateBfield(
            const ScalingFFAMagnetConfig& config, const Vector_t<double, 5>& Rcyli,
            const Vector_t<double, 3>& Bcyli, Vector_t<double, 3>& Bi);

    /** Copy constructor */
    ScalingFFAMagnet(const ScalingFFAMagnet& right);

    ScalingFFAMagnet& operator=(const ScalingFFAMagnet& rhs);
    mutable Geometry planarArcGeometry_m{Geometry::makeSBend(1., 1.)};
    mutable ScalingFFAMagnetConfig config_m;
    mutable std::shared_ptr<endfieldmodel::EndFieldModel> efm_m;
    mutable std::string endFieldName_m;
    void getFieldValueFromChart(
            const Vector_t<double, 5>& cylindrical, Vector_t<double, 3>& B) const;

    mutable bool efmInitialised_m = false;
};

namespace scaling_ffa_detail {
    /** Internal shared launcher for raw lookup and element superposition.
     * The accumulate flag changes only the final Cartesian field store [T].
     * An optional parent-to-element transform is fused into the chart and field
     * kernels: r_local=R(r-o), B_parent+=R^T B_local. Particle state and existing
     * field contributions remain in their parent frame. No extra view, launch,
     * support approximation or fringe-model restriction is introduced.
     * The launcher is namespace scoped because NVCC extended device lambdas
     * cannot be enclosed by a private class member function.
     */
    struct FieldEvaluator {
        static void evaluate(
                const ScalingFFAMagnetConfig& config,
                const std::shared_ptr<endfieldmodel::EndFieldModel> endField,
                const Kokkos::View<Vector_t<double, 3>*> R,
                const Kokkos::View<Vector_t<double, 3>*> B, bool accumulate,
                ExternalFieldScratch* reusable       = nullptr,
                const CoordinateSystemTrafo* toLocal = nullptr);
    };
}  // namespace scaling_ffa_detail

inline void ScalingFFAMagnet::getFieldValue(
        const ScalingFFAMagnetConfig& config,
        const std::shared_ptr<endfieldmodel::EndFieldModel> endField,
        const Kokkos::View<Vector_t<double, 3>*> R, const Kokkos::View<Vector_t<double, 3>*> B) {
    scaling_ffa_detail::FieldEvaluator::evaluate(config, endField, R, B, false);
}

inline void scaling_ffa_detail::FieldEvaluator::evaluate(
        const ScalingFFAMagnetConfig& config,
        const std::shared_ptr<endfieldmodel::EndFieldModel> endField,
        const Kokkos::View<Vector_t<double, 3>*> R, const Kokkos::View<Vector_t<double, 3>*> B,
        bool accumulate, ExternalFieldScratch* reusable, const CoordinateSystemTrafo* toLocal) {
    using external_field_timing::Region;
    using external_field_timing::Stage;
    // Inclusive classes quantify zero-field work without removing it from the baseline.
    const Region totalTimer(config.Bz_m == 0 ? Stage::FFAZero : Stage::FFANonzero);
    const size_t count  = R.size();
    const bool framed   = toLocal != nullptr;
    const auto origin   = framed ? toLocal->getOrigin() : Vector_t<double, 3>(0.);
    const auto rotation = framed ? toLocal->getRotationMatrix() : matrix3x3_t{};
    ExternalFieldScratch temporary;
    auto& workspace = reusable ? *reusable : temporary;
    Kokkos::View<Vector_t<double, 5>*> Rcyl;
    Kokkos::View<Vector_t<double, 3>*> Bcyl;
    Kokkos::View<double**> derivatives;
    Kokkos::View<double*> phiSpiral;
    {
        const Region timer(Stage::FFAAlloc);
        auto views  = workspace.prepare(count, config.maxOrder_m + 1);
        Rcyl        = views.cylindrical;
        Bcyl        = views.field;
        phiSpiral   = views.phi;
        derivatives = views.derivatives;
        // Preserve the old zero-initialized allocation, including generic fringe
        // fallbacks which do not write every derivative column. Other scratch
        // arrays are completely overwritten before their first read.
        if (count) Kokkos::deep_copy(Kokkos::DefaultExecutionSpace{}, derivatives, 0.);
    }
    Region coordinateTimer(Stage::FFACoordinates);
    Kokkos::parallel_for(
            "ScalingFFAMagnet::getCylindricalCoordinates()", count, KOKKOS_LAMBDA(const size_t i) {
                const Vector_t<double, 3> local =
                        framed ? prod_vector(rotation, Vector_t<double, 3>(R(i) - origin)) : R(i);
                ScalingFFAMagnet::getCylindricalCoordinates(config, local, Rcyl(i));
            });
    coordinateTimer.stop();
    Region phiTimer(Stage::FFAPhi);
    Kokkos::parallel_for(
            "ScalingFFAMagnet::phiSpiral", count, KOKKOS_LAMBDA(const size_t i) {
                phiSpiral(i) = Rcyl(i)[4];  // must be a way to get a subview
            });
    phiTimer.stop();
    // The highest index read below is maxOrder, including odd transverse terms.
    {
        const Region timer(Stage::FFAFringe);
        endField->function(phiSpiral, config.maxOrder_m, derivatives);
    }
    Region fieldTimer(Stage::FFAField);
    Kokkos::parallel_for(
            "ScalingFFAMagnet::getFieldValue()", count, KOKKOS_LAMBDA(const size_t i) {
                auto derivatives_i = Kokkos::subview(derivatives, i, Kokkos::ALL);
                ScalingFFAMagnet::getFieldValueCylindrical(config, derivatives_i, Rcyl(i), Bcyl(i));
                Vector_t<double, 3> contribution;
                ScalingFFAMagnet::rotateBfield(config, Rcyl(i), Bcyl(i), contribution);
                if (framed) contribution = prod_vector_transpose(rotation, contribution);
                if (accumulate) {
                    B(i) += contribution;
                } else {
                    B(i) = contribution;
                }
            });
    fieldTimer.stop();
    if (external_field_timing::inExternalFields) {
        // Cached storage survives the call; these borrowed views own no memory.
        // Raw lookups still release their temporary workspace in this scope.
        const Region timer(Stage::FFARelease);
        phiSpiral   = {};
        derivatives = {};
        Bcyl        = {};
        Rcyl        = {};
        if (!reusable) temporary.release();
    }
}

KOKKOS_INLINE_FUNCTION
void ScalingFFAMagnet::getCylindricalCoordinates(
        const ScalingFFAMagnetConfig& config, const Vector_t<double, 3> Ri,
        Vector_t<double, 5>& Rcyli) {
    config.getCylindricalCoordinates(Ri, Rcyli);
}

KOKKOS_INLINE_FUNCTION
void ScalingFFAMagnet::rotateBfield(
        const ScalingFFAMagnetConfig& config, const Vector_t<double, 5>& Rcyli,
        const Vector_t<double, 3>& Bcyli, Vector_t<double, 3>& Bi) {
    double phi = Rcyli[2];
    Bi[1]      = Bcyli[1];
    Bi[0]      = Kokkos::copysign(1.0, config.r0_m)
            * (Bcyli[0] * Kokkos::cos(phi) - Bcyli[2] * Kokkos::sin(phi));
    Bi[2] = Bcyli[0] * Kokkos::sin(phi) + Bcyli[2] * Kokkos::cos(phi);
}

template <class C>
KOKKOS_INLINE_FUNCTION void ScalingFFAMagnet::getFieldValueCylindrical(
        const ScalingFFAMagnetConfig& config, const C& derivatives, const Vector_t<double, 5>& rCyl,
        Vector_t<double, 3>& B) {
    double r          = rCyl[0];
    double z          = rCyl[1];
    double normRadius = rCyl[3];
    double phiSpiral  = rCyl[4];
    B                 = {0.0, 0.0, 0.0};
    if (r < config.rMin_m || r > config.rMax_m) {
        return;
    }
    double h = Kokkos::pow(normRadius, config.k_m) * config.Bz_m;
    if (phiSpiral < -config.azimuthalExtent_m || phiSpiral > config.azimuthalExtent_m) {
        return;
    }
    if (z < -config.verticalExtent_m || z > config.verticalExtent_m) {
        return;
    }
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

#endif
