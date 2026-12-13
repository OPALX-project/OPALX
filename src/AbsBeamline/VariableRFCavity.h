//
// Class VariableRFCavity
//   Defines the abstract interface for a RF Cavity
//   with Time Dependent Parameters.
//
// Copyright (c) 2014 - 2023, Chris Rogers, STFC Rutherford Appleton Laboratory, Didcot, UK
// All rights reserved
//
// This file is part of OPAL.
//
// OPAL is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// You should have received a copy of the GNU General Public License
// along with OPAL. If not, see <https://www.gnu.org/licenses/>.
//
#ifndef ABSBEAMLINE_VARIABLERFCAVITY_HH
#define ABSBEAMLINE_VARIABLERFCAVITY_HH

#include "AbsBeamline/ElementBase.h"
#include "Algorithms/AbstractTimeDependence.h"
#include "BeamlineGeometry/Geometry.h"
#include "Physics/Physics.h"

namespace variable_rf_detail {
    struct FieldEvaluator;
}

/** @class VariableRFCavity
 *
 *  Generates a field like
 *      E = a(t) * sin{2*pi * integral(f(tau),0,t) + q(t)}
 *      B = 0
 *  where E0, B0 are user defined fields, a(t), f(t), q(t) are time
 *  dependent amplitude, frequency, phase respectively; it is assumed that these
 *  quantities vary sufficiently slowly that Maxwell is satisfied.
 *
 *  The time dependent quantities are
 */
class VariableRFCavity : public ElementBase {
public:
    /// Constructor with given name.
    explicit VariableRFCavity(const std::string& name);

    /** Default constructor */
    VariableRFCavity();

    /** Copy constructor; deep copies the time-dependence models */
    VariableRFCavity(const VariableRFCavity& var);

    /** Assignment; deep copies the time-dependence models */
    VariableRFCavity& operator=(const VariableRFCavity& rhs);

    /** Destructor */
    ~VariableRFCavity() override = default;

    /** Return a deep copy */
    ElementBase* clone() const override;

    /** Visitor dispatch */
    void accept(BeamlineVisitor& visitor) const override;

    /** Apply the field at the common Boris midpoint t + dt/2 [s].
     * Amplitude [MV/m], integrated frequency [MHz s], and phase [rad]
     * are evaluated on the host; the additive field kernel runs on the device.
     */
    void apply(const std::shared_ptr<ParticleContainer_t>& pc) override;

    /// Evaluate the RK4 time models only for active particles in the local field region.
    void applyAtTime(
            const std::shared_ptr<ParticleContainer_t>& pc,
            const opalx::FieldEvaluationTime& time) override;

    /** Calculate the field at a given position
     *
     *  @param R the position at which the field is calculated
     *  @param P the momentum (not used)
     *  @param t the time at which the field is calculated
     *  @param E return value; filled with electric field strength
     *  @param B return value; filled with magnetic field strength
     */
    void apply(
            const Vector_t<double, 3>& R, const Vector_t<double, 3>& P, const double& t,
            Vector_t<double, 3>& E, Vector_t<double, 3>& B) override;

    /** Calculate the field at a given position. This is identical to "apply".
     *
     *  @param R the position at which the field is calculated
     *  @param P the momentum (not used)
     *  @param t the time at which the field is calculated
     *  @param E return value; filled with electric field strength
     *  @param B return value; filled with magnetic field strength
     *
     *  @returns True if particle is outside the boundaries; else False
     */
    bool applyToReferenceParticle(
            const Vector_t<double, 3>& R, const Vector_t<double, 3>& P, const double& t,
            Vector_t<double, 3>& E, Vector_t<double, 3>& B) override;

    /** Initialise ready for tracking
     *
     *  Just sets RefPartBunch_m
     */
    void initialise(PartBunch_t* bunch) override;

    /** Finalise following tracking
     *
     *  Just sets RefPartBunch_m to nullptr
     */
    void finalise() override;

    /** @returns false (cavity does not bend the trajectory) */

    /** Return the longitudinal field-support extent.
     *
     *  For a VariableRFCavity the field support coincides with the nominal
     *  body extent, i.e. the interval
     *  latexmath:[z \in [0, L)] in the local element frame.
     */
    void getFieldExtent(double& zBegin, double& zEnd) const override {
        zBegin = 0.0;
        zEnd   = getGeometry().getElementLength();
    }

    /** Rectangular field support in local metres: z in [0,L),
     * |x| <= WIDTH/2 and |y| <= HEIGHT/2. Transverse faces are included.
     * WIDTH/HEIGHT define the RF support; the generic APERTURE retains its
     * separate role in tracking loss checks.
     */
    bool isInside(const Vector_t<double, 3>& r) const override;

    /** Get the amplitude at a given time
     *
     *  @param time: the time at which the amplitude is calculated
     *
     *  @returns the RF field gradient.
     */
    virtual double getAmplitude(const double time) const { return amplitudeTD_m->getValue(time); }

    /** Get the frequency at a given time
     *
     *  @param time: the time at which the frequency is calculated
     *
     *  @returns the RF cavity frequency.
     */
    virtual double getFrequency(const double time) const { return frequencyTD_m->getValue(time); }

    /** Get the phase at a given time
     *
     *  @param time: the time at which the phase is calculated
     *
     *  @returns the RF cavity phase.
     */
    virtual double getPhase(const double time) const { return phaseTD_m->getValue(time); }

    /** @returns the full height of the cavity */
    virtual double getHeight() const { return halfHeight_m * 2; }
    /** @returns the full width of the cavity */
    virtual double getWidth() const { return halfWidth_m * 2; }
    /** @returns the length of the cavity */
    virtual double getLength() const { return length_m; }
    /** Set the full height of the cavity */
    virtual void setHeight(const double fullHeight) { halfHeight_m = fullHeight / 2; }
    /** Set the full width of the cavity */
    virtual void setWidth(const double fullWidth) { halfWidth_m = fullWidth / 2; }
    /** Set the length of the cavity */
    virtual void setLength(double length);

    /** @returns shared_ptr to the amplitude (field gradient) time dependence */
    virtual std::shared_ptr<AbstractTimeDependence> getAmplitudeModel() const;
    /** @returns shared_ptr to the phase time dependence */
    virtual std::shared_ptr<AbstractTimeDependence> getPhaseModel() const;
    /** @returns shared_ptr to the frequency */
    virtual std::shared_ptr<AbstractTimeDependence> getFrequencyModel() const;

    /** Set the amplitude (field gradient) time dependence */
    virtual void setAmplitudeModel(std::shared_ptr<AbstractTimeDependence> amplitude_td);
    /** Set the phase time dependence */
    virtual void setPhaseModel(std::shared_ptr<AbstractTimeDependence> phase_td);
    /** Set the frequency time dependence */
    virtual void setFrequencyModel(std::shared_ptr<AbstractTimeDependence> frequency_td);

    /** Set the amplitude time dependence name
     *
     *  The name is used to find the amplitude model at accept time
     */
    virtual void setAmplitudeName(const std::string& amplitude) { amplitudeName_m = amplitude; }

    /** Set the phase time dependence name
     *
     *  The name is used to find the phase model at accept time
     */
    virtual void setPhaseName(const std::string& phase) { phaseName_m = phase; }

    /** Set the frequency time dependence name
     *
     *  The name is used to find the frequency model at accept time
     */
    virtual void setFrequencyName(const std::string& frequency) { frequencyName_m = frequency; }

    /** Set the cavity geometry */
    Geometry& getGeometry() override;
    /** @returns the cavity geometry */
    const Geometry& getGeometry() const override;

    /** Lookup the time dependencies and update.
     *
     *  Throws if the named time dependencies can't be found. Also throws if the
     *  width or height is < 1 nm
     */
    void initialiseTimeDependencies() const;

protected:
    friend struct variable_rf_detail::FieldEvaluator;
    void initNull();
    mutable std::shared_ptr<AbstractTimeDependence> phaseTD_m;
    mutable std::shared_ptr<AbstractTimeDependence> amplitudeTD_m;
    mutable std::shared_ptr<AbstractTimeDependence> frequencyTD_m;
    std::string phaseName_m;
    std::string amplitudeName_m;
    std::string frequencyName_m;
    double halfWidth_m;
    double halfHeight_m;
    double length_m;

    /// The cavity's geometry.
    Geometry geometry;

    /* The host/device compute function */
    static KOKKOS_INLINE_FUNCTION bool supportsField(
            const Vector_t<double, 3>& r, double halfWidth, double halfHeight, double length) {
        return r[2] >= 0.0 && r[2] < length && Kokkos::abs(r[0]) <= halfWidth
               && Kokkos::abs(r[1]) <= halfHeight;
    }

    static KOKKOS_INLINE_FUNCTION bool computeField(
            const Vector_t<double, 3>& R, Vector_t<double, 3>& E, double E0, double integralF,
            double phi, double halfWidth, double halfHeight, double length);
};

namespace variable_rf_detail {
    /** Internal shared launcher. Optional parent-to-element transform changes
     * only the input point and the new E contribution; the ordinary local apply
     * and the framed path share host time models and the exact support formula.
     */
    struct FieldEvaluator {
        static void apply(
                const VariableRFCavity&, const std::shared_ptr<ParticleContainer_t>&,
                const CoordinateSystemTrafo* toLocal        = nullptr,
                const opalx::FieldEvaluationTime* stageTime = nullptr);
    };
}  // namespace variable_rf_detail

KOKKOS_INLINE_FUNCTION bool VariableRFCavity::computeField(
        const Vector_t<double, 3>& R, Vector_t<double, 3>& E, const double E0,
        const double integralF, const double phi, const double halfWidth, const double halfHeight,
        const double length) {
    if (!supportsField(R, halfWidth, halfHeight, length)) return R[2] >= 0.0 && R[2] < length;
    E[2] += E0 * Kokkos::sin(Physics::two_pi * integralF + phi);
    return false;
}

#endif  // ABSBEAMLINE_VARIABLERFCAVITY_HH
