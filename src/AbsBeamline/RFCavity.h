//
// Class RFCavity
//   Defines the abstract interface for for RF cavities.
//
// Copyright (c) 200x - 2021, Paul Scherrer Institut, Villigen PSI, Switzerland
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
#ifndef OPALX_RFCavity_HH
#define OPALX_RFCavity_HH

#include "AbsBeamline/ElementBase.h"
#include "Algorithms/AbstractTimeDependence.h"
#include "Fields/CyclotronRFProfile.h"
#include "Physics/Physics.h"

#include "Utilities/BiMap.h"

#include <cmath>
#include <string>

class Fieldmap;

enum class CavityType : unsigned short { SW, SGSW, IDEAL };

/** @brief RF physics shared by RFCavityRep: continuous fields or discrete gaps.
 * IDEAL uses Ez [MV/m]=VOLT*cos(omega*t+LAG) on [0,L), with VOLT in MV/m,
 * L in m and LAG in radians. It has no magnetic or fringe field.
 * STANDING uses the existing field-map apply() path. SINGLEGAP is configured by
 * OpalCavity through configureCyclotronGap(); it stores a shared radial voltage
 * profile and a value-type kick model. In that mode apply() deliberately adds no
 * fields and isInside() returns false: ParallelTracker must detect and integrate
 * the oriented gap event. Calling only the ordinary field API does not accelerate
 * a particle through a SINGLEGAP cavity.
 *
 * The concrete RFCavityRep still supplies geometry/cloning as for existing RF
 * elements. The cyclotron extension does not add another Rep subclass.
 */
class RFCavity : public ElementBase {
public:
    /** Configure the static SINGLEGAP model before tracking. Geometry uses local
     * x in [RMIN,RMAX] [m] along the gap and local z=0 as its directed plane.
     * The ordinary element pose supplies all translations and rotations.
     */
    void configureCyclotronGap(
            const std::string& filename, double rmin, double rmax, const CyclotronRFKick& kick);
    /// Uniform hard-edge longitudinal RF field, with VOLT in MV/m and cosine phase.
    bool isIdeal() const { return type_m == CavityType::IDEAL; }
    void validateIdeal() const;
    bool isCyclotronGap() const { return static_cast<bool>(cyclotronProfile_m); }
    /// Clear the discrete model before a parser reconfiguration to another type.
    void clearCyclotronGap() { cyclotronProfile_m.reset(); }
    /// Inclusive local-x profile support [m]; not a global machine-radius check.
    bool gapSupports(double x) const { return x >= gapMin_m && x <= gapMax_m; }
    /** Apply a full static proton kick in gap-local coordinates.
     * @pre isCyclotronGap() is true and the caller has localized a positive z crossing.
     * @param x Local coordinate along the gap [m].
     * @param t Absolute RF time [s].
     * @param mass Proton rest energy [eV].
     * @param[in,out] p Local mechanical momentum [beta*gamma].
     * @return False for out-of-support, backward or unphysical states.
     */
    bool applyGapKick(double x, double t, double mass, Vector_t<double, 3>& p) const {
        return cyclotronKick_m.apply(
                cyclotronProfile_m->host, (x - gapMin_m) / (gapMax_m - gapMin_m), t, mass, p);
    }

    /// Read-only device kick descriptor; the configured cavity owns the profile.
    struct DeviceGap {
        Kokkos::View<double**, Kokkos::MemoryTraits<Kokkos::Unmanaged>> profile;
        CyclotronRFKick kick;
        double minimum = 0, maximum = 0;
        KOKKOS_INLINE_FUNCTION bool supports(double x) const {
            return x >= minimum && x <= maximum;
        }
        KOKKOS_INLINE_FUNCTION bool apply(
                double x, double t, double mass, Vector_t<double, 3>& p) const {
            return supports(x)
                   && kick.apply(profile, (x - minimum) / (maximum - minimum), t, mass, p);
        }
    };
    /// SINGLEGAP must be configured before obtaining this descriptor.
    DeviceGap deviceGap() const {
        return {decltype(DeviceGap::profile)(
                        cyclotronProfile_m->data.data(), cyclotronProfile_m->data.extent(0), 3),
                cyclotronKick_m, gapMin_m, gapMax_m};
    }
    /// Discrete gaps never contribute to continuous field lookup or apertures.
    bool isInsideBody(const Vector_t<double, 3>& r) const override {
        return !isCyclotronGap() && ElementBase::isInsideBody(r);
    }
    /// Constructor with given name.
    explicit RFCavity(const std::string& name);

    RFCavity();
    RFCavity(const RFCavity&);
    virtual ~RFCavity();

    /// Apply visitor to RFCavity.
    virtual void accept(BeamlineVisitor&) const override;

    /// Get RF amplitude.
    virtual double getAmplitude() const = 0;

    /// Get RF frequency.
    virtual double getFrequency() const = 0;
    void setFrequency(double freq);

    /// Get RF phase.
    virtual double getPhase() const = 0;

    void dropFieldmaps();

    /// Set the name of the field map
    virtual void setFieldMapFN(const std::string& fmapfn);
    virtual std::string getFieldMapFN() const;

    virtual void setAmplitudem(double vPeak);
    virtual double getAmplitudem() const;

    virtual void setAmplitudeError(double vPeakError);
    virtual double getAmplitudeError() const;

    virtual void setFrequencym(double freq);
    virtual double getFrequencym() const;

    virtual void setPhasem(double phase);
    virtual double getPhasem() const;
    double getPhasem(double t) const;

    virtual void setPhaseError(double phaseError);
    virtual double getPhaseError() const;

    void setCavityType(const std::string& type);
    CavityType getCavityType() const;
    std::string getCavityTypeString() const;

    virtual void setFast(bool fast);

    /// Select nodal differentiation for this standing cavity only, before initialise().
    void setAstraReconstruction(bool enabled) { astraReconstruction_m = enabled; }
    virtual bool getFast() const;

    virtual void setAutophaseVeto(bool veto = true);
    virtual bool getAutophaseVeto() const;

    virtual double getAutoPhaseEstimate(
            const double& E0, const double& t0, const double& q, const double& m);
    virtual double getAutoPhaseEstimateFallback(double E0, double t0, double q, double m);

    virtual std::pair<double, double> trackOnAxisParticle(
            const double& p0, const double& t0, const double& dt, const double& q,
            const double& mass, std::ofstream* out = nullptr);

    virtual void apply(const std::shared_ptr<ParticleContainer_t>& pc) override;
    void applyAtTime(
            const std::shared_ptr<ParticleContainer_t>& pc,
            const opalx::FieldEvaluationTime& time) override;

    virtual void apply(
            const Vector_t<double, 3>& R, const Vector_t<double, 3>& P, const double& t,
            Vector_t<double, 3>& E, Vector_t<double, 3>& B) override;

    virtual bool applyToReferenceParticle(
            const Vector_t<double, 3>& R, const Vector_t<double, 3>& P, const double& t,
            Vector_t<double, 3>& E, Vector_t<double, 3>& B) override;

    virtual void initialise(PartBunch_t* bunch) override;

    virtual void initialise(
            PartBunch_t* bunch, std::shared_ptr<AbstractTimeDependence> freq_atd,
            std::shared_ptr<AbstractTimeDependence> ampl_atd,
            std::shared_ptr<AbstractTimeDependence> phase_atd);

    virtual void finalise() override;

    virtual void goOnline(const double& kineticEnergy) override;

    virtual void goOffline() override;

    virtual void setDesignEnergy(const double& ekin, bool changeable = true) override;
    virtual double getDesignEnergy() const override;

    void setRmin(double rmin);
    virtual double getRmin() const;

    void setRmax(double rmax);
    virtual double getRmax() const;

    void setAzimuth(double angle);
    virtual double getAzimuth() const;

    void setPerpenDistance(double pdis);
    virtual double getPerpenDistance() const;

    void setGapWidth(double gapwidth);
    virtual double getGapWidth() const;

    void setPhi0(double phi0);
    virtual double getPhi0() const;

    virtual double getCosAzimuth() const;

    virtual double getSinAzimuth() const;

    virtual double getCycFrequency() const;

    void getMomentaKick(
            const double normalRadius, double momentum[], const double t, const double dtCorrt,
            const int PID, const double restMass, const int chargenumber);

    double spline(double z, double* za);

    virtual ElementType getType() const override;

    /**
     * @brief Return the field-support interval of the cavity.
     *
     * The field-support extent is the local interval
     * \f$[z_\mathrm{field}^{\mathrm{begin}}, z_\mathrm{field}^{\mathrm{end}}]\f$
     * on which the RF field map is defined. In the placement redesign this may
     * differ from the nominal body extent returned by
     * the geometry body interval [0, L].
     */
    virtual void getFieldExtent(double& zBegin, double& zEnd) const override;

    virtual bool isInside(const Vector_t<double, 3>& r) const override;

    void setAmplitudeModel(std::shared_ptr<AbstractTimeDependence> time_dep);
    void setAmplitudeModelName(std::string name);
    std::string getAmplitudeModelName();

    void setPhaseModel(std::shared_ptr<AbstractTimeDependence> time_dep);
    void setPhaseModelName(std::string name);
    std::string getPhaseModelName();

    void setFrequencyModel(std::shared_ptr<AbstractTimeDependence> time_dep);
    void setFrequencyModelName(std::string name);
    std::string getFrequencyModelName();

    /**
     * @brief Return the nominal body length of the cavity.
     *
     * The body length is the placed hardware extent configured on the cavity
     * geometry. It is independent of the field-support extent returned by
     * `getFieldExtent()`.
     */

protected:
    std::shared_ptr<AbstractTimeDependence> phaseTD_m;
    std::string phaseName_m;
    std::shared_ptr<AbstractTimeDependence> amplitudeTD_m;
    std::string amplitudeName_m;
    std::shared_ptr<AbstractTimeDependence> frequencyTD_m;
    std::string frequencyName_m;

    std::string filename_m; /**< The name of the inputfile*/

    double scale_m;      /**< scale multiplier*/
    double scaleError_m; /**< additive scale error*/
    double phase_m;      /**< phase shift of time varying field (rad)*/
    double phaseError_m; /**< phase shift error (rad)*/
    double frequency_m;  /**< Read in frequency of time varying field(Hz)*/

    bool fast_m;
    bool astraReconstruction_m = false;
    bool autophaseVeto_m;

    double designEnergy_m;

    Fieldmap* fieldmap_m;

    /// Use the same field amplitudes for particle and reference tracking.
    bool mappedField(
            const Vector_t<double, 3>& r, Vector_t<double, 3>& e, Vector_t<double, 3>& b) const;
    double startField_m; /**< starting point of field(m)*/
    double endField_m;   /**< end point of field support(m)*/

private:
    std::shared_ptr<const CyclotronRFProfile> cyclotronProfile_m;
    CyclotronRFKick cyclotronKick_m;
    double gapMin_m = 0, gapMax_m = 0;
    CavityType type_m;

    static const BiMap<CavityType, std::string> bmCavityTypeString_s;

    double rmin_m;
    double rmax_m;
    double angle_m;
    double sinAngle_m;
    double cosAngle_m;
    double pdis_m;
    double gapwidth_m;
    double phi0_m;

    std::unique_ptr<double[]> RNormal_m;
    std::unique_ptr<double[]> VrNormal_m;
    std::unique_ptr<double[]> DvDr_m;
    int num_points_m;

    double getdE(
            const int& i, const std::vector<double>& t, const double& dz, const double& phi,
            const double& frequency, const std::vector<double>& F) const;

    double getdT(
            const int& i, const std::vector<double>& E, const double& dz, const double mass) const;

    double getdA(
            const int& i, const std::vector<double>& t, const double& dz, const double& frequency,
            const std::vector<double>& F) const;

    double getdB(
            const int& i, const std::vector<double>& t, const double& dz, const double& frequency,
            const std::vector<double>& F) const;

    // Not implemented.
    void operator=(const RFCavity&);
};

inline double RFCavity::getdE(
        const int& i, const std::vector<double>& t, const double& dz, const double& phi,
        const double& frequency, const std::vector<double>& F) const {
    return dz / (frequency * frequency * (t[i] - t[i - 1]) * (t[i] - t[i - 1]))
           * (frequency * (t[i] - t[i - 1])
                      * (F[i] * std::sin(frequency * t[i] + phi)
                         - F[i - 1] * std::sin(frequency * t[i - 1] + phi))
              + (F[i] - F[i - 1])
                        * (std::cos(frequency * t[i] + phi)
                           - std::cos(frequency * t[i - 1] + phi)));
}

inline double RFCavity::getdT(
        const int& i, const std::vector<double>& E, const double& dz, const double mass) const {
    double gamma1  = 1. + (19. * E[i - 1] + 1. * E[i]) / (20. * mass);
    double gamma2  = 1. + (17. * E[i - 1] + 3. * E[i]) / (20. * mass);
    double gamma3  = 1. + (15. * E[i - 1] + 5. * E[i]) / (20. * mass);
    double gamma4  = 1. + (13. * E[i - 1] + 7. * E[i]) / (20. * mass);
    double gamma5  = 1. + (11. * E[i - 1] + 9. * E[i]) / (20. * mass);
    double gamma6  = 1. + (9. * E[i - 1] + 11. * E[i]) / (20. * mass);
    double gamma7  = 1. + (7. * E[i - 1] + 13. * E[i]) / (20. * mass);
    double gamma8  = 1. + (5. * E[i - 1] + 15. * E[i]) / (20. * mass);
    double gamma9  = 1. + (3. * E[i - 1] + 17. * E[i]) / (20. * mass);
    double gamma10 = 1. + (1. * E[i - 1] + 19. * E[i]) / (20. * mass);
    return dz
           * (1. / std::sqrt(1. - 1. / (gamma1 * gamma1))
              + 1. / std::sqrt(1. - 1. / (gamma2 * gamma2))
              + 1. / std::sqrt(1. - 1. / (gamma3 * gamma3))
              + 1. / std::sqrt(1. - 1. / (gamma4 * gamma4))
              + 1. / std::sqrt(1. - 1. / (gamma5 * gamma5))
              + 1. / std::sqrt(1. - 1. / (gamma6 * gamma6))
              + 1. / std::sqrt(1. - 1. / (gamma7 * gamma7))
              + 1. / std::sqrt(1. - 1. / (gamma8 * gamma8))
              + 1. / std::sqrt(1. - 1. / (gamma9 * gamma9))
              + 1. / std::sqrt(1. - 1. / (gamma10 * gamma10)))
           / (10. * Physics::c);
}

inline double RFCavity::getdA(
        const int& i, const std::vector<double>& t, const double& dz, const double& frequency,
        const std::vector<double>& F) const {
    double dt = t[i] - t[i - 1];
    return dz / (frequency * frequency * dt * dt)
           * (frequency * dt
                      * (F[i] * std::cos(frequency * t[i])
                         - F[i - 1] * std::cos(frequency * t[i - 1]))
              - (F[i] - F[i - 1]) * (std::sin(frequency * t[i]) - std::sin(frequency * t[i - 1])));
}

inline double RFCavity::getdB(
        const int& i, const std::vector<double>& t, const double& dz, const double& frequency,
        const std::vector<double>& F) const {
    double dt = t[i] - t[i - 1];
    return dz / (frequency * frequency * dt * dt)
           * (frequency * dt
                      * (F[i] * std::sin(frequency * t[i])
                         - F[i - 1] * std::sin(frequency * t[i - 1]))
              + (F[i] - F[i - 1]) * (std::cos(frequency * t[i]) - std::cos(frequency * t[i - 1])));
}

inline void RFCavity::setDesignEnergy(const double& ekin, bool) { designEnergy_m = ekin; }

inline double RFCavity::getDesignEnergy() const { return designEnergy_m; }

inline void RFCavity::dropFieldmaps() { fieldmap_m = nullptr; }

inline void RFCavity::setFieldMapFN(const std::string& fn) { filename_m = fn; }

inline void RFCavity::setAmplitudem(double vPeak) { scale_m = vPeak; }

inline double RFCavity::getAmplitudem() const { return scale_m; }

inline void RFCavity::setAmplitudeError(double vPeakError) { scaleError_m = vPeakError; }

inline double RFCavity::getAmplitudeError() const { return scaleError_m; }

inline void RFCavity::setFrequency(double freq) { frequency_m = freq; }

inline void RFCavity::setFrequencym(double freq) { frequency_m = freq; }

inline double RFCavity::getFrequencym() const { return frequency_m; }

inline void RFCavity::setPhasem(double phase) { phase_m = phase; }

inline double RFCavity::getPhasem() const { return phase_m; }

inline double RFCavity::getPhasem(double t) const { return phase_m + t * frequency_m; }

inline void RFCavity::setPhaseError(double phaseError) { phaseError_m = phaseError; }

inline double RFCavity::getPhaseError() const { return phaseError_m; }

inline CavityType RFCavity::getCavityType() const { return type_m; }

inline void RFCavity::setFast(bool fast) { fast_m = fast; }

inline bool RFCavity::getFast() const { return fast_m; }

inline void RFCavity::setAutophaseVeto(bool veto) { autophaseVeto_m = veto; }

inline bool RFCavity::getAutophaseVeto() const { return autophaseVeto_m; }

inline void RFCavity::setAmplitudeModel(std::shared_ptr<AbstractTimeDependence> amplitudeTD) {
    amplitudeTD_m = amplitudeTD;
}

inline void RFCavity::setAmplitudeModelName(std::string name) { amplitudeName_m = name; }

inline std::string RFCavity::getAmplitudeModelName() { return amplitudeName_m; }

inline void RFCavity::setPhaseModel(std::shared_ptr<AbstractTimeDependence> phaseTD) {
    phaseTD_m = phaseTD;
}

inline void RFCavity::setPhaseModelName(std::string name) { phaseName_m = name; }

inline std::string RFCavity::getPhaseModelName() { return phaseName_m; }

inline void RFCavity::setFrequencyModel(std::shared_ptr<AbstractTimeDependence> frequencyTD) {
    frequencyTD_m = frequencyTD;
}

inline void RFCavity::setFrequencyModelName(std::string name) { frequencyName_m = name; }

inline std::string RFCavity::getFrequencyModelName() { return frequencyName_m; }

#endif  // OPALX_RFCavity_HH
