#ifndef OPALX_ConstantEFieldCavity_HH
#define OPALX_ConstantEFieldCavity_HH

#include "AbsBeamline/ElementBase.h"

/**
 * @class ConstantEFieldCavity
 * @brief Component applying a constant accelerating electric field (Ex,Ey,Ez).
 *
 * Homogeneous electrostatic field E = (Ex, Ey, Ez) in V/m. A particle receives
 * the field inside the transverse aperture and the local longitudinal interval
 * [0, L) in metres. The Kokkos bunch kernel uses the same aperture predicate
 * as reference-particle tracking.
 */
class ConstantEFieldCavity : public ElementBase {
public:
    explicit ConstantEFieldCavity(const std::string& name);
    ConstantEFieldCavity();
    ConstantEFieldCavity(const ConstantEFieldCavity& right);
    virtual ~ConstantEFieldCavity();

    virtual void accept(BeamlineVisitor& visitor) const override;

    virtual void initialise(PartBunch_t* bunch) override;
    virtual void finalise() override;
    virtual ElementType getType() const override;
    virtual void getFieldExtent(double& zBegin, double& zEnd) const override;

    virtual void apply(const std::shared_ptr<ParticleContainer_t>& pc) override;

    virtual void apply(
            const Vector_t<double, 3>& R, const Vector_t<double, 3>& P, const double& t,
            Vector_t<double, 3>& E, Vector_t<double, 3>& B) override;
    virtual bool applyToReferenceParticle(
            const Vector_t<double, 3>& R, const Vector_t<double, 3>& P, const double& t,
            Vector_t<double, 3>& E, Vector_t<double, 3>& B) override;

    double getEx() const;
    double getEy() const;
    double getEz() const;

    virtual void setEx(double ex);
    virtual void setEy(double ey);
    virtual void setEz(double ez);

protected:
    double Ex_m;
    double Ey_m;
    double Ez_m;

private:
    void operator=(const ConstantEFieldCavity&);
};

#endif  // OPALX_ConstantEFieldCavity_HH
