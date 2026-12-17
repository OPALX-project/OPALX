//
// Classes BorisMidpoint and BorisPrestep
//   The Boris schemes: one kick between two half drifts, with the self field solved in the middle
//   of the step or before it.
//
#ifndef OPALX_BORIS_INTEGRATORS_H
#define OPALX_BORIS_INTEGRATORS_H

#include "Steppers/NumericalIntegrator.h"

#include <utility>

/**
 * @brief Drift-kick-drift with the self field solved at @f$R_{n+1/2}@f$; second order. The
 *        default scheme, "BORIS".
 *
 * Both Boris schemes emit between the half drifts, so a new particle gets the external fields,
 * the kick and the second half drift over its fractional dt; it starts half drifted. In this
 * scheme the witness containers of a self-field request receive the field of the step's solve
 * right after emission, at @f$R_{n+1/2}@f$ like the source (gatherWitnessFields()), the particles
 * born in the step included.
 *
 * Both let the elements with planes act on the first half drift after the external fields are
 * added, just before the kick, and on the second after it. At both, E and B hold the fields at
 * the particles in the middle of the step, and the particles emitted in the step are present,
 * on their first half drift from their birth point.
 */
class BorisMidpoint final : public NumericalIntegrator {
public:
    explicit BorisMidpoint(Context context) : NumericalIntegrator(std::move(context)) {}

    void advance() override {
        halfDrift();
        solveSelfFields();
        emit(EmissionStart::HalfDrifted);
        gatherWitnessFields();
        dumpSelfFields();
        applySourcePlaneLoss();
        addExternalFields();
        applyPlanes(0.5, 0.5);
        kick();
        halfDrift();
        applyPlanes(1.0, 0.5);
    }
};

/**
 * @brief The self field is solved at @f$R_n@f$ and carried by the particles through the first
 *        half drift; first order in the self-field term. Scheme "BORIS-PRESTEP".
 *
 * Witnesses of a self-field request receive the field solved at @f$R_n@f$ right after the
 * solve, at their own @f$R_n@f$ (gatherWitnessFields()), and carry it through the first half
 * drift like the source. A witness particle born in the step has no self field in that step,
 * like every particle born under this scheme.
 */
class BorisPrestep final : public NumericalIntegrator {
public:
    explicit BorisPrestep(Context context) : NumericalIntegrator(std::move(context)) {}

    void advance() override {
        solveSelfFields();
        gatherWitnessFields();
        dumpSelfFields();
        halfDrift();
        emit(EmissionStart::HalfDrifted);
        applySourcePlaneLoss();
        addExternalFields();
        applyPlanes(0.5, 0.5);
        kick();
        halfDrift();
        applyPlanes(1.0, 0.5);
    }
};

#endif  // OPALX_BORIS_INTEGRATORS_H
