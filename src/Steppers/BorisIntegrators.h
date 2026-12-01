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
 * the kick and the second half drift over its fractional dt; it starts half drifted.
 */
class BorisMidpoint final : public NumericalIntegrator {
public:
    explicit BorisMidpoint(Context context) : NumericalIntegrator(std::move(context)) {}

    void advance() override {
        halfDrift();
        solveSelfFields();
        emit(EmissionStart::HalfDrifted);
        applySourcePlaneLoss();
        addExternalFields();
        kick();
        halfDrift();
    }
};

/**
 * @brief The self field is solved at @f$R_n@f$ and carried by the particles through the first
 *        half drift; first order in the self-field term. Scheme "BORIS-PRESTEP".
 */
class BorisPrestep final : public NumericalIntegrator {
public:
    explicit BorisPrestep(Context context) : NumericalIntegrator(std::move(context)) {}

    void advance() override {
        solveSelfFields();
        halfDrift();
        emit(EmissionStart::HalfDrifted);
        applySourcePlaneLoss();
        addExternalFields();
        kick();
        halfDrift();
    }
};

#endif  // OPALX_BORIS_INTEGRATORS_H
