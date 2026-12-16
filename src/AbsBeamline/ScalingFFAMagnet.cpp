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

#include <cmath>

#include "AbsBeamline/BeamlineVisitor.h"
#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbsBeamline/ScalingFFAMagnet.h"
#include "PartBunch/PartBunch.h"
#include "Utilities/GeneralOpalException.h"

extern Inform* gmsg;

ScalingFFAMagnet::ScalingFFAMagnet(const std::string& name)
    : ElementBase(name), planarArcGeometry_m(Geometry::makeSBend(1., 1.)) {}

ScalingFFAMagnet::ScalingFFAMagnet(const ScalingFFAMagnet& right)
    : ElementBase(right),
      planarArcGeometry_m(right.planarArcGeometry_m),
      config_m(right.config_m),
      efm_m(right.efm_m),
      endFieldName_m(right.endFieldName_m),
      efmInitialised_m(right.efmInitialised_m) {
    RefPartBunch_m = right.RefPartBunch_m;
}

ScalingFFAMagnet* ScalingFFAMagnet::clone() const {
    auto* magnet = new ScalingFFAMagnet(*this);
    return magnet;
}

// Keep the CUDA extended lambdas in one translation unit so their host wrappers
// use the same generated callbacks.
void scaling_ffa_detail::FieldEvaluator::evaluate(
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

void ScalingFFAMagnet::apply(const std::shared_ptr<ParticleContainer_t>& pc) {
    // This accumulating API contributes no field at B0=0. Keep the element
    // in geometry/aperture traversal; raw getters still overwrite their output.
    if (config_m.Bz_m == 0.) return;
    // Kernel launch over all particles
    scaling_ffa_detail::FieldEvaluator::evaluate(
            config_m, efm_m, pc->R.getView(), pc->B.getView(), true, &pc->externalFieldScratch());
}

void ScalingFFAMagnet::getCylindricalCoordinates(
        const Vector_t<double, 3>& R, Vector_t<double, 5>& Rcyl) const {
    getCylindricalCoordinates(config_m, R, Rcyl);
}

void ScalingFFAMagnet::getFieldValue(const Vector_t<double, 3>& R, Vector_t<double, 3>& B) const {
    // Scalar reference tracking uses the same cylindrical field polynomial as
    // the particle kernel, with host storage rather than one-particle launches.
    Vector_t<double, 5> cylindrical;
    config_m.getCylindricalCoordinates(R, cylindrical);
    getFieldValueFromChart(cylindrical, B);
}

void ScalingFFAMagnet::getFieldValueFromChart(
        const Vector_t<double, 5>& cylindrical, Vector_t<double, 3>& B) const {
    B = Vector_t<double, 3>(0.0);
    if (!config_m.contains(cylindrical) || config_m.Bz_m == 0) return;
    double storage[ScalingFFAMagnetConfig::MaxOrder + 1]{};
    // At y=0 every higher-order term vanishes exactly. Off plane, the
    // polynomial uses derivatives only through maxOrder (never maxOrder+1).
    const int derivativeOrder = cylindrical[1] == 0 ? 0 : static_cast<int>(config_m.maxOrder_m);
    efm_m->function(cylindrical[4], derivativeOrder, storage);
    Kokkos::View<double*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> derivatives(
            storage, config_m.maxOrder_m + 1);
    Vector_t<double, 3> field;
    getFieldValueCylindrical(config_m, derivatives, cylindrical, field);
    rotateBfield(config_m, cylindrical, field, B);
}

void ScalingFFAMagnet::initialise() {
    calculateDfCoefficients();
    setupEndField();
    if (efm_m) {
        efm_m->setMaximumDerivative(config_m.maxOrder_m);
    }
}

void ScalingFFAMagnet::initialise(PartBunch_t* bunch) {
    RefPartBunch_m = bunch;
    initialise();
}

void ScalingFFAMagnet::finalise() {
    efm_m->finalise();
    RefPartBunch_m = nullptr;
}

void ScalingFFAMagnet::setEndField(std::shared_ptr<endfieldmodel::EndFieldModel> endField) {
    efm_m            = endField;
    efmInitialised_m = false;
}

Geometry& ScalingFFAMagnet::getGeometry() { return planarArcGeometry_m; }

const Geometry& ScalingFFAMagnet::getGeometry() const { return planarArcGeometry_m; }

void ScalingFFAMagnet::accept(BeamlineVisitor& visitor) const {
    visitor.visitScalingFFAMagnet(*this);
    setupEndField();
}

bool ScalingFFAMagnet::isInside(const Vector_t<double, 3>& rCart) const {
    return config_m.contains(rCart);
}

void ScalingFFAMagnet::apply(
        const Vector_t<double, 3>& R, const Vector_t<double, 3>& /*P*/, const double& /*t*/,
        Vector_t<double, 3>& /*E*/, Vector_t<double, 3>& B) {
    Vector_t<double, 3> contribution(0.);
    getFieldValue(R, contribution);
    B += contribution;
}

void ScalingFFAMagnet::calculateDfCoefficients() {
    std::vector<std::vector<double>> dfVec =
            std::vector<std::vector<double>>(config_m.maxOrder_m + 1);
    dfVec[0] = std::vector<double>(1, 1.);                 // f_0 = 1.*0th derivative
    for (size_t n = 0; n < config_m.maxOrder_m; n += 2) {  // n indexes the power in z
        dfVec[n + 1] = std::vector<double>(dfVec[n].size() + 1, 0);
        for (size_t i = 0; i < dfVec[n].size(); ++i) {  // i indexes the derivative
            dfVec[n + 1][i + 1] = dfVec[n][i] / (n + 1);
        }
        if (n + 1 == config_m.maxOrder_m) {
            break;
        }
        dfVec[n + 2] = std::vector<double>(dfVec[n].size() + 2, 0);
        for (size_t i = 0; i < dfVec[n].size(); ++i) {  // i indexes the derivative
            dfVec[n + 2][i] =
                    -(config_m.k_m - n) * (config_m.k_m - n) / (n + 1) * dfVec[n][i] / (n + 2);
        }
        for (size_t i = 0; i < dfVec[n + 1].size(); ++i) {  // i indexes the derivative
            dfVec[n + 2][i] +=
                    2 * (config_m.k_m - n) * config_m.tanDelta_m * dfVec[n + 1][i] / (n + 2);
            dfVec[n + 2][i + 1] -=
                    (1 + config_m.tanDelta_m * config_m.tanDelta_m) * dfVec[n + 1][i] / (n + 2);
        }
    }
    for (size_t i = 0; i < ScalingFFAMagnetConfig::CoefficientCount; ++i) {
        config_m.dfCoefficients_m[i] = 0.;
    }
    for (size_t n = 0; n < dfVec.size(); ++n) {
        for (size_t i = 0; i < dfVec[n].size(); ++i) {
            config_m.dfCoefficients_m[n * (ScalingFFAMagnetConfig::MaxOrder + 1) + i] = dfVec[n][i];
        }
    }
}

void ScalingFFAMagnet::setMaxOrder(size_t maxOrder) {
    if (maxOrder > ScalingFFAMagnetConfig::MaxOrder) {
        throw GeneralOpalException(
                "ScalingFFAMagnet::setMaxOrder",
                "GPU-compatible field expansions are limited to order 20");
    }
    config_m.maxOrder_m = maxOrder;
}

// Note this is tested in OpalScalingFFAMagnetTest.*
void ScalingFFAMagnet::setupEndField() const {
    if (efmInitialised_m) {
        return;
    }
    if (endFieldName_m == "") {
        if (!efm_m) {
            throw GeneralOpalException(
                    "ScalingFFAMagnet::setupEndField",
                    "EndFieldName is blank but EndFieldModel not set");
        }
        return;
    }
    auto efmMan = endfieldmodel::EndFieldModelManager::getEFMManager();
    auto efm    = efmMan->getEndFieldModel(endFieldName_m);
    efm_m       = std::shared_ptr<endfieldmodel::EndFieldModel>(efm->clone());
    efm_m->rescale(1.0 / std::abs(getR0()));  // efm_m is now in radians
    efm_m->initialise();
    if (config_m.azimuthalExtent_m < 0.0) {
        config_m.azimuthalExtent_m = efm_m->getEndLength() * 5. + efm_m->getCentreLength() * 0.5;
    }
    double sLength      = efm_m->getCentreLength() * std::abs(config_m.r0_m);
    planarArcGeometry_m = Geometry::makeSBend(sLength, 1 / config_m.r0_m);
    efmInitialised_m    = true;
}

void ScalingFFAMagnet::getFieldExtent(double& zBegin, double& zEnd) const {
    setupEndField();
    getZMin(zBegin);
    getZMax(zEnd);
}

void ScalingFFAMagnet::getZMin(double& zBegin) const {
    double beginPhi = -config_m.azimuthalExtent_m + efm_m->getCentreLength() / 2.0;
    if (beginPhi < -M_PI / 2) {
        beginPhi = -M_PI / 2;
    }
    Vector_t<double, 3> cylBegin = {config_m.rMax_m, 0.0, beginPhi};
    Vector_t<double, 3> cartBegin;
    getCartesianCoordinates(cylBegin, cartBegin);
    zBegin = cartBegin[2];
}

void ScalingFFAMagnet::getZMax(double& zEnd) const {
    double endPhi = config_m.azimuthalExtent_m + efm_m->getCentreLength() / 2.0;
    if (endPhi < -M_PI / 2) {
        endPhi = M_PI / 2;
    }
    Vector_t<double, 3> cylEnd = {config_m.rMax_m, 0.0, endPhi};
    Vector_t<double, 3> cartEnd;
    getCartesianCoordinates(cylEnd, cartEnd);
    zEnd = cartEnd[2];
}

void ScalingFFAMagnet::getCartesianCoordinates(
        const Vector_t<double, 3>& Rcyl, Vector_t<double, 3>& Rcart) const {
    Rcart[0] = Rcyl[0] * std::cos(Rcyl[2]) - config_m.r0_m;
    Rcart[1] = Rcyl[1];
    Rcart[2] = Rcyl[0] * std::sin(Rcyl[2]);
}

std::vector<std::vector<double>> ScalingFFAMagnet::getDfCoefficients() const {
    std::vector<std::vector<double>> dfCoefficients(config_m.MaxOrder + 1);
    for (size_t n = 0; n < config_m.MaxOrder + 1; ++n) {
        dfCoefficients[n] = std::vector<double>(config_m.MaxOrder + 1);
        for (size_t i = 0; i < config_m.MaxOrder + 1; ++i) {
            dfCoefficients[n][i] =
                    config_m.dfCoefficients_m[n * (ScalingFFAMagnetConfig::MaxOrder + 1) + i];
        }
    }
    return dfCoefficients;
}

void ScalingFFAMagnet::goOnline(const double& kineticEnergy) {
    ElementBase::goOnline(kineticEnergy);
    initialise();
}

void ScalingFFAMagnet::goOffline() {
    ElementBase::goOffline();
    finalise();
}
