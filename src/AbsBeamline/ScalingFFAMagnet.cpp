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

#include "AbsBeamline/ScalingFFAMagnet.h"

#include "BeamlineGeometry/Geometry.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "Utilities/GeneralOpalException.h"

#include <algorithm>
#include <cmath>

ScalingFFAMagnet::ScalingFFAMagnet(const std::string& name) : ElementBase(name) {
    getGeometry() = Geometry::makeSBend(1., 1.);
}

ElementType ScalingFFAMagnet::getType() const { return ElementType::SCALINGFFAMAGNET; }

void ScalingFFAMagnet::initialise(PartBunch_t* bunch) {
    RefPartBunch_m = bunch;
    initialise();
    online_m = true;
}

void ScalingFFAMagnet::initialise() {
    if (!efm_m) {
        throw GeneralOpalException(
                "ScalingFFAMagnet::initialise", "No end field model is set for " + getName());
    }
    calculateDfCoefficients();
    efm_m->setMaximumDerivative(config_m.maxOrder_m);
}

void ScalingFFAMagnet::apply(
        const std::shared_ptr<ParticleContainer_t>& pc, const StepTime& /*time*/) {
    if (config_m.Bz_m == 0.) return;

    // Copied to locals; the kernels must not capture `this`.
    const ElementRegions regions        = getRegions();
    const ScalingFFAMagnetConfig config = config_m;
    const size_t count                  = pc->getLocalNum();
    auto Rview                          = pc->R.getView();
    auto Bview                          = pc->B.getView();

    // ponytail: three views allocated per call; keep them as members and grow on demand if
    // profiling shows it.
    Kokkos::View<Vector_t<double, 5>*> cylindrical("ScalingFFAMagnet::cylindrical", count);
    Kokkos::View<double*> phiSpiral("ScalingFFAMagnet::phiSpiral", count);
    Kokkos::View<double**> derivatives(
            "ScalingFFAMagnet::derivatives", count, config.maxOrder_m + 1);

    Kokkos::parallel_for(
            "ScalingFFAMagnet::getCylindricalCoordinates", count, KOKKOS_LAMBDA(const size_t i) {
                config.getCylindricalCoordinates(Rview(i), cylindrical(i));
                phiSpiral(i) = cylindrical(i)[4];
            });

    // The end field model fills derivatives 0 to maxOrder of f at every psi in one call.
    efm_m->function(phiSpiral, config.maxOrder_m, derivatives);

    Kokkos::parallel_for(
            "ScalingFFAMagnet::apply", count, KOKKOS_LAMBDA(const size_t i) {
                if (!regions.fieldAppliesAt(
                            ScalingFFAMagnet::regionCoordinates(config, cylindrical(i)))) {
                    return;
                }
                auto derivatives_i = Kokkos::subview(derivatives, i, Kokkos::ALL);
                Vector_t<double, 3> field;
                ScalingFFAMagnet::getFieldValueCylindrical(
                        config, derivatives_i, cylindrical(i), field);
                Vector_t<double, 3> contribution;
                ScalingFFAMagnet::rotateBfield(config, cylindrical(i), field, contribution);
                Bview(i) += contribution;
            });
}

void ScalingFFAMagnet::applyOnHost(
        const Vector_t<double, 3>& R, double /*t*/, Vector_t<double, 3>& /*E*/,
        Vector_t<double, 3>& B) {
    Vector_t<double, 3> contribution(0.);
    getFieldValue(R, contribution);
    B += contribution;
}

void ScalingFFAMagnet::getCylindricalCoordinates(
        const Vector_t<double, 3>& R, Vector_t<double, 5>& Rcyl) const {
    config_m.getCylindricalCoordinates(R, Rcyl);
}

void ScalingFFAMagnet::getFieldValue(const Vector_t<double, 3>& R, Vector_t<double, 3>& B) const {
    Vector_t<double, 5> cylindrical;
    config_m.getCylindricalCoordinates(R, cylindrical);
    getFieldValueFromCylindrical(cylindrical, B);
}

void ScalingFFAMagnet::getFieldValueFromCylindrical(
        const Vector_t<double, 5>& cylindrical, Vector_t<double, 3>& B) const {
    B = Vector_t<double, 3>(0.0);
    if (!getRegions().fieldAppliesAt(regionCoordinates(config_m, cylindrical))
        || config_m.Bz_m == 0)
        return;
    double storage[ScalingFFAMagnetConfig::MaxOrder + 1]{};
    // At y = 0 only the derivative of order 0 is used. Off the midplane the series uses the
    // derivatives up to maxOrder.
    const int derivativeOrder = cylindrical[1] == 0 ? 0 : static_cast<int>(config_m.maxOrder_m);
    efm_m->function(cylindrical[4], derivativeOrder, storage);
    Kokkos::View<double*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> derivatives(
            storage, config_m.maxOrder_m + 1);
    Vector_t<double, 3> field;
    getFieldValueCylindrical(config_m, derivatives, cylindrical, field);
    rotateBfield(config_m, cylindrical, field, B);
}

void ScalingFFAMagnet::getFieldExtent(double& zBegin, double& zEnd) const {
    const double r0 = std::abs(config_m.r0_m);
    zBegin          = r0 * (config_m.phiStart_m - config_m.azimuthalExtent_m);
    zEnd            = r0 * (config_m.phiStart_m + config_m.azimuthalExtent_m);
}

std::optional<ApertureShape> ScalingFFAMagnet::getFieldMapRange() const {
    ApertureShape range;
    range.type    = ApertureType::RECTANGULAR;
    range.centreX = 0.5 * (config_m.rMin_m + config_m.rMax_m) - std::abs(config_m.r0_m);
    range.halfX   = 0.5 * (config_m.rMax_m - config_m.rMin_m);
    range.centreY = 0.0;
    range.halfY   = config_m.verticalExtent_m;
    return range;
}

bool ScalingFFAMagnet::isInside(const Vector_t<double, 3>& r) const {
    Vector_t<double, 5> cylindrical;
    config_m.getCylindricalCoordinates(r, cylindrical);
    return getRegions().fieldAppliesAt(regionCoordinates(config_m, cylindrical));
}

std::vector<SupportBox> ScalingFFAMagnet::getLocalSupportBoxes(const double /*reach*/) const {
    // Larger than any rounding difference between regionCoordinates() and the box test [m].
    constexpr double margin           = 1e-6;
    const ScalingFFAMagnetConfig& cfg = config_m;
    std::vector<SupportBox> boxes;
    // With R0 = 0 every point has psi = NaN or infinite, so the region is empty.
    if (cfg.r0_m == 0.0 || cfg.rMax_m <= 0.0 || cfg.rMax_m < cfg.rMin_m
        || cfg.verticalExtent_m < 0.0 || cfg.azimuthalExtent_m < 0.0) {
        return boxes;
    }
    const double halfY = cfg.verticalExtent_m + margin;

    if (cfg.rMin_m <= 0.0) {
        // The region reaches the centre of the ring: one box around the disc of radius rMax.
        const double halfR = cfg.rMax_m + margin;
        boxes.push_back(
                {Vector_t<double, 3>({-cfg.r0_m, 0.0, 0.0}),
                 {Vector_t<double, 3>({1.0, 0.0, 0.0}), Vector_t<double, 3>({0.0, 1.0, 0.0}),
                  Vector_t<double, 3>({0.0, 0.0, 1.0})},
                 Vector_t<double, 3>({halfR, halfY, halfR})});
        return boxes;
    }

    // Along the circle of radius |R0| the arc length is s = |R0| phi for both signs of R0, and
    // the curvature is 1 / R0. A point at radius r has the radial offset x = r - |R0| from that
    // circle if R0 > 0, and x = |R0| - r if R0 < 0.
    const double r0    = std::abs(cfg.r0_m);
    const double ratio = cfg.rMax_m / cfg.rMin_m;
    // In each band the spiral turns the ends by at most 0.1 rad. The radii grow geometrically.
    const int bands = static_cast<int>(std::min(
            64.0, std::max(1.0, std::ceil(std::abs(cfg.tanDelta_m) * std::log(ratio) / 0.1))));
    for (int i = 0; i < bands; ++i) {
        const double ra = cfg.rMin_m * std::pow(ratio, static_cast<double>(i) / bands);
        const double rb =
                i + 1 == bands ? cfg.rMax_m
                               : cfg.rMin_m * std::pow(ratio, static_cast<double>(i + 1) / bands);
        // In the region phi = psi + phiStart + tanDelta * ln(r / |R0|) and atan2 gives
        // -pi <= phi <= pi.
        const double turnA = cfg.tanDelta_m * std::log(ra / r0);
        const double turnB = cfg.tanDelta_m * std::log(rb / r0);
        const double low   = std::max(
                -Physics::pi, cfg.phiStart_m - cfg.azimuthalExtent_m + std::min(turnA, turnB));
        const double high = std::min(
                Physics::pi, cfg.phiStart_m + cfg.azimuthalExtent_m + std::max(turnA, turnB));
        if (low > high) continue;
        const double rLow                  = ra - margin;
        const double rHigh                 = rb + margin;
        const double xLow                  = cfg.r0_m > 0.0 ? rLow - r0 : r0 - rHigh;
        const double xHigh                 = cfg.r0_m > 0.0 ? rHigh - r0 : r0 - rLow;
        const std::vector<SupportBox> band = getAnnularSupportBoxes(
                1.0 / cfg.r0_m, r0 * low - margin, r0 * high + margin, xLow, xHigh, halfY);
        boxes.insert(boxes.end(), band.begin(), band.end());
    }
    return boxes;
}

void ScalingFFAMagnet::setEndField(std::shared_ptr<endfieldmodel::EndFieldModel> endField) {
    efm_m = endField;
}

void ScalingFFAMagnet::setupEndField(const endfieldmodel::EndFieldModel& model) {
    efm_m = std::shared_ptr<endfieldmodel::EndFieldModel>(model.clone());
    efm_m->rescale(1.0 / std::abs(getR0()));  // efm_m is now in radians
    efm_m->initialise();
    if (config_m.azimuthalExtent_m < 0.0) {
        config_m.azimuthalExtent_m = efm_m->getEndLength() * 5. + efm_m->getCentreLength() * 0.5;
    }
    double sLength      = efm_m->getCentreLength() * std::abs(config_m.r0_m);
    getGeometry()       = Geometry::makeSBend(sLength, 1 / config_m.r0_m);
    config_m.phiStart_m = efm_m->getCentreLength() / 2.0;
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
