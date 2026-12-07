#include "AbsBeamline/CyclotronSector.h"

#include "Fields/PSI2DMagnetoStatic.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "Utilities/GeneralOpalException.h"
#include "Utility/Inform.h"

#include <cmath>
#include <iomanip>
#include <sstream>

extern Inform* gmsg;

CyclotronSector::CyclotronSector(const std::string& name)
    : FieldmapElement(name, TPSI2DMagnetoStatic) {}

ElementType CyclotronSector::getType() const { return ElementType::CYCLOTRONSECTOR; }

void CyclotronSector::apply(const std::shared_ptr<ParticleContainer_t>& pc, const StepTime& time) {
    FieldmapElement::apply(pc, time);
    if (getFieldmap() == nullptr || coils_m.extent(0) == 0) return;

    // Copied to locals; the device kernel must not capture `this`.
    const auto coils             = coils_m.view_device();
    const auto grid              = this->grid();
    const ElementRegions regions = getRegions();
    auto Rview                   = pc->R.getView();
    auto Bview                   = pc->B.getView();
    Kokkos::parallel_for(
            "CyclotronSector::apply", pc->getLocalNum(),
            KOKKOS_LAMBDA(const size_t i) { addCoils(coils, grid, regions, Rview(i), Bview(i)); });
}

void CyclotronSector::applyOnHost(
        const Vector_t<double, 3>& R, double t, Vector_t<double, 3>& E, Vector_t<double, 3>& B) {
    FieldmapElement::applyOnHost(R, t, E, B);
    if (getFieldmap() == nullptr || coils_m.extent(0) == 0) return;
    addCoils(coils_m.view_host(), grid(), getRegions(), R, B);
}

void CyclotronSector::initialise(PartBunch_t* bunch) {
    FieldmapElement::initialise(bunch);

    const auto grid    = this->grid();
    const double angle = grid.nt * grid.dtheta;
    const double rmax  = grid.rmin + (grid.nr - 1) * grid.dr;

    std::ostringstream error;
    error << std::setprecision(15) << "\"" << getName() << "\": ";
    if (symmetry_m && std::abs(angle - Physics::two_pi / *symmetry_m) > 1e-8) {
        error << "the field map \"" << getFieldMapFN() << "\" covers " << angle
              << " rad, but SYM = " << *symmetry_m
              << " needs 2*pi/SYM = " << Physics::two_pi / *symmetry_m << " rad.";
        throw GeneralOpalException("CyclotronSector::initialise", error.str());
    }
    const auto checkRadius = [&](const char* attribute, std::optional<double> given, double map,
                                 const char* which) {
        if (!given || std::abs(*given - map) <= 1e-10) return;
        error << attribute << " = " << *given << " m, but the " << which
              << " radius of the field map \"" << getFieldMapFN() << "\" is " << map << " m.";
        throw GeneralOpalException("CyclotronSector::initialise", error.str());
    };
    checkRadius("RMIN", rmin_m, grid.rmin, "first");
    checkRadius("RMAX", rmax_m, rmax, "last");

    Inform msg("CyclotronSector ", *gmsg);
    msg << level2 << getName() << ": sector of " << angle * Units::rad2deg
        << " deg, field for y = " << vmin_m << " .. " << vmax_m << " m" << endl;
}

std::optional<ApertureShape> CyclotronSector::getFieldMapRange() const {
    auto range = FieldmapElement::getFieldMapRange();
    if (range) {
        range->centreY = 0.5 * (vmin_m + vmax_m);
        range->halfY   = 0.5 * (vmax_m - vmin_m);
    }
    return range;
}

void CyclotronSector::setSymmetry(std::optional<int> symmetry) { symmetry_m = symmetry; }

void CyclotronSector::setVerticalRange(double vmin, double vmax) {
    vmin_m = vmin;
    vmax_m = vmax;
}

void CyclotronSector::setRadii(std::optional<double> rmin, std::optional<double> rmax) {
    rmin_m = rmin;
    rmax_m = rmax;
}

void CyclotronSector::setTrimCoils(const std::vector<TrimCoil>& coils) {
    coils_m   = Kokkos::DualView<TrimCoil*>("CyclotronSector::coils", coils.size());
    auto host = coils_m.view_host();
    for (size_t k = 0; k < coils.size(); ++k) {
        host(k) = coils[k];
    }
    coils_m.modify<typename decltype(coils_m)::host_mirror_space>();
    coils_m.sync<typename decltype(coils_m)::t_dev::device_type>();
}

PSI2DMagnetoStatic::Grid CyclotronSector::grid() const {
    // The constructor asked Fieldmap::getFieldmap() for this format.
    return static_cast<const PSI2DMagnetoStatic*>(getFieldmap())->getGrid();
}
