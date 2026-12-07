#include "Fields/PSI2DMagnetoStatic.h"

#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "Utilities/GeneralOpalException.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <string>

PSI2DMagnetoStatic::PSI2DMagnetoStatic(const std::string& aFilename) : Fieldmap(aFilename) {
    Type        = TPSI2DMagnetoStatic;
    normalize_m = false;

    std::ifstream in(Filename_m);
    if (!in.good()) {
        throw GeneralOpalException(
                "PSI2DMagnetoStatic", "Could not open the PSI sector map '" + Filename_m + "'");
    }
    readGrid(in);
}

PSI2DMagnetoStatic::~PSI2DMagnetoStatic() { freeMap(); }

void PSI2DMagnetoStatic::invalidFile() const {
    throw GeneralOpalException(
            "PSI2DMagnetoStatic", "Invalid PSI sector map '" + Filename_m
                                          + "': it ends early, a value cannot be read, or a "
                                            "grid size or step is out of range");
}

void PSI2DMagnetoStatic::skipTokens(std::istream& in, int n) const {
    std::string token;
    for (int i = 0; i < n; ++i) {
        if (!(in >> token)) invalidFile();
    }
}

void PSI2DMagnetoStatic::readGrid(std::istream& in) {
    double rmin = 0.0, dr = 0.0, thetaMin = 0.0, dtheta = 0.0;
    int nr = 0, nt = 0;
    if (!(in >> rmin >> dr >> thetaMin >> dtheta)) invalidFile();
    if (dr < 0) dr = -1 / dr;
    if (dtheta < 0) dtheta = -1 / dtheta;
    rmin *= Units::mm2m;
    dr *= Units::mm2m;
    thetaMin *= Units::deg2rad;
    dtheta *= Units::deg2rad;
    skipTokens(in, 13);
    if (!(in >> nr >> nt) || nr < 5 || nt < 5 || nr > 100000 || nt > 100000
        || static_cast<long long>(nr) * nt > 100000000 || !(rmin > 0) || !(dr > 0) || !(dtheta > 0)
        || !std::isfinite(rmin + dr + thetaMin + dtheta)) {
        invalidFile();
    }
    if (std::abs(thetaMin) > 1e-12) {
        throw GeneralOpalException(
                "PSI2DMagnetoStatic", "PSI sector map '" + Filename_m + "' starts at the angle "
                                              + std::to_string(thetaMin * Units::rad2deg)
                                              + " deg; the first angle must be 0");
    }
    if (nt * dtheta > Physics::two_pi + fullCircleTolerance) {
        throw GeneralOpalException(
                "PSI2DMagnetoStatic", "PSI sector map '" + Filename_m + "' covers the angles 0 .. "
                                              + std::to_string(nt * dtheta * Units::rad2deg)
                                              + " deg; a map can cover at most 360 deg");
    }
    skipTokens(in, 5);
    int count = 0;
    if (!(in >> count) || count < 0 || count > 10000000) invalidFile();
    skipTokens(in, 4);
    // This block is fixed-width numbers: two signed values need not have a space between
    // them, so it is read as numbers, not skipped as tokens.
    for (int i = 0; i < count; ++i) {
        double unused = 0.0;
        if (!(in >> unused)) invalidFile();
    }
    skipTokens(in, 6);
    std::string token;
    bool found = false;
    for (int i = 0; i < 10000 && in >> token; ++i) {
        if (token == "LREC=") {
            found = true;
            break;
        }
    }
    if (!found) invalidFile();
    skipTokens(in, 5);

    grid_m = Grid{rmin, dr, dtheta, nr, nt};
}

void PSI2DMagnetoStatic::readMap() {
    if (data_m.extent(0) != 0) {
        return;
    }

    std::ifstream in(Filename_m);
    if (!in.good()) {
        throw GeneralOpalException(
                "PSI2DMagnetoStatic::readMap",
                "Could not reopen the PSI sector map '" + Filename_m + "'");
    }
    readGrid(in);

    const int nr = grid_m.nr, nt = grid_m.nt;
    data_m    = Kokkos::DualView<double***>("PSI2DMagnetoStatic", nr, nt + 1, 3);
    auto host = data_m.view_host();

    // Per radius the file has four blocks of nt values; only the first, F, is kept. The
    // derivatives are computed from F below.
    for (int i = 0; i < nr; ++i) {
        if (i) skipTokens(in, 6);
        for (int block = 0; block < 4; ++block) {
            for (int j = 0; j < nt; ++j) {
                double value = 0.0;
                if (!(in >> value) || !std::isfinite(value)) invalidFile();
                if (block == 0) host(i, j, 0) = value * Units::kG2T;
            }
        }
    }

    // Five-point stencil, one-sided near both ends of both axes.
    const double weights[5][5] = {
            {-50, 96, -72, 32, -6},
            {-6, -20, 36, -12, 2},
            {2, -16, 0, 16, -2},
            {-2, 12, -36, 20, 6},
            {6, -32, 72, -96, 50}};
    for (int i = 0; i < nr; ++i) {
        for (int j = 0; j < nt; ++j) {
            const int ri = std::clamp(i - 2, 0, nr - 5), tj = std::clamp(j - 2, 0, nt - 5);
            double radial = 0, angular = 0;
            for (int k = 0; k < 5; ++k) {
                radial += weights[i - ri][k] * host(ri + k, j, 0);
                angular += weights[j - tj][k] * host(i, tj + k, 0);
            }
            host(i, j, 1) = radial / (24 * grid_m.dr);
            host(i, j, 2) = angular / (24 * grid_m.dtheta);
        }
    }
    for (int i = 0; i < nr; ++i) {
        for (int k = 0; k < 3; ++k) {
            host(i, nt, k) = host(i, 0, k);
        }
    }

    data_m.modify<typename decltype(data_m)::host_mirror_space>();
    data_m.sync<typename decltype(data_m)::t_dev::device_type>();
}

void PSI2DMagnetoStatic::freeMap() { data_m = Kokkos::DualView<double***>(); }

void PSI2DMagnetoStatic::applyField(
        std::shared_ptr<ParticleContainer_t> pc, double scale, double /*escale*/,
        const ElementRegions& regions) {
    // Copied to locals; the device kernel must not capture `this`.
    const Grid grid = grid_m;
    const auto data = data_m.view_device();

    auto Rview = pc->R.getView();
    auto Bview = pc->B.getView();

    Kokkos::parallel_for(
            "PSI2DMagnetoStatic::applyField", pc->getLocalNum(), KOKKOS_LAMBDA(const size_t i) {
                if (!regions.inFieldRegion(Rview(i))) return;
                computeField(data, grid, scale, Rview(i), Bview(i));
            });
}

bool PSI2DMagnetoStatic::getFieldstrength(
        const Vector_t<double, 3>& R, Vector_t<double, 3>& /*E*/, Vector_t<double, 3>& B) const {
    return !computeField(data_m.view_host(), grid_m, 1.0, R, B);
}

bool PSI2DMagnetoStatic::getFieldDerivative(
        const Vector_t<double, 3>& /*R*/, Vector_t<double, 3>& /*E*/, Vector_t<double, 3>& /*B*/,
        const DiffDirection& /*dir*/) const {
    throw GeneralOpalException("PSI2DMagnetoStatic::getFieldDerivative", "not implemented");
}

void PSI2DMagnetoStatic::getBox(double& xMin, double& xMax, double& zMin, double& zMax) const {
    const double alpha = grid_m.nt * grid_m.dtheta;
    const double rmax  = grid_m.rmin + (grid_m.nr - 1) * grid_m.dr;
    const double pi    = Physics::pi;
    // The largest x is at theta = 0. The largest z, the smallest x and the smallest z are at
    // theta = pi/2, pi and 3*pi/2, or at alpha if the sector ends before that angle. The
    // smallest x is on rmin while cos(alpha) >= 0; the smallest z is 0 while alpha <= pi.
    xMax = rmax + boxMargin;
    zMax = rmax * std::sin(std::min(alpha, 0.5 * pi)) + boxMargin;
    xMin = (alpha <= 0.5 * pi ? grid_m.rmin : rmax) * std::cos(std::min(alpha, pi)) - boxMargin;
    zMin = alpha <= pi ? 0.0 : rmax * std::sin(std::min(alpha, 1.5 * pi)) - boxMargin;
}

void PSI2DMagnetoStatic::getFieldDimensions(double& zBegin, double& zEnd) const {
    double xMin = 0.0, xMax = 0.0;
    getBox(xMin, xMax, zBegin, zEnd);
}

void PSI2DMagnetoStatic::getFieldDimensions(
        double& xIni, double& xFinal, double& yIni, double& yFinal, double& zIni,
        double& zFinal) const {
    getBox(xIni, xFinal, zIni, zFinal);
    yIni   = -std::numeric_limits<double>::max();
    yFinal = std::numeric_limits<double>::max();
}

std::optional<ApertureShape> PSI2DMagnetoStatic::getTransverseRange() const {
    double xMin = 0.0, xMax = 0.0, zMin = 0.0, zMax = 0.0;
    getBox(xMin, xMax, zMin, zMax);
    // centreY and halfY keep their defaults: no limit in y.
    ApertureShape range;
    range.centreX = 0.5 * (xMin + xMax);
    range.halfX   = 0.5 * (xMax - xMin);
    return range;
}

bool PSI2DMagnetoStatic::isInside(const Vector_t<double, 3>& r) const {
    double radius = 0.0, theta = 0.0;
    return grid_m.polar(r, radius, theta);
}

void PSI2DMagnetoStatic::swap() {}

void PSI2DMagnetoStatic::getInfo(Inform* msg) {
    (*msg) << Filename_m << " (PSI sector map, 2D static); r= " << grid_m.rmin << " .. "
           << grid_m.rmin + (grid_m.nr - 1) * grid_m.dr << " m; theta= 0 .. "
           << grid_m.nt * grid_m.dtheta * Units::rad2deg << " deg; " << grid_m.nr << " x "
           << grid_m.nt << " points;" << endl;
}

double PSI2DMagnetoStatic::getFrequency() const {
    throw GeneralOpalException("PSI2DMagnetoStatic::getFrequency", "not implemented");
}

void PSI2DMagnetoStatic::setFrequency(double /*freq*/) {
    throw GeneralOpalException("PSI2DMagnetoStatic::setFrequency", "not implemented");
}
