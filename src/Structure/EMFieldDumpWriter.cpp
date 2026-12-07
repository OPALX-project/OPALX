//
// Function writeEMFieldDumps
//   Writes the external fields of the tracked line on the grids of the DUMPEMFIELDS requests.
//
// Copyright (c) 2017, Chris Rogers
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
#include "Structure/EMFieldDumpWriter.h"

#include <cmath>
#include <fstream>

#include "Elements/OpalBeamline.h"
#include "Fields/Interpolation/NDGrid.h"
#include "Physics/Units.h"
#include "Utilities/OpalException.h"

extern Inform* gmsg;

namespace {

    void writeHeader(std::ofstream& fout, int numPoints, bool cylindrical) {
        const char* const columns[2][10] = {
                {"x [m]", "y [m]", "z [m]", "t [ns]", "Bx [T]", "By [T]", "Bz [T]", "Ex [MV/m]",
                 "Ey [MV/m]", "Ez [MV/m]"},
                {"r [m]", "phi [deg]", "y [m]", "t [ns]", "Br [T]", "Bphi [T]", "By [T]",
                 "Er [MV/m]", "Ephi [MV/m]", "Ey [MV/m]"}};
        fout << numPoints << "\n";
        for (int i = 0; i < 10; ++i) {
            fout << i + 1 << (i < 9 ? "  " : " ") << columns[cylindrical][i] << "\n";
        }
        fout << 0 << std::endl;
    }

    void writeFieldLine(
            const ElementSet& elements, const opalx::run::EMFieldDumpDescription& dump,
            const std::vector<double>& position, std::ofstream& fout) {
        const double time = position[3];
        const double c = std::cos(position[1]), s = std::sin(position[1]);
        Vector_t<double, 3> point(position[0], position[1], position[2]);
        if (dump.cylindrical) {
            // position is (r, phi, y); the lab point is (x, y, z) with y vertical.
            point = Vector_t<double, 3>(
                    position[0] * c + dump.origin[0], position[2] + dump.origin[1],
                    position[0] * s + dump.origin[2]);
        }
        Vector_t<double, 3> E{};
        Vector_t<double, 3> B{};
        // The grid time is in ns; the elements take seconds.
        OpalBeamline::applyOnHost(elements, point, time * Units::ns2s, E, B);
        if (dump.cylindrical) {
            B = Vector_t<double, 3>(B[0] * c + B[2] * s, -B[0] * s + B[2] * c, B[1]);
            E = Vector_t<double, 3>(E[0] * c + E[2] * s, -E[0] * s + E[2] * c, E[1]);
            fout << position[0] << " " << position[1] * Units::rad2deg << " " << position[2] << " "
                 << time << " ";
        } else {
            fout << point[0] << " " << point[1] << " " << point[2] << " " << time << " ";
        }
        fout << B[0] << " " << B[1] << " " << B[2] << " ";
        fout << E[0] * Units::Vpm2MVpm << " " << E[1] * Units::Vpm2MVpm << " "
             << E[2] * Units::Vpm2MVpm << "\n";
    }

    void print(Inform& os, const opalx::run::EMFieldDumpDescription& dump) {
        os << "* ************* D U M P  E M  F I E L D S "
              "****************************************** "
           << endl;
        os << "* File name: '" << dump.fileName << "'\n";
        const char* const axes[2][4]  = {{"X", "Y", "Z", "T"}, {"R", "PHI", "Y", "T"}};
        const char* const units[2][4] = {
                {" [m]\n", " [m]\n", " [m]\n", " [ns]\n"},
                {" [m]\n", " [rad]\n", " [m]\n", " [ns]\n"}};
        if (dump.cylindrical) {
            os << "* Coordinate system: CYLINDRICAL, origin (" << dump.origin[0] << ", "
               << dump.origin[1] << ", " << dump.origin[2] << ") [m]\n";
        }
        for (int i = 0; i < 4; ++i) {
            const char* axis = axes[dump.cylindrical][i];
            const char* unit = units[dump.cylindrical][i];
            os << "* " << axis << "_START   = " << dump.start[i] << unit << "* D" << axis
               << "        = " << dump.spacing[i] << unit << "* " << axis
               << "_STEPS   = " << dump.steps[i] << '\n';
        }
        os << "* "
              "********************************************************************************** "
           << endl;
    }

}  // namespace

void writeEMFieldDumps(
        const std::vector<opalx::run::EMFieldDumpDescription>& dumps, const ElementSet& elements) {
    for (const opalx::run::EMFieldDumpDescription& dump : dumps) {
        print(*gmsg << level5, dump);

        std::array<int, 4> steps      = dump.steps;
        std::array<double, 4> spacing = dump.spacing;
        std::array<double, 4> start   = dump.start;
        interpolation::NDGrid grid(4, steps.data(), spacing.data(), start.data());

        std::ofstream fout(dump.fileName, std::ofstream::out);
        if (!fout.good()) {
            throw OpalException(
                    "writeEMFieldDumps", "Failed to open DumpEMFields file " + dump.fileName);
        }
        writeHeader(fout, grid.end().toInteger(), dump.cylindrical);
        std::vector<double> position(4);
        for (interpolation::Mesh::Iterator it = grid.begin(); it < grid.end(); ++it) {
            it.getPosition(&position[0]);
            writeFieldLine(elements, dump, position, fout);
        }
        if (!fout.good()) {
            throw OpalException(
                    "writeEMFieldDumps", "Something went wrong during writing " + dump.fileName);
        }
    }
}
