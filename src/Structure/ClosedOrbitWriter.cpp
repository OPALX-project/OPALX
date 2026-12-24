//
// Class ClosedOrbitWriter
//   Writes the closed orbit of one beam on a RING (*_closedorbit.sdds).
//
#include "Structure/ClosedOrbitWriter.h"

#include "Utility/IpplInfo.h"

#include <cmath>

ClosedOrbitWriter::ClosedOrbitWriter(const std::string& fileName) : SDDSWriter(fileName, false) {}

void ClosedOrbitWriter::write(const closed_orbit::Result& result) {
    if (ippl::Comm->rank() != 0) return;
    const closed_orbit::Optics& optics = result.optics;

    addDescription("Closed orbit, optics and transfer matrices", "closed orbit");
    addDefaultParameters();
    const auto real = [&](const std::string& name, const std::string& description, double value) {
        addParameter(name, "double", description, toString(value));
    };
    real("tune_x", "Fractional eigen-tune of the x mode", optics.tunes[0]);
    real("tune_y", "Fractional eigen-tune of the y mode", optics.tunes[1]);
    real("full_tune_x", "Phase advance of one turn / 2 pi in x", optics.fullTunes[0]);
    real("full_tune_y", "Phase advance of one turn / 2 pi in y", optics.fullTunes[1]);
    addParameter("stable", "long", "1 if both tunes are real", optics.stable ? 1 : 0);
    addParameter(
            "coupled", "long", "1 if an off-diagonal block of the one-turn matrix is above 1e-4",
            optics.coupled ? 1 : 0);
    real("T0", "Time of one turn (s)", result.turnTime);
    real("circumference", "Path length of one turn (m)", result.circumference);
    real("eta", "Slip factor (dT/T0)/delta", optics.slipFactor);
    real("alpha_p", "Momentum compaction eta + 1/gamma^2", optics.momentumCompaction);
    real("p0", "Momentum of the closed orbit (beta gamma)", result.momentum);
    addParameter("iterations", "long", "Newton iterations", result.newton.iterations);
    real("residual", "Largest component of T(u) - u", result.newton.residual);
    addParameter(
            "converged", "long", "1 if the residual is below 1e-10, 0 if the search stalled",
            result.newton.converged ? 1 : 0);
    if (result.match) {
        real("emittance_n_x", "Normalised rms emittance in x (m rad)", result.match->emittances[0]);
        real("emittance_n_y", "Normalised rms emittance in y (m rad)", result.match->emittances[1]);
        real("current", "Current of the self field in the matched sizes (A)",
             result.match->current);
        real("sigma_delta", "rms of dp/p0 in the matched sizes", result.match->deltaSpread);
        real("bare_tune_x", "Full tune in x without the self field", result.match->bareTunes[0]);
        real("bare_tune_y", "Full tune in y without the self field", result.match->bareTunes[1]);
    }
    addInfo("ascii", 1);

    columns_m.addColumn("element", "string", "", "Element whose entrance plane it is, or LAUNCH");
    columns_m.addColumn("s", "double", "m", "Path length from the launch plane");
    columns_m.addColumn("t", "double", "s", "Time from the launch plane");
    columns_m.addColumn("x", "double", "m", "Closed orbit x in the frame of the plane");
    columns_m.addColumn("px_p0", "double", "1", "Closed orbit px/p0");
    columns_m.addColumn("y", "double", "m", "Closed orbit y in the frame of the plane");
    columns_m.addColumn("py_p0", "double", "1", "Closed orbit py/p0");
    for (const char* axis : {"x", "y"}) {
        const std::string a(axis);
        columns_m.addColumn("beta_" + a, "double", "m", "Beta function in " + a);
        columns_m.addColumn("alpha_" + a, "double", "1", "Alpha function in " + a);
        columns_m.addColumn("mu_" + a, "double", "rad", "Phase advance in " + a);
    }
    columns_m.addColumn("D_x", "double", "m", "Dispersion of x");
    columns_m.addColumn("D_px", "double", "1", "Dispersion of px/p0");
    columns_m.addColumn("D_y", "double", "m", "Dispersion of y");
    columns_m.addColumn("D_py", "double", "1", "Dispersion of py/p0");
    if (result.match) {
        columns_m.addColumn("sigma_x", "double", "m", "rms size of the matched beam in x");
        columns_m.addColumn("sigma_y", "double", "m", "rms size of the matched beam in y");
    }
    for (int i = 1; i <= 6; ++i)
        for (int j = 1; j <= 6; ++j)
            columns_m.addColumn(
                    "R" + std::to_string(i) + std::to_string(j), "double", "",
                    "Transfer matrix from the launch plane in (x, px/p0, y, py/p0, t, delta)");

    open();
    writeHeader();
    for (std::size_t k = 0; k < result.rows.size(); ++k) {
        const closed_orbit::PlaneRow& row        = result.rows[k];
        const closed_orbit::PlaneOptics& planeOp = optics.planes[k];
        columns_m.addColumnValue("element", row.name);
        columns_m.addColumnValue("s", row.pathLength);
        columns_m.addColumnValue("t", row.time);
        columns_m.addColumnValue("x", row.orbit[0]);
        columns_m.addColumnValue("px_p0", row.orbit[1]);
        columns_m.addColumnValue("y", row.orbit[2]);
        columns_m.addColumnValue("py_p0", row.orbit[3]);
        for (std::size_t p = 0; p < 2; ++p) {
            const std::string a = p == 0 ? "x" : "y";
            columns_m.addColumnValue("beta_" + a, planeOp.beta[p]);
            columns_m.addColumnValue("alpha_" + a, planeOp.alpha[p]);
            columns_m.addColumnValue("mu_" + a, planeOp.phase[p]);
        }
        columns_m.addColumnValue("D_x", planeOp.dispersion[0]);
        columns_m.addColumnValue("D_px", planeOp.dispersion[1]);
        columns_m.addColumnValue("D_y", planeOp.dispersion[2]);
        columns_m.addColumnValue("D_py", planeOp.dispersion[3]);
        if (result.match) {
            const closed_orbit::Matrix4& sigma = result.match->covariances[k];
            columns_m.addColumnValue("sigma_x", std::sqrt(sigma[0][0]));
            columns_m.addColumnValue("sigma_y", std::sqrt(sigma[2][2]));
        }
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j)
                columns_m.addColumnValue(
                        "R" + std::to_string(i + 1) + std::to_string(j + 1), row.matrix[i][j]);
        writeRow();
    }
    close();
}
