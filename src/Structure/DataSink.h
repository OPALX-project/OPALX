//
// Class DataSink
//   This class acts as an observer during the calculation. It generates diagnostic
//   output of the accelerated beam such as statistical beam descriptors of particle
//   positions, momenta, beam phase space (emittance) etc. These are written to file
//   at periodic time steps during the calculation.
//
//   This class also writes the full beam phase space to an H5 file at periodic time
//   steps in the calculation (this period is different from that of the statistical
//   numbers).
//
// Copyright (c) 2008 - 2020, Paul Scherrer Institut, Villigen PSI, Switzerland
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
#ifndef _OPAL_DATA_SINK_H
#define _OPAL_DATA_SINK_H

#include "Structure/BinConfigWriter.h"
#include "Structure/DataSinkOptions.h"
#include "Structure/DirichletPlaneWriter.h"
#include "Structure/H5Writer.h"
#include "Structure/ReferenceField.h"
#include "Structure/StatWriter.h"

#include <array>
#include <functional>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

class H5PartWrapper;

class DataSink {
private:
    typedef std::unique_ptr<StatWriter> statWriter_t;
    typedef std::unique_ptr<H5Writer> h5Writer_t;

public:
    /// The outputs due at one tracking step.
    struct StepOutputs {
        bool phaseSpace = false;  ///< H5 phase space (PSDUMPFREQ).
        bool statistics = false;  ///< Statistics row (STATDUMPFREQ).
        bool stepLine   = false;  ///< Per-container step line in the log (STEPINFOFREQ).
        bool rankLoad   = false;  ///< Particle load per rank in the log (PRINTRANKDISTRFREQ).
    };

    /// Per container the external fields {B (T), E (V/m)} at its reference particle.
    /// The external field at the reference particle of each container.
    using ReferenceFields = std::vector<ReferenceField>;

    /**
     * @brief What a charge-density snapshot of a space-charge solve was taken at
     *        (writeChargeDensity()). Positions are in the frame of the mesh [m].
     */
    struct ChargeDensitySnapshot {
        std::string label;        ///< Event the snapshot belongs to.
        long long step    = 0;    ///< Global tracking step.
        double time       = 0.0;  ///< Time of the solve [s].
        double pathLength = 0.0;  ///< Path length s of the source's reference particle [m].
        std::string frame;        ///< Name of the frame of the mesh.
        std::array<long long, 3> shape{0, 0, 0};  ///< Mesh points, without ghost cells.
        Vector_t<double, 3> origin{0.0}, spacing{0.0};
        Vector_t<double, 3> lower{0.0}, upper{0.0};  ///< Bounds of the mesh domain.
        long long particleCount = 0;                 ///< Global number of source particles.
        double particleCharge   = 0.0;               ///< Charge of the source [C].
        std::optional<double> mirrorPlaneZ;          ///< z of the mirror plane, if any.
    };

    /**
     * @param h5wrappers One H5 wrapper per particle container if @p options enable HDF5, none
     *        otherwise.
     * @param outputBasename Stem of the statistics and phase-space files.
     * @param inputFileName Input file named in the headers of the statistics files.
     */
    DataSink(
            const DataSinkOptions& options, const std::vector<H5PartWrapper*>& h5wrappers,
            size_t numParticleContainers, const std::string& outputBasename,
            const std::string& inputFileName, bool appendStatistics = false);

    /** Basename stem for per-container diagnostics: @c basename if @p numContainers<=1 else @c
     * basename_cN. */
    static std::string diagnosticStemForContainer(
            const std::string& inputBasename, size_t numContainers, size_t index);

    /**
     * @brief The outputs due at global step @p step: a dump or the rank load at the last step
     *        of every cycle of its frequency, the step line at every multiple of STEPINFOFREQ.
     */
    [[nodiscard]] StepOutputs outputsDue(long long step) const;

    /// Moment groups the outputs @p due read for a container with or without spin; no
    /// phase-space groups without HDF5.
    [[nodiscard]] opalx::moments::Request requiredMoments(
            const StepOutputs& due, bool hasSpin) const;

    /**
     * @brief The output of one tracking step: the step lines, the statistics and phase-space
     *        dumps and the rank load that are @p due. Collective.
     * @param computed Moments already computed at this particle state, reused where they hold
     *        what requiredMoments() lists; others are computed.
     * @param referenceFields Called only if a dump is due.
     * @param reportedBinCount Field solver bins for the statistics.
     * @throws OpalException if the path length of a non-empty container is not finite.
     */
    void writeStep(
            PartBunch_t& bunch, const StepOutputs& due,
            std::span<const opalx::moments::BeamMoments> computed,
            const std::function<ReferenceFields()>& referenceFields, int reportedBinCount);

    /**
     * @brief After the last step, the dumps that the step loop did not write at it: the
     *        phase space and statistics whose frequency is set but not due at that step.
     *        Collective.
     *
     * C0PSDUMPFREQ applies to its phase-space dump as to those of writeStep(), evaluated at the
     * last step, one below the global step of @p bunch, which the tracker has already advanced.
     */
    void writeLastStep(
            PartBunch_t& bunch, const std::function<ReferenceFields()>& referenceFields,
            int reportedBinCount);

    /**
     * @brief With HDF5 output, write the phase space of every non-empty container, external
     *        fields 0, if the global step of @p bunch is from 0 up to SCFIELDDUMPSTEPS
     *        (DataSinkOptions::scFieldDumpSteps). Collective.
     *
     * The integrator calls it once the self field of a step is set, after the solve and the
     * witness gather (NumericalIntegrator::dumpSelfFields()) and before external fields are added,
     * so that with EBDUMP the records hold the self field at the particles, witnesses included.
     * Container 0 is written whatever C0PSDUMPFREQ says. Each record is a step of the phase-space
     * files.
     */
    void writeSelfFieldDump(PartBunch_t& bunch);

    /**
     * @brief Write H5 phase-space data with per-container external fields.
     * @param beam Borrowed particle bunch; DataSink does not own or retain it.
     * @param referenceFields External field at the reference particle of each container.
     * @param moments One snapshot per container holding H5PartWrapperForPT::requiredMoments;
     *        empty containers are skipped.
     * @param everyContainer Write container 0 whatever C0PSDUMPFREQ says (writeSelfFieldDump()).
     * @param step Global step s of the C0PSDUMPFREQ rule; empty: the global step of @p beam.
     *        The records are labelled with the global step of @p beam either way.
     *
     * In the step dumps C0PSDUMPFREQ (DataSinkOptions::c0PsDumpFreq) decides whether a call
     * writes container 0: -1 at the steps of the other containers (every call), 0 never,
     * f > 0 when (s % f) + 1 == f.
     */
    void dumpH5(
            PartBunch_t& beam, const ReferenceFields& referenceFields,
            std::span<const opalx::moments::BeamMoments> moments, bool everyContainer = false,
            std::optional<long long> step = std::nullopt) const;

    /**
     * @brief Write SDDS statistics with per-container external fields.
     * @param beam Borrowed particle bunch; DataSink does not own or retain it.
     * @param referenceFields As for dumpH5().
     * @param moments One snapshot per container holding StatWriter::requiredMoments; not read
     *        for empty containers.
     */
    void dumpSDDS(
            PartBunch_t& beam, const ReferenceFields& referenceFields,
            std::span<const opalx::moments::BeamMoments> moments, int reportedBinCount) const;

    /**
     * @brief Append a binning configuration snapshot to a JSON file.
     *
     * @param step       Global tracking step index.
     * @param time       Absolute simulation time (in seconds).
     * @param preMerge   true for pre-merge histogram, false for post-merge.
     * @param binCounts  Per-bin particle counts.
     * @param binWidths  Per-bin bin widths (same length as @p binCounts).
     * @param xMin       Lower bound of the histogram coordinate.
     * @param fileName   Target JSON file name (typically from BinningCmd::getDumpBinsFileName()).
     */
    void dumpBinConfig(
            long long step, double time, bool preMerge, const std::vector<std::size_t>& binCounts,
            const std::vector<double>& binWidths, double xMin, const std::string& fileName);

    /**
     * @brief Interpolate and dump potential values on a 2D z-plane.
     *
     * The interpolation and plane extraction are performed on device by
     * DirichletPlaneWriter; only the 2D plane is copied to host for output.
     *
     * @tparam FieldType IPPL scalar field type.
     * @param step      Global tracking step index.
     * @param time      Absolute simulation time (seconds).
     * @param zPlane    Physical z location of the sampled plane (meters).
     * @param field     Scalar field to sample (`rho`/`phi` depending on solver).
     * @param solveTag  Label for the solver pass (e.g. `legacy`, `binned`).
     *
     * @return Plane diagnostics (mean/variance/sample count).
     */
    template <typename FieldType>
    DirichletPlaneWriter::PlaneDiagnostics dumpDirichletPlane(
            long long step, double time, double zPlane, const FieldType& field,
            const std::string& solveTag);

    /**
     * @brief Whether writeChargeDensity() would write a snapshot labelled @p label of step
     *        @p step; a solver asks before it keeps a copy of the charge density.
     *
     * True with HDF5 output or ASCIIDUMP on a run of one MPI rank. On more ranks the first call
     * that would otherwise be true warns once per run that the snapshot is not written. The
     * answer is the same on every rank.
     */
    bool takesChargeDensity(const std::string& label, long long step);

    /**
     * @brief Write the charge density @p rho of a space-charge solve with @p snapshot, if
     *        takesChargeDensity() is true for it. Collective.
     *
     * @p rho is written as the solver normalized it (field_stage
     * "normalized_primary_rho_before_solve"): the deposit of the source before the Poisson solve,
     * not physical C/m^3. With ASCIIDUMP it goes to the text file
     * data/<basename>-RHO_scalar-collwin_vis-<step>.dat; with HDF5 output and without ASCIIDUMP
     * it becomes one step of data/<basename>-RHO_scalar-collwin_vis.h5
     * (H5BeamBeamDiagnosticsWriter). With neither nothing is written.
     */
    void writeChargeDensity(const ChargeDensitySnapshot& snapshot, const Field_t<3>& rho);

private:
    DataSink(const DataSink& ds)         = delete;
    DataSink& operator=(const DataSink&) = delete;

    /**
     * @brief Per non-empty container the moments holding what requiredMoments() lists for
     *        @p due, reusing entries of @p computed that hold it; empty values otherwise.
     *        Collective.
     */
    std::vector<opalx::moments::BeamMoments> momentsOfContainers(
            const PartBunch_t& bunch, const StepOutputs& due,
            std::span<const opalx::moments::BeamMoments> computed) const;

    /// The statistics and phase-space dumps that are @p due at global step @p step, with the
    /// moments of every container.
    void writeDumps(
            PartBunch_t& bunch, const StepOutputs& due,
            std::span<const opalx::moments::BeamMoments> moments,
            const std::function<ReferenceFields()>& referenceFields, int reportedBinCount,
            long long step);

    DataSinkOptions options_m;
    std::string outputBasename_m;

    std::vector<h5Writer_t> h5Writers_m;
    std::vector<statWriter_t> statWriters_m;

    // Writer for binning configuration JSON output (rank 0 only).
    std::unique_ptr<BinConfigWriter> binConfigWriter_m;

    // Writer for dirichlet-plane diagnostics (rank 0 only).
    std::unique_ptr<DirichletPlaneWriter> dirichletPlaneWriter_m;

    /// Set once takesChargeDensity() has warned that snapshots are written on one MPI rank only.
    bool warnedChargeDensityRanks_m = false;

    /// Timer to track statistics write time.
    IpplTimings::TimerRef StatMarkerTimer_m;
};

template <typename FieldType>
DirichletPlaneWriter::PlaneDiagnostics DataSink::dumpDirichletPlane(
        long long step, double time, double zPlane, const FieldType& field,
        const std::string& solveTag) {
    if (ippl::Comm->rank() != 0) {
        return DirichletPlaneWriter::PlaneDiagnostics{};
    }

    Inform m("DataSink::dumpDirichletPlane");

    if (!dirichletPlaneWriter_m) {
        m << level4 << "Creating DirichletPlaneWriter in directory \"data/dirichletplanedumps\"."
          << endl;
        dirichletPlaneWriter_m = std::make_unique<DirichletPlaneWriter>("data/dirichletplanedumps");
    }

    return dirichletPlaneWriter_m->dumpInterpolatedPlane(step, time, zPlane, field, solveTag);
}

#endif  // DataSink_H_
