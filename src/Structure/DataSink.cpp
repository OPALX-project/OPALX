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
#include "Structure/DataSink.h"

#include "Structure/H5BeamBeamDiagnosticsWriter.h"
#include "Structure/H5PartWrapper.h"
#include "Structure/H5PartWrapperForPT.h"
#include "Utilities/OpalException.h"
#include "Utilities/Timer.h"
#include "Utilities/Util.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

extern Inform* gmsg;

namespace {
    /// Whether an output with frequency @p freq (0: never) is due at global step @p step: the
    /// last step of every cycle of @p freq steps.
    bool outputDue(int freq, long long step) { return freq > 0 && (step % freq) + 1 == freq; }

    /// File and dataset tag of charge-density snapshots.
    constexpr char chargeDensityTag[]   = "collwin_vis";
    constexpr char chargeDensityStage[] = "normalized_primary_rho_before_solve";
}  // namespace

std::string DataSink::diagnosticStemForContainer(
        const std::string& inputBasename, size_t numContainers, size_t index) {
    if (numContainers <= 1) {
        return inputBasename;
    }
    return inputBasename + "_c" + std::to_string(index);
}

DataSink::DataSink(
        const DataSinkOptions& options, const std::vector<H5PartWrapper*>& h5wrappers,
        size_t numParticleContainers, const std::string& outputBasename,
        const std::string& inputFileName, bool appendStatistics)
    : options_m(options),
      outputBasename_m(outputBasename),
      StatMarkerTimer_m(IpplTimings::getTimer("Write Stat")) {
    for (size_t i = 0; i < numParticleContainers; ++i) {
        const std::string stem =
                diagnosticStemForContainer(outputBasename, numParticleContainers, i);
        statWriters_m.push_back(
                std::make_unique<StatWriter>(stem + ".stat", inputFileName, appendStatistics));
    }

    if (options_m.enableHDF5) {
        if (h5wrappers.size() != numParticleContainers) {
            throw OpalException(
                    "DataSink::DataSink",
                    "HDF5 enabled: expected " + std::to_string(numParticleContainers)
                            + " H5PartWrapper(s), got " + std::to_string(h5wrappers.size()) + ".");
        }
        for (H5PartWrapper* w : h5wrappers) {
            h5Writers_m.push_back(std::make_unique<H5Writer>(w));
        }
    } else if (!h5wrappers.empty()) {
        throw OpalException("DataSink::DataSink", "H5 wrappers passed while HDF5 is disabled.");
    }
}

DataSink::StepOutputs DataSink::outputsDue(long long step) const {
    StepOutputs due;
    due.phaseSpace = outputDue(options_m.psDumpFreq, step);
    due.statistics = outputDue(options_m.statDumpFreq, step);
    due.stepLine   = options_m.stepInfoFreq > 0 && step % options_m.stepInfoFreq == 0;
    due.rankLoad   = outputDue(options_m.printRankDistrFreq, step);
    return due;
}

opalx::moments::Request DataSink::requiredMoments(const StepOutputs& due, bool hasSpin) const {
    opalx::moments::Request request;
    if (due.stepLine) {
        request |= opalx::moments::Moment::MeanMomentum;
    }
    if (due.statistics) {
        request |= StatWriter::requiredMoments(hasSpin);
    }
    if (due.phaseSpace && options_m.enableHDF5) {
        request |= H5PartWrapperForPT::requiredMoments;
    }
    return request;
}

std::vector<opalx::moments::BeamMoments> DataSink::momentsOfContainers(
        const PartBunch_t& bunch, const StepOutputs& due,
        std::span<const opalx::moments::BeamMoments> computed) const {
    const auto& containers = bunch.getParticleContainers();
    std::vector<opalx::moments::BeamMoments> moments(containers.size());
    for (size_t i = 0; i < containers.size(); ++i) {
        if (!containers[i] || containers[i]->getTotalNum() == 0) {
            continue;
        }
        const opalx::moments::Request request = requiredMoments(due, containers[i]->hasSpin());
        if (request.empty()) {
            continue;
        }
        const bool reuse = i < computed.size() && computed[i].available().contains(request);
        moments[i]       = reuse ? computed[i] : opalx::moments::compute(*containers[i], request);
    }
    return moments;
}

void DataSink::writeStep(
        PartBunch_t& bunch, const StepOutputs& due,
        std::span<const opalx::moments::BeamMoments> computed,
        const std::function<ReferenceFields()>& referenceFields, int reportedBinCount) {
    OPALTimer::Timer timer;
    const size_t totalAll      = bunch.getTotalNumAllContainers();
    const long long globalStep = bunch.getGlobalTrackStep();

    if (totalAll == 0 && due.stepLine) {
        *gmsg << level1 << "* " << timer.time() << " "
              << "Step " << std::setw(6) << globalStep << "; "
              << "   -- no emission yet --     "
              << "t= " << Util::getTimeString(bunch.getT()) << endl;
    }

    // One request per container covers the step line and every dump due now.
    const auto moments = momentsOfContainers(bunch, due, computed);

    bool anyNonEmpty       = false;
    const auto& containers = bunch.getParticleContainers();
    for (size_t ci = 0; ci < containers.size(); ++ci) {
        const auto& pc = containers[ci];
        if (!pc || pc->getTotalNum() == 0) {
            continue;
        }
        const double sPos = pc->get_sPos();
        if (std::isnan(sPos) || std::isinf(sPos)) {
            throw OpalException(
                    "DataSink::writeStep",
                    "invalid path length s for particle container " + std::to_string(ci));
        }
        if (due.stepLine) {
            *gmsg << level1 << "* " << timer.time() << " "
                  << "Step " << std::setw(6) << globalStep << " "
                  << "container[" << ci << "] ";
            *gmsg << "at " << Util::getLengthString(sPos) << ", ";
            *gmsg << "t= " << Util::getTimeString(bunch.getT()) << ", "
                  << "E=" << Util::getEnergyString(moments[ci].meanKineticEnergy()) << endl;
        }
        anyNonEmpty = true;
    }

    if (anyNonEmpty || due.statistics) {
        writeDumps(bunch, due, moments, referenceFields, reportedBinCount, globalStep);
    }

    if (due.rankLoad) {
        for (size_t i = 0; i < containers.size(); ++i) {
            const auto& pc = containers[i];
            if (!pc || !bunch.isPcActive(i)) {
                continue;
            }
            pc->printRankLoadInfo("container[" + std::to_string(i) + "]");
        }
    }
}

void DataSink::writeLastStep(
        PartBunch_t& bunch, const std::function<ReferenceFields()>& referenceFields,
        int reportedBinCount) {
    // The step loop wrote the last step already if a dump was due there.
    const long long lastStep = bunch.getGlobalTrackStep() - 1;
    StepOutputs due;
    due.phaseSpace = options_m.psDumpFreq > 0 && !outputDue(options_m.psDumpFreq, lastStep);
    due.statistics = options_m.statDumpFreq > 0 && !outputDue(options_m.statDumpFreq, lastStep);

    writeDumps(
            bunch, due, momentsOfContainers(bunch, due, {}), referenceFields, reportedBinCount,
            lastStep);

    if (due.phaseSpace) {
        *gmsg << level2 << "* Dump phase space of last step" << endl;
    }
}

void DataSink::writeDumps(
        PartBunch_t& bunch, const StepOutputs& due,
        std::span<const opalx::moments::BeamMoments> moments,
        const std::function<ReferenceFields()>& referenceFields, int reportedBinCount,
        long long step) {
    if (!due.phaseSpace && !due.statistics) {
        return;
    }
    const ReferenceFields fields = referenceFields();

    if (due.statistics) {
        dumpSDDS(bunch, fields, moments, reportedBinCount);
        *gmsg << level3 << "* Wrote beam statistics." << endl;
    }

    if (due.phaseSpace && bunch.getTotalNumAllContainers() > 0) {
        dumpH5(bunch, fields, moments, /*everyContainer=*/false, step);
        *gmsg << level3 << "* Wrote beam phase space." << endl;
    }
}

void DataSink::writeSelfFieldDump(PartBunch_t& bunch) {
    const long long step = bunch.getGlobalTrackStep();
    if (!options_m.enableHDF5 || step < 0 || step > options_m.scFieldDumpSteps) {
        return;
    }
    StepOutputs due;
    due.phaseSpace = true;
    dumpH5(bunch, ReferenceFields(bunch.getNumParticleContainers()),
           momentsOfContainers(bunch, due, {}), true);
}

void DataSink::dumpH5(
        PartBunch_t& beam, const ReferenceFields& referenceFields,
        std::span<const opalx::moments::BeamMoments> moments, bool everyContainer,
        std::optional<long long> step) const {
    if (!options_m.enableHDF5) {
        return;
    }

    const size_t n = beam.getNumParticleContainers();
    if (referenceFields.size() < n || moments.size() < n) {
        throw OpalException(
                "DataSink::dumpH5", "referenceFields size ("
                                            + std::to_string(referenceFields.size())
                                            + ") < num containers (" + std::to_string(n) + ").");
    }

    const long long ruleStep = step.value_or(beam.getGlobalTrackStep());
    for (size_t i = 0; i < n; ++i) {
        if (i >= h5Writers_m.size()) {
            break;
        }
        auto pc = beam.getParticleContainer(i);
        if (!pc || pc->getTotalNum() == 0) {
            continue;
        }
        const int c0Freq = options_m.c0PsDumpFreq;
        if (i == 0 && !everyContainer && c0Freq >= 0 && !outputDue(c0Freq, ruleStep)) {
            continue;
        }
        h5Writers_m[i]->writePhaseSpace(beam, moments[i], referenceFields[i], i);
    }
}

void DataSink::dumpSDDS(
        PartBunch_t& beam, const ReferenceFields& referenceFields,
        std::span<const opalx::moments::BeamMoments> moments, int reportedBinCount) const {
    const size_t n = beam.getNumParticleContainers();
    if (referenceFields.size() < n || moments.size() < n) {
        throw OpalException(
                "DataSink::dumpSDDS", "referenceFields size ("
                                              + std::to_string(referenceFields.size())
                                              + ") < num containers (" + std::to_string(n) + ").");
    }

    IpplTimings::startTimer(StatMarkerTimer_m);

    for (size_t i = 0; i < n; ++i) {
        if (i >= statWriters_m.size()) {
            break;
        }
        auto pc = beam.getParticleContainer(i);
        if (!pc) {
            continue;
        }

        // Particles outside BEAMHALOBOUNDARY are not counted; partsOutside keeps the file layout.
        statWriters_m[i]->write(beam, moments[i], referenceFields[i], reportedBinCount, 0, i);
    }

    IpplTimings::stopTimer(StatMarkerTimer_m);
}

void DataSink::dumpBinConfig(
        long long step, double time, bool preMerge, const std::vector<std::size_t>& binCounts,
        const std::vector<double>& binWidths, double xMin, const std::string& fileName) {
    if (ippl::Comm->rank() != 0) {
        return;
    }

    Inform m("DataSink::dumpBinConfig");

    if (binCounts.size() != binWidths.size()) {
        m << level4 << "Invalid bin configuration: binCounts.size() = " << binCounts.size()
          << ", binWidths.size() = " << binWidths.size() << endl;
        throw OpalException(
                "DataSink::dumpBinConfig", "binCounts and binWidths must have the same length.");
    }

    if (!binConfigWriter_m) {
        m << level4 << "Creating BinConfigWriter for JSON binning output file \"" << fileName
          << "\"." << endl;
        binConfigWriter_m = std::make_unique<BinConfigWriter>(fileName);
    }

    m << level5 << "Dumping bin configuration snapshot: step=" << step << ", time=" << time
      << ", preMerge=" << (preMerge ? 1 : 0) << ", nBins=" << binCounts.size() << ", xMin=" << xMin
      << endl;

    binConfigWriter_m->writeEntry(step, time, preMerge, binCounts, binWidths, xMin);
}

bool DataSink::takesChargeDensity(const std::string& label, long long step) {
    if (!options_m.enableHDF5 && !options_m.asciiDump) {
        return false;
    }
    if (ippl::Comm->size() == 1) {
        return true;
    }
    if (!warnedChargeDensityRanks_m) {
        warnedChargeDensityRanks_m = true;
        Inform m("DataSink::takesChargeDensity");
        m << level1 << "Charge-density snapshots are written on one MPI rank only; the snapshot \""
          << label << "\" of step " << step
          << " is not written. Further occurrences are not reported." << endl;
    }
    return false;
}

void DataSink::writeChargeDensity(const ChargeDensitySnapshot& snapshot, const Field_t<3>& rho) {
    if (!takesChargeDensity(snapshot.label, snapshot.step)) {
        return;
    }

    Inform m("DataSink::writeChargeDensity");
    std::string fileName;
    if (!options_m.asciiDump) {
        H5BeamBeamDiagnosticsWriter::StepMetadata meta;
        meta.globalStep      = snapshot.step;
        meta.time            = snapshot.time;
        meta.pathLengthS     = snapshot.pathLength;
        meta.coordinateFrame = snapshot.frame;
        meta.snapshotKind    = snapshot.label;
        for (unsigned d = 0; d < 3; ++d) {
            meta.shape[d]   = static_cast<h5_int64_t>(snapshot.shape[d]);
            meta.origin[d]  = snapshot.origin[d];
            meta.spacing[d] = snapshot.spacing[d];
        }
        meta.interactionPointLocalZ = snapshot.mirrorPlaneZ;
        meta.particleTotalNum       = snapshot.particleCount;
        meta.particleTotalCharge    = snapshot.particleCharge;
        meta.fieldStage             = chargeDensityStage;
        fileName                    = H5BeamBeamDiagnosticsWriter::makeOutputFileName(
                outputBasename_m, "RHO", "scalar", chargeDensityTag);
        H5BeamBeamDiagnosticsWriter::writeScalarQuantity(fileName, chargeDensityTag, meta, rho);
    } else {
        std::ostringstream name;
        name << outputBasename_m << "-RHO_scalar-" << chargeDensityTag << '-' << std::setfill('0')
             << std::setw(6) << snapshot.step << ".dat";
        const std::filesystem::path path = std::filesystem::path("data") / name.str();
        fileName                         = path.string();
        std::filesystem::create_directories(path.parent_path());
        std::ofstream output(path);
        if (!output) {
            throw OpalException(
                    "DataSink::writeChargeDensity",
                    "Cannot open the charge-density snapshot " + fileName + ".");
        }

        // One rank owns the whole mesh.
        const auto host  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rho.getView());
        const auto owned = rho.getLayout().getLocalNDIndex();
        const int halo   = rho.getNghost();
        const auto& origin  = snapshot.origin;
        const auto& spacing = snapshot.spacing;
        output << std::setprecision(17) << "# RHO scalar data on grid\n"
               << "# origin= " << origin << " h= " << spacing << " nghosts=" << halo << '\n';
        std::ostringstream headers;
        headers << std::setprecision(12) << "# coordinate_frame=" << snapshot.frame << '\n'
                << "# global_step=" << snapshot.step << '\n'
                << "# time=" << snapshot.time << '\n'
                << "# path_length_s=" << snapshot.pathLength << '\n'
                << "# snapshot_kind=" << snapshot.label << '\n'
                << "# mesh_origin=" << origin << '\n'
                << "# mesh_spacing=" << spacing << '\n'
                << "# field_domain_rmin=" << snapshot.lower << '\n'
                << "# field_domain_rmax=" << snapshot.upper << '\n'
                << "# particle_total_num=" << snapshot.particleCount << '\n'
                << "# particle_total_charge=" << snapshot.particleCharge << '\n';
        if (snapshot.mirrorPlaneZ.has_value()) {
            headers << "# interaction_point_local_z=" << *snapshot.mirrorPlaneZ << '\n';
        }
        output << headers.str() << "# field_stage=" << chargeDensityStage << '\n'
               << "# i j k x[m] y[m] z[m] normalized_rho\n";
        const int nx = static_cast<int>(owned[0].length());
        const int ny = static_cast<int>(owned[1].length());
        const int nz = static_cast<int>(owned[2].length());
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
                for (int k = 0; k < nz; ++k) {
                    output << i << ' ' << j << ' ' << k << ' '
                           << origin[0] + (owned[0].first() + i) * spacing[0] << ' '
                           << origin[1] + (owned[1].first() + j) * spacing[1] << ' '
                           << origin[2] + (owned[2].first() + k) * spacing[2] << ' '
                           << host(i + halo, j + halo, k + halo) << '\n';
                }
            }
        }
        if (!output) {
            throw OpalException(
                    "DataSink::writeChargeDensity",
                    "Cannot write the charge-density snapshot " + fileName + ".");
        }
    }
    m << level2 << "Wrote the charge-density snapshot \"" << snapshot.label << "\" of step "
      << snapshot.step << " to " << fileName << "." << endl;
}
