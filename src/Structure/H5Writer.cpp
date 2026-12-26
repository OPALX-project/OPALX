//
// Class H5Writer
//   Interface for H5 writers.
//
// Copyright (c) 2019-2020, Matthias Frey, Paul Scherrer Institut, Villigen PSI, Switzerland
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
#include "H5Writer.h"

#include "AbstractObjects/OpalData.h"
#include "BuildInfo.h"
#include "Physics/Physics.h"
#include "Stream/IO/IOReader.h"
#include "Stream/IO/IOWriter.h"
#include "Structure/H5PartWrapper.h"
#include "Utilities/OpalException.h"
#include "Utilities/Options.h"
#include "Utilities/Util.h"

#include <filesystem>
#include <sstream>

namespace {
    namespace fs          = std::filesystem;
    using PhaseAttributes = ippl::H5hutAttributes;
    MPI_Comm comm() { return ippl::Comm->getCommunicator(); }

    PhaseAttributes fileHeader() {
        PhaseAttributes attributes;
        std::stringstream OPAL_version;
        OPAL_version << buildinfo::project_name << " " << buildinfo::project_version
                     << " # git rev. " << Util::getGitRevision();
        attributes["OPAL_version"] = OPAL_version.str();

        attributes["idUnit"] = "1";
        if (Options::rankDump) {
            attributes["rankUnit"] = "1";
        }
        attributes["xUnit"] = "m";
        attributes["yUnit"] = "m";
        attributes["zUnit"] = "m";

        attributes["pxUnit"] = "#beta#gamma";
        attributes["pyUnit"] = "#beta#gamma";
        attributes["pzUnit"] = "#beta#gamma";

        attributes["ptypeUnit"]   = "1";
        attributes["poriginUnit"] = "1";
        attributes["qUnit"]       = "C";

        if (Options::ebDump) {
            attributes["ExUnit"] = "V/m";
            attributes["EyUnit"] = "V/m";
            attributes["EzUnit"] = "V/m";

            attributes["BxUnit"] = "T";
            attributes["ByUnit"] = "T";
            attributes["BzUnit"] = "T";
        }

        if (Options::rhoDump) {
            attributes["rhoUnit"] = "C/m^3";
        }

        attributes["TaitBryantAnglesUnit"] = "rad";

        attributes["SPOSUnit"]             = "m";
        attributes["TIMEUnit"]             = "s";
        attributes["#gammaUnit"]           = "1";
        attributes["ENERGYUnit"]           = "MeV";
        attributes["#varepsilonUnit"]      = "m rad";
        attributes["#varepsilon-geomUnit"] = "m rad";

        attributes["#sigmaUnit"]   = "1";
        attributes["RMSXUnit"]     = "m";
        attributes["centroidUnit"] = "m";
        attributes["RMSPUnit"]     = "#beta#gamma";
        attributes["MEANPUnit"]    = "#beta#gamma";

        attributes["minXUnit"] = "m";
        attributes["maxXUnit"] = "m";
        attributes["minPUnit"] = "#beta#gamma";
        attributes["maxPUnit"] = "#beta#gamma";

        attributes["dEUnit"] = "MeV";

        attributes["MASSUnit"]   = "GeV";
        attributes["CHARGEUnit"] = "C";

        attributes["E-refUnit"] = "MV/m";
        attributes["B-refUnit"] = "T";

        attributes["StepUnit"]            = "1";
        attributes["LocalTrackStepUnit"]  = "1";
        attributes["GlobalTrackStepUnit"] = "1";
        attributes["NumBunchUnit"]        = "1";
        attributes["NumPartUnit"]         = "1";

        attributes["RefPartRUnit"]      = "m";
        attributes["RefPartPUnit"]      = "#beta#gamma";
        attributes["SteptoLastInjUnit"] = "1";

        attributes["dump frequencyUnit"] = "1";
        attributes["dPhiGlobalUnit"]     = "rad";

        attributes["dump frequency"] = std::int64_t(Options::psDumpFreq);
        attributes["dPhiGlobal"]     = OpalData::getInstance()->getGlobalPhaseShift();
        return attributes;
    }

    std::vector<double> xyz(const Vector_t<double, 3>& value) {
        return {value[0], value[1], value[2]};
    }

    PhaseAttributes stepHeader(
            const ParticleContainer_t& pc, const opalx::moments::BeamMoments& moments,
            const Vector_t<double, 3>* fields, std::int64_t step, std::int64_t globalStep,
            double time) {
        const auto xsigma     = moments.rmsR();
        const auto geomvareps = moments.geometricEmittance();
        // The existing totals use the first local particle times the global count.
        // An empty rank has no representative in attribute mode. Use the first
        // populated rank consistently for the shared HDF5 attributes.
        double totals[] = {pc.getTotalMass(), pc.getTotalCharge()};
        if (pc.chargeAttribute()) {
            int owner = pc.getLocalNum() ? ippl::Comm->rank() : ippl::Comm->size();
            MPI_Allreduce(MPI_IN_PLACE, &owner, 1, MPI_INT, MPI_MIN, comm());
            MPI_Bcast(totals, 2, MPI_DOUBLE, owner, comm());
        }
        const double I_0 =
                4.0 * Physics::pi * Physics::epsilon_0 * Physics::c * totals[0] / totals[1];
        const double sigma = ((xsigma[0] * xsigma[0]) + (xsigma[1] * xsigma[1]))
                             / (2.0 * moments.meanGammaZ() * I_0
                                * (geomvareps[0] * geomvareps[0] + geomvareps[1] * geomvareps[1]));
        // Preserve the legacy zero placeholders and the original Cartesian order.
        const std::vector<double> zero(3, 0.);
        return {{"OPAL_flavour", "opal-t"},
                {"SPOS", pc.get_sPos()},
                {"RefPartR", xyz(pc.getRefPartR())},
                {"centroid", xyz(moments.meanR())},
                {"RMSX", xyz(xsigma)},
                {"RefPartP", xyz(pc.getRefPartP())},
                {"MEANP", xyz(moments.meanP())},
                {"RMSP", xyz(moments.rmsP())},
                {"TaitBryantAngles", zero},
                {"#varepsilon", xyz(moments.normalizedEmittance())},
                {"#varepsilon-geom", xyz(geomvareps)},
                {"minX", xyz(moments.minR())},
                {"maxX", xyz(moments.maxR())},
                {"minP", zero},
                {"maxP", zero},
                {"Step", step},
                {"GlobalTrackStep", globalStep},
                {"#sigma", sigma},
                {"TIME", time},
                {"ENERGY", moments.meanKineticEnergy()},
                {"dE", moments.stdKineticEnergy()},
                {"MASS", totals[0]},
                {"CHARGE", totals[1]},
                {"NumBunch", std::int64_t{1}},
                {"SteptoLastInj", std::int64_t{0}},
                {"B-ref", xyz(fields[0])},
                {"E-ref", xyz(fields[1])}};
    }

    double scalar(const PhaseAttributes& attributes, const std::string& name) {
        const auto it = attributes.find(name);
        if (it == attributes.end() || !std::holds_alternative<double>(it->second))
            throw OpalException("H5Writer", "Missing or invalid step attribute " + name);
        return std::get<double>(it->second);
    }
}  // namespace

struct H5Writer::Impl {
    fs::path path;
    std::unique_ptr<ippl::IOWriter> writer;
    const ParticleContainer_t* bound = nullptr;
    std::uint64_t step               = 0;
    double charge                    = 0.;
    short species                    = 0;
    PhaseAttributes updates;

    void open(const fs::path& target, const ParticleContainer_t& pc, bool append) {
        ippl::IOOptions options;
        options.backend   = ippl::IOBackend::H5hut;
        options.directory = target.has_parent_path() ? target.parent_path() : fs::path(".");
        auto& file        = options.h5hut.particleFile.emplace();
        file.filename     = target.filename();
        file.append       = append;
        if (!append) file.attributes = fileHeader();
        file.datasets = {{"P", {"px", "py", "pz"}}, {"q", {"q"}}, {"bin", {"bin"}}, {"sp", {"sp"}}};
        if (pc.hasSpin()) file.datasets["Pol"] = {"polx", "poly", "polz"};
        if (Options::ebDump) {
            file.datasets["E"] = {"Ex", "Ey", "Ez"};
            file.datasets["B"] = {"Bx", "By", "Bz"};
        }

        writer          = std::make_unique<ippl::IOWriter>(options, comm());
        auto& output    = writer->addParticles("beam", pc, {1.0});
        const auto unit = ippl::Units::dimensionless();
        const ippl::Units coulomb{1., {0, 0, 1, 1, 0, 0, 0}};
        std::vector<std::string> selected{"P", "Bin", "sp"};
        output.bind(pc.P, unit);
        output.bindAs<std::int32_t>("bin", pc.Bin, {unit, {}});
        species = pc.Sp;
        output.bindConstant("sp", std::int32_t(species), unit);
        if (auto* q = pc.chargeAttribute()) {
            output.bind("q", *q, coulomb);
            selected.push_back(q->get_name());
        } else {
            charge = pc.getChargePerParticle();
            output.bindConstant("q", charge, coulomb);
            selected.push_back("q");
        }
        if (pc.hasSpin()) {
            output.bind(pc.Pol, unit);
            selected.push_back("Pol");
        }
        if (Options::ebDump) {
            output.bind(pc.E, ippl::Units::electricField(1.0));
            output.bind(pc.B, ippl::Units{1., {0, 1, -2, -1, 0, 0, 0}});
            selected.insert(selected.end(), {"E", "B"});
        }
        writer->setParticleAttributeSelection(
                "beam",
                ippl::ParticleAttributeSelection::minimal(selected).withParticleIds().withRankIds(
                        Options::rankDump));
        writer->open();
        bound = &pc;
    }

    void resume() {
        ippl::IOReader reader(path, comm());
        reader.open();
        step = reader.info().iterations.size();
        reader.close();
    }
};

H5Writer::H5Writer(const std::string& path, ParticleContainer_t& pc, bool append)
    : impl_m(std::make_unique<Impl>()) {
    impl_m->path = path;
    int exists   = 0;
    if (!ippl::Comm->rank()) {
        std::error_code ec;
        const auto status = fs::symlink_status(path, ec);
        exists            = fs::is_regular_file(status) ? 1
                                                        : (status.type() == fs::file_type::not_found ? 0 : -1);
    }
    MPI_Bcast(&exists, 1, MPI_INT, 0, comm());
    if (exists < 0) throw OpalException("H5Writer", "Invalid output path " + path);
    if (append && exists) {
        impl_m->resume();
        OpalData::getInstance()->setRestartStep(static_cast<int>(impl_m->step) - 1);
    } else if (exists) {
        // IPPL refuses to truncate. Publish a fresh header only after creation succeeds.
        const auto temporary = path + ".new";
        impl_m->open(temporary, pc, false);
        close();
        int failed = 0;
        if (!ippl::Comm->rank()) {
            std::error_code ec;
            fs::rename(temporary, path, ec);
            failed = ec.value();
        }
        MPI_Bcast(&failed, 1, MPI_INT, 0, comm());
        if (failed) throw OpalException("H5Writer", "Cannot replace output " + path);
    } else {
        impl_m->open(path, pc, false);
    }
}

// Compatibility entry point for clients that still supply an open wrapper.
H5Writer::H5Writer(H5PartWrapper* wrapper, bool) : impl_m(std::make_unique<Impl>()) {
    changeH5Wrapper(wrapper);
}

H5Writer::~H5Writer() = default;
void H5Writer::close() {
    if (impl_m->writer) impl_m->writer->close();
    impl_m->writer.reset();
}

void H5Writer::changeH5Wrapper(H5PartWrapper* wrapper) {
    close();
    if (!wrapper->startedFromExistingFile()) wrapper->writeHeader();
    wrapper->close();
    impl_m->path = wrapper->fileName();
    impl_m->resume();
}

double H5Writer::getLastPosition() {
    if (!impl_m->step) return 0.;
    ippl::IOReader reader(impl_m->path, comm());
    reader.open();
    return scalar(reader.stepAttributes(impl_m->step - 1), "SPOS");
}

void H5Writer::rewindToTime(double checkpointTime, double timeStep) {
    close();
    ippl::IOReader reader(impl_m->path, comm());
    reader.open();
    std::uint64_t keep = 0;
    for (auto step : reader.info().iterations) {
        const auto time    = scalar(reader.stepAttributes(step), "TIME");
        const double scale = std::max(
                {std::abs(time), std::abs(checkpointTime), std::numeric_limits<double>::min()});
        const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * scale;
        if (timeStep >= 0.0 ? time > checkpointTime + tolerance : time < checkpointTime - tolerance)
            break;
        ++keep;
    }
    reader.rewind(keep);
    reader.close();
    impl_m->step = keep;
}

void H5Writer::storeCavityInformation() {
    auto* opal = OpalData::getInstance();
    if (!opal->getNumberOfMaxPhases()) return;
    auto& attrs                 = impl_m->updates;
    attrs["nAutoPhaseCavities"] = std::int64_t(opal->getNumberOfMaxPhases());
    unsigned index              = 0;
    for (auto it = opal->getFirstMaxPhases(); it != opal->getLastMaxPhases(); ++it) {
        const auto prefix        = "Cav-" + std::to_string(++index);
        attrs[prefix + "-name"]  = it->first;
        attrs[prefix + "-value"] = it->second;
    }
}

void H5Writer::writePhaseSpace(
        PartBunch_t& beam, const opalx::moments::BeamMoments& moments, Vector_t<double, 3> fields[],
        size_t index) {
    auto pc = beam.getParticleContainer(index);
    // Constants are captured by value. Refresh bindings collectively if the
    // distribution or checkpoint changed them after container construction.
    int rebind = !impl_m->writer || impl_m->bound != pc.get() || pc->Sp != impl_m->species
                 || (!pc->chargeAttribute() && pc->getChargePerParticle() != impl_m->charge);
    MPI_Allreduce(MPI_IN_PLACE, &rebind, 1, MPI_INT, MPI_MAX, comm());
    if (rebind) {
        close();
        impl_m->open(impl_m->path, *pc, true);
    }
    auto attrs =
            stepHeader(*pc, moments, fields, impl_m->step, beam.getGlobalTrackStep(), beam.getT());
    impl_m->writer->write(
            {impl_m->step, beam.getT(), std::abs(beam.getdT())}, std::move(attrs), impl_m->updates);
    impl_m->updates.clear();
    ++impl_m->step;
}
