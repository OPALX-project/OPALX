/**
 * @file CheckpointFile.cpp
 * @brief Atomic, MPI-rank-count-independent OPALX checkpoint I/O.
 */

#include "Structure/CheckpointFile.h"

#include <mpi.h>

#include "Stream/IO/IOReader.h"
#include "Stream/IO/IOWriter.h"

#include "AbstractObjects/OpalData.h"
#include "Algorithms/CoordinateSystemTrafo.h"
#include "Algorithms/Quaternion.hpp"
#include "PartBunch/PartBunch.h"
#include "Utilities/OpalException.h"

#include "Utility/IpplInfo.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <string>
#include <system_error>
#include <vector>

namespace {
    constexpr std::int64_t checkpointFormatVersion = 1;

    using CheckpointAttributes = ippl::H5hutAttributes;
    using Vec                  = Vector_t<double, 3>;

    template <typename T>
    T attribute(const CheckpointAttributes& attrs, const std::string& name) {
        const auto it = attrs.find(name);
        if (it == attrs.end() || !std::holds_alternative<T>(it->second))
            throw OpalException("CheckpointFile", "Missing or invalid attribute " + name);
        return std::get<T>(it->second);
    }

    std::vector<double> components(const Vec& v) { return {v[0], v[1], v[2]}; }

    template <unsigned N>
    std::vector<double> components(const CheckpointAttributes& attrs, const std::string& name) {
        auto values = attribute<std::vector<double>>(attrs, name);
        if (values.size() != N)
            throw OpalException("CheckpointFile::read", "Invalid length for " + name);
        return values;
    }

    Vec vectorAttribute(const CheckpointAttributes& attrs, const std::string& name) {
        const auto v = components<3>(attrs, name);
        return Vec(v[0], v[1], v[2]);
    }

    CheckpointFile::Metadata readMetadata(const ippl::IOReader& reader) {
        const auto attrs        = reader.fileAttributes();
        const auto format       = attribute<std::int64_t>(attrs, "OPALXCheckpointFormat");
        const auto step         = attribute<std::int64_t>(attrs, "GlobalTrackStep");
        const auto time         = attribute<double>(attrs, "TIME");
        const auto dt           = attribute<double>(attrs, "DT");
        const auto count        = attribute<std::int64_t>(attrs, "NumContainers");
        const auto segment      = attribute<std::int64_t>(attrs, "StepSizeSegment");
        const auto segmentSteps = attribute<std::int64_t>(attrs, "StepsCompletedInSegment");
        const auto records      = reader.info().iterations.size();

        if (format != checkpointFormatVersion) {
            throw OpalException(
                    "CheckpointFile::inspect", "unsupported checkpoint format version "
                                                       + std::to_string(format)
                                                       + "; this OPALX build supports version "
                                                       + std::to_string(checkpointFormatVersion));
        }
        if (step < 0 || count <= 0 || dt == 0.0 || segment < 0 || segmentSteps < 0) {
            throw OpalException(
                    "CheckpointFile::inspect", "checkpoint metadata contains invalid values");
        }
        if (records != static_cast<std::size_t>(count)) {
            throw OpalException(
                    "CheckpointFile::inspect",
                    "checkpoint is incomplete: expected " + std::to_string(count)
                            + " container records, found " + std::to_string(records));
        }

        return CheckpointFile::Metadata{
                static_cast<long long>(step),      static_cast<double>(time),
                static_cast<double>(dt),           static_cast<std::size_t>(count),
                static_cast<std::size_t>(segment), static_cast<unsigned long long>(segmentSteps)};
    }

    void restoreCavityPhases(const CheckpointAttributes& attrs) {
        if (!attrs.contains("NumCavityPhases")) return;
        const auto count = attribute<std::int64_t>(attrs, "NumCavityPhases");
        if (count < 0) throw OpalException("CheckpointFile::read", "invalid cavity phase count");
        for (std::int64_t i = 0; i < count; ++i) {
            const auto prefix = "CavityPhase" + std::to_string(i);
            OpalData::getInstance()->setMaxPhase(
                    attribute<std::string>(attrs, prefix + "Name"),
                    attribute<double>(attrs, prefix + "Value"));
        }
    }

    bool compatibleScalar(double configured, double saved) {
        const double scale = std::max(
                {std::abs(configured), std::abs(saved), std::numeric_limits<double>::min()});
        return std::abs(configured - saved)
               <= 64.0 * std::numeric_limits<double>::epsilon() * scale;
    }

}  // namespace

std::string CheckpointFile::defaultPath(const std::string& inputBasename) {
    return inputBasename + "_checkpoint.h5";
}

void CheckpointFile::write(
        const std::string& fileName, PartBunch_t& bunch, std::size_t stepSizeSegment,
        unsigned long long stepsCompletedInSegment) {
    namespace fs                    = std::filesystem;
    const std::string temporaryName = fileName + ".tmp";

    if (ippl::Comm->rank() == 0) {
        std::error_code ec;
        fs::remove(temporaryName, ec);
    }
    ippl::Comm->barrier();

    try {
        auto* opal = OpalData::getInstance();
        CheckpointAttributes header{
                {"OPALXCheckpointFormat", checkpointFormatVersion},
                {"GlobalTrackStep", std::int64_t(bunch.getGlobalTrackStep())},
                {"TIME", bunch.getT()},
                {"DT", bunch.getdT()},
                {"NumContainers", std::int64_t(bunch.getNumParticleContainers())},
                {"StepSizeSegment", std::int64_t(stepSizeSegment)},
                {"StepsCompletedInSegment", std::int64_t(stepsCompletedInSegment)},
                {"NumCavityPhases", std::int64_t(opal->getNumberOfMaxPhases())}};
        std::size_t phaseIndex = 0;
        for (auto it = opal->getFirstMaxPhases(); it != opal->getLastMaxPhases(); ++it) {
            const auto prefix        = "CavityPhase" + std::to_string(phaseIndex++);
            header[prefix + "Name"]  = it->first;
            header[prefix + "Value"] = it->second;
        }

        // One standalone step per container. Only spin columns may vary between records.
        for (std::size_t ci = 0; ci < bunch.getNumParticleContainers(); ++ci) {
            const auto pc = bunch.getParticleContainer(ci);
            if (!pc) throw OpalException("CheckpointFile::write", "Missing particle container");
            const bool perParticle =
                    pc->getQMStorageMode() == decltype(pc->getQMStorageMode())::Attributes;
            const double macroQ = perParticle ? 0. : pc->getChargePerParticle();
            const double macroM = perParticle ? 0. : pc->getMassPerParticle();
            const auto rotation = pc->getToLabTrafo().getRotation();
            CheckpointAttributes attrs{
                    {"ContainerIndex", std::int64_t(ci)},
                    {"Species", std::int64_t(pc->Sp)},
                    {"QMStorageMode", std::int64_t(perParticle)},
                    {"SpinEnabled", std::int64_t(pc->hasSpin())},
                    {"AtSStop", std::int64_t(bunch.pcAtSStop(ci))},
                    {"SPOS", pc->get_sPos()},
                    {"MacroCharge", macroQ},
                    {"MacroMass", macroM},
                    {"RefPartR", components(pc->getRefPartR())},
                    {"RefPartP", components(pc->getRefPartP())},
                    {"ToLabOrigin", components(pc->getToLabTrafo().getOrigin())},
                    {"ToLabQuaternion",
                     std::vector<double>{rotation(0), rotation(1), rotation(2), rotation(3)}}};

            const fs::path path(temporaryName);
            ippl::IOOptions options;
            options.backend   = ippl::IOBackend::H5hut;
            options.directory = path.has_parent_path() ? path.parent_path() : fs::path(".");
            auto& file        = options.h5hut.particleFile.emplace();
            file.filename     = path.filename();
            file.append       = ci != 0;
            if (!file.append) file.attributes = std::move(header);
            file.datasets = {
                    {"P", {"px", "py", "pz"}},
                    {"dt", {"dt"}},
                    {"q", {"q"}},
                    {"m", {"m"}},
                    {"bin", {"bin"}}};
            for (auto name : {"polx", "poly", "polz"})
                file.optionalDatasets[name] = ippl::DataType::FLOAT64;
            if (pc->hasSpin()) file.datasets["Pol"] = {"polx", "poly", "polz"};

            const auto q = pc->getQView();
            const auto m = pc->getMView();
            ippl::IOWriter writer(options, ippl::Comm->getCommunicator());
            auto& output    = writer.addParticles("beam", *pc, {1.});
            const auto unit = ippl::Units::dimensionless();
            output.bind(pc->P, unit);
            output.bind(pc->dt, ippl::Units{1., {0, 0, 1, 0, 0, 0, 0}});
            output.bindAs<std::int32_t>("bin", pc->Bin, {unit, {}});
            const ippl::Units coulomb{1., {0, 0, 1, 1, 0, 0, 0}};
            const ippl::Units gev{1.602176634e-10, {2, 1, -2, 0, 0, 0, 0}};
            if (perParticle) {
                output.bindBuffer("q", q, coulomb);
                output.bindBuffer("m", m, gev);
            } else {
                output.bindConstant("q", macroQ, coulomb);
                output.bindConstant("m", macroM, gev);
            }
            std::vector<std::string> selected{"P", "dt", "Bin", "q", "m"};
            if (pc->hasSpin()) {
                output.bind(pc->Pol, unit);
                selected.push_back("Pol");
            }
            writer.setParticleAttributeSelection(
                    "beam", ippl::ParticleAttributeSelection::minimal(selected).withParticleIds());
            writer.open();
            writer.write({ci, bunch.getT(), std::abs(bunch.getdT())}, std::move(attrs));
            writer.close();
        }
    } catch (const IpplException& error) {
        throw OpalException("CheckpointFile::write", error.what());
    }

    int renameSucceeded = 1;
    std::string renameError;
    if (ippl::Comm->rank() == 0) {
        std::error_code ec;
        fs::rename(temporaryName, fileName, ec);
        if (ec) {
            renameSucceeded = 0;
            renameError     = ec.message();
        }
    }
    MPI_Bcast(&renameSucceeded, 1, MPI_INT, 0, ippl::Comm->getCommunicator());
    if (!renameSucceeded) {
        throw OpalException(
                "CheckpointFile::write",
                "could not atomically replace checkpoint '" + fileName + "': " + renameError);
    }
    ippl::Comm->barrier();
}

CheckpointFile::Metadata CheckpointFile::inspect(const std::string& fileName) {
    try {
        ippl::IOReader reader(fileName, ippl::Comm->getCommunicator());
        reader.open();
        auto metadata = readMetadata(reader);
        reader.close();
        return metadata;
    } catch (const IpplException& error) {
        throw OpalException("CheckpointFile::inspect", error.what());
    }
}

CheckpointFile::Metadata CheckpointFile::read(const std::string& fileName, PartBunch_t& bunch) {
    try {
        ippl::IOReader reader(fileName, ippl::Comm->getCommunicator());
        reader.open();
        const Metadata metadata = readMetadata(reader);
        restoreCavityPhases(reader.fileAttributes());
        std::vector<bool> atSStop(metadata.numContainers, false);
        if (metadata.numContainers != bunch.getNumParticleContainers()) {
            throw OpalException(
                    "CheckpointFile::read",
                    "checkpoint contains " + std::to_string(metadata.numContainers)
                            + " particle containers, but the input defines "
                            + std::to_string(bunch.getNumParticleContainers()));
        }

        for (std::size_t ci = 0; ci < metadata.numContainers; ++ci) {
            auto pc      = bunch.getParticleContainer(ci);
            int occupied = !pc || pc->getLocalNum() != 0;
            MPI_Allreduce(
                    MPI_IN_PLACE, &occupied, 1, MPI_INT, MPI_MAX, ippl::Comm->getCommunicator());
            if (occupied) {
                throw OpalException(
                        "CheckpointFile::read",
                        "target particle container " + std::to_string(ci) + " is not empty");
            }

            const auto attrs          = reader.stepAttributes(ci);
            const auto containerIndex = attribute<std::int64_t>(attrs, "ContainerIndex");
            const auto species        = attribute<std::int64_t>(attrs, "Species");
            const auto qmMode         = attribute<std::int64_t>(attrs, "QMStorageMode");
            const auto spinEnabled    = attribute<std::int64_t>(attrs, "SpinEnabled");
            const auto savedAtSStop   = attribute<std::int64_t>(attrs, "AtSStop");
            const auto spos           = attribute<double>(attrs, "SPOS");
            const auto macroQ         = attribute<double>(attrs, "MacroCharge");
            const auto macroM         = attribute<double>(attrs, "MacroMass");
            const auto refR           = vectorAttribute(attrs, "RefPartR");
            const auto refP           = vectorAttribute(attrs, "RefPartP");
            const auto origin         = vectorAttribute(attrs, "ToLabOrigin");
            const auto quaternion     = components<4>(attrs, "ToLabQuaternion");

            const bool targetQMAttributes =
                    pc->getQMStorageMode() == decltype(pc->getQMStorageMode())::Attributes;
            if (species != static_cast<std::int64_t>(pc->Sp)) {
                throw OpalException(
                        "CheckpointFile::read",
                        "particle species in the input does not match container "
                                + std::to_string(ci) + " in the checkpoint");
            }
            if ((qmMode != 0) != targetQMAttributes) {
                throw OpalException(
                        "CheckpointFile::read",
                        "QM_MODE in the input does not match particle container "
                                + std::to_string(ci) + " in the checkpoint");
            }
            if ((spinEnabled != 0) != pc->hasSpin()) {
                throw OpalException(
                        "CheckpointFile::read",
                        "spin configuration in the input does not match particle container "
                                + std::to_string(ci) + " in the checkpoint");
            }
            if (!targetQMAttributes
                && (!compatibleScalar(pc->getChargePerParticle(), macroQ)
                    || !compatibleScalar(pc->getMassPerParticle(), macroM))) {
                throw OpalException(
                        "CheckpointFile::read",
                        "macroparticle charge or mass in the input does not match container "
                                + std::to_string(ci) + " in the checkpoint");
            }
            if (savedAtSStop != 0 && savedAtSStop != 1) {
                throw OpalException(
                        "CheckpointFile::read", "invalid step-size stop flag in checkpoint");
            }
            atSStop[ci] = savedAtSStop != 0;
            if (containerIndex != static_cast<std::int64_t>(ci)) {
                throw OpalException(
                        "CheckpointFile::read", "checkpoint container records are out of order");
            }

            const auto record = reader.inspect(ci);
            if (record.particles.size() != 1)
                throw OpalException("CheckpointFile::read", "Missing particle datasets");
            const auto globalCount       = record.particles.front().count;
            const std::size_t ranks      = static_cast<std::size_t>(ippl::Comm->size());
            const std::size_t rank       = static_cast<std::size_t>(ippl::Comm->rank());
            const std::size_t base       = static_cast<std::size_t>(globalCount) / ranks;
            const std::size_t extra      = static_cast<std::size_t>(globalCount) % ranks;
            const std::size_t localCount = base + (rank < extra ? 1 : 0);

            const auto offset = rank * base + std::min(rank, extra);
            auto readDouble   = [&](const char* name) {
                return reader.readParticleComponent<double>(
                        ci, "particles", name, "", offset, localCount);
            };
            const auto x   = readDouble("x");
            const auto y   = readDouble("y");
            const auto z   = readDouble("z");
            const auto px  = readDouble("px");
            const auto py  = readDouble("py");
            const auto pz  = readDouble("pz");
            const auto dts = readDouble("dt");
            const auto q   = readDouble("q");
            const auto m   = readDouble("m");
            const auto id  = reader.readParticleComponent<std::int64_t>(
                    ci, "particles", "id", "", offset, localCount);
            const auto bin = reader.readParticleComponent<std::int32_t>(
                    ci, "particles", "bin", "", offset, localCount);
            pc->createParticles(localCount);

            auto rHost   = pc->R.getHostMirror();
            auto pHost   = pc->P.getHostMirror();
            auto dtHost  = pc->dt.getHostMirror();
            auto idHost  = pc->ID.getHostMirror();
            auto binHost = pc->Bin.getHostMirror();
            for (std::size_t i = 0; i < localCount; ++i) {
                rHost(i)   = Vector_t<double, 3>(x[i], y[i], z[i]);
                pHost(i)   = Vector_t<double, 3>(px[i], py[i], pz[i]);
                dtHost(i)  = dts[i];
                idHost(i)  = static_cast<std::int64_t>(id[i]);
                binHost(i) = static_cast<typename PartBunch_t::binIndex_t>(bin[i]);
            }
            Kokkos::deep_copy(pc->R.getView(), rHost);
            Kokkos::deep_copy(pc->P.getView(), pHost);
            Kokkos::deep_copy(pc->dt.getView(), dtHost);
            Kokkos::deep_copy(pc->ID.getView(), idHost);
            Kokkos::deep_copy(pc->Bin.getView(), binHost);

            if (targetQMAttributes) {
                auto qHost = Kokkos::create_mirror_view(pc->getQView());
                auto mHost = Kokkos::create_mirror_view(pc->getMView());
                for (std::size_t i = 0; i < localCount; ++i) {
                    qHost(i) = q[i];
                    mHost(i) = m[i];
                }
                Kokkos::deep_copy(pc->getQView(), qHost);
                Kokkos::deep_copy(pc->getMView(), mHost);
            } else {
                pc->setQ(macroQ);
                pc->setM(macroM);
            }

            if (pc->hasSpin()) {
                const auto polx = readDouble("polx");
                const auto poly = readDouble("poly");
                const auto polz = readDouble("polz");
                auto polHost    = pc->Pol.getHostMirror();
                for (std::size_t i = 0; i < localCount; ++i) {
                    polHost(i) = typename PartBunch_t::ParticleContainer_t::spin_vector_type{
                            polx[i], poly[i], polz[i]};
                }
                Kokkos::deep_copy(pc->Pol.getView(), polHost);
            }

            pc->set_sPos(spos);
            pc->setRefPartR(refR);
            pc->setRefPartP(refP);
            pc->setToLabTrafo(CoordinateSystemTrafo(
                    origin,
                    Quaternion(quaternion[0], quaternion[1], quaternion[2], quaternion[3])));
        }

        bunch.setT(metadata.time);
        bunch.setdT(metadata.dt);
        bunch.setGlobalTrackStep(metadata.globalTrackStep);
        bunch.resetPcActive();
        for (std::size_t ci = 0; ci < atSStop.size(); ++ci) {
            if (atSStop[ci]) {
                bunch.setPcAtSStop(ci);
            }
        }
        Kokkos::fence();
        reader.close();
        return metadata;
    } catch (const IpplException& error) {
        throw OpalException("CheckpointFile::read", error.what());
    }
}
