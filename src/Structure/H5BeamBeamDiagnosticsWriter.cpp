#include "Structure/H5BeamBeamDiagnosticsWriter.h"

#include "Stream/IO/IOWriter.h"
#include "Utilities/OpalException.h"

#include <hdf5.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <set>
#include <utility>
#include <vector>

namespace {
    constexpr char kWhere[] = "H5BeamBeamDiagnosticsWriter";

    // HDF5 operations are collective for this writer. Make reported failures
    // uniform before unwinding handles, so peers do not enter the next write.
    void requireCollectively(bool success, const std::string& operation) {
        int failed    = success ? 0 : 1;
        int anyFailed = 0;
        MPI_Allreduce(&failed, &anyFailed, 1, MPI_INT, MPI_MAX, ippl::Comm->getCommunicator());
        if (anyFailed) {
            throw OpalException(kWhere, operation + " failed on at least one MPI rank.");
        }
    }

    bool canAppendDiagnosticFile(const std::string& fileName) {
        // Probe existing targets read-only before collective open. A valid
        // HDF5 signature alone does not rule out a truncated file.
        // H5E_BEGIN_TRY only suppresses printing, not error-stack construction.
        // The latter asserts in H5E__push_stack on GH200 with HDF5 2.2.0 for a
        // corrupt append target. Where supported, pause recording too: this
        // probe only needs the return codes, not the discarded HDF5 diagnostics.
        // Pause/resume is nestable and preserves a caller's existing pause.
        // Older installed HDF5 versions retain the printing-only fallback.
        bool valid = false;
        H5E_BEGIN_TRY {
#if H5_VERSION_GE(1, 14, 5)
            if (H5Epause_stack(H5E_DEFAULT) >= 0) {
#endif
                const hid_t file = H5Fopen(fileName.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
                if (file >= 0) {
                    valid = H5Fclose(file) >= 0;
                }
#if H5_VERSION_GE(1, 14, 5)
                // Resume even when the probe failed; keep restoration failures fatal.
                valid = H5Eresume_stack(H5E_DEFAULT) >= 0 && valid;
            }
#endif
        }
        H5E_END_TRY;
        return valid;
    }

    using Metadata = H5BeamBeamDiagnosticsWriter::StepMetadata;
    namespace fs   = std::filesystem;

    void prepareDirectory(const fs::path& path) {
        std::error_code error;
        if (ippl::Comm->rank() == 0 && path.has_parent_path())
            fs::create_directories(path.parent_path(), error);
        requireCollectively(
                !error && path.has_filename() && path.filename() != "." && path.filename() != ".."
                        && path.string().find('\0') == std::string::npos,
                "Preparing diagnostic output " + path.string());
    }

    bool prepareOutput(const std::string& name, bool first) {
        prepareDirectory(name);
        int append = 0;
        bool valid = true;
        if (ippl::Comm->rank() == 0) {
            std::error_code error;
            if (first) {
                const auto status = fs::symlink_status(name, error);
                if (status.type() == fs::file_type::not_found)
                    valid = true;
                else if (!error && (fs::is_regular_file(status) || fs::is_symlink(status))) {
                    fs::remove(name, error);
                    valid = !error;
                } else
                    valid = false;
            } else {
                append = fs::exists(name, error);
                valid  = !error && (!append || canAppendDiagnosticFile(name));
            }
        }
        requireCollectively(valid, "Preparing HDF5 diagnostic file " + name);
        MPI_Bcast(&append, 1, MPI_INT, 0, ippl::Comm->getCommunicator());
        return append != 0;
    }

    ippl::H5hutAttributes stepAttributes(const Metadata& meta) {
        auto doubles = [](const auto& values) {
            return std::vector<double>(values.begin(), values.end());
        };
        ippl::H5hutAttributes attrs{
                {"global_step", std::int64_t(meta.globalStep)},
                {"time", meta.time},
                {"path_length_s", meta.pathLengthS},
                {"shape", std::vector<std::int64_t>(meta.shape.begin(), meta.shape.end())},
                {"mesh_origin", doubles(meta.origin)},
                {"mesh_spacing", doubles(meta.spacing)},
                {"coordinate_frame", meta.coordinateFrame},
                {"snapshot_kind", meta.snapshotKind},
                {"interaction_window_active", std::int64_t(meta.interactionWindowActive)},
                {"interaction_point_s", meta.interactionPointS},
                {"interaction_point_local_z", meta.interactionPointLocalZ},
                {"ip_element_s_range", doubles(meta.beamBeamSRange)},
                {"particle_total_num", std::int64_t(meta.particleTotalNum)},
                {"particle_total_charge", meta.particleTotalCharge},
                {"particle_mean_r", doubles(meta.particleMeanR)},
                {"particle_mean_s", H5BeamBeamDiagnosticsWriter::normalizeParticleMeanS(meta)}};
        if (!meta.fieldStage.empty()) attrs.emplace("field_stage", meta.fieldStage);
        return attrs;
    }

    // Expose the diagnostic frame to IPPL without altering the simulation mesh.
    // Keep the indices and view by value so a cached snapshot survives reallocation.
    template <class Field>
    struct DiagnosticField {
        using value_type              = typename Field::value_type;
        using execution_space         = typename Field::execution_space;
        static constexpr unsigned dim = 3;

        DiagnosticField(const Field& field, const Metadata& meta)
            : domain(field.getDomain()),
              owned(field.getOwned()),
              comm(field.getCommunicator()),
              ghost(field.getNghost()),
              view(field.getView()),
              origin(meta.origin),
              spacing(meta.spacing) {
            // A default-constructed StepMetadata has no specified grid spacing.
            if (spacing == std::array<double, 3>{})
                for (unsigned d = 0; d < 3; ++d)
                    spacing[d] = field.get_mesh().getMeshSpacing(d);
        }
        const auto& getDomain() const { return domain; }
        const auto& getOwned() const { return owned; }
        int getNghost() const { return ghost; }
        const auto& getView() const { return view; }
        const auto& getCommunicator() const { return comm; }
        const auto& get_mesh() const { return *this; }
        const auto& getOrigin() const { return origin; }
        double getMeshSpacing(unsigned d) const { return spacing[d]; }

        ippl::NDIndex<3> domain, owned;
        ippl::mpi::Communicator comm;
        int ghost;
        typename Field::view_type view;
        std::array<double, 3> origin, spacing;
    };

    template <class Register>
    void writeSnapshot(
            const std::string& name, bool first, const Metadata& meta, bool split, Register bind) {
        const fs::path path(name);
        ippl::IOOptions options;
        options.backend   = ippl::IOBackend::H5hut;
        options.directory = path.has_parent_path() ? path.parent_path() : fs::path(".");
        // OPALX has no fixed grid-size limit. IPPL allocates only local owned cells.
        options.stagingBytes = std::numeric_limits<std::size_t>::max();
        auto& file           = options.h5hut.fieldFile.emplace();
        file.filename        = path.filename();
        file.append          = prepareOutput(name, first);
        if (!file.append)
            file.attributes = {
                    {"OPAL_flavour", "OPALX"}, {"diagnostics_kind", "beambeam_field_diagnostics"}};
        if (split) file.splitVectors["E"] = {"Ex", "Ey", "Ez"};
        try {
            ippl::IOWriter writer(options, ippl::Comm->getCommunicator());
            bind(writer);
            writer.open();
            writer.write({writer.nextFieldStep(), meta.time, 0.}, stepAttributes(meta));
            writer.close();
        } catch (const IpplException& e) {
            throw OpalException(kWhere, e.what());
        }
    }

    std::set<std::string>& initializedQuantityFiles() {
        static std::set<std::string> files;
        return files;
    }

    template <class Field>
    void writeQuantity(
            const std::string& name, const std::string& fieldName, const Metadata& meta,
            const Field& field) {
        auto& files = initializedQuantityFiles();
        const DiagnosticField grid(field, meta);
        writeSnapshot(name, !files.contains(name), meta, false, [&](ippl::IOWriter& writer) {
            writer.addCellCenteredField(fieldName, grid, ippl::Units::dimensionless(), 1.);
        });
        files.insert(name);
    }
}  // namespace

struct H5BeamBeamDiagnosticsWriter::PreparedStep {
    PreparedStep(const StepMetadata& metadata, const Field_t<3>& field)
        : meta(metadata), rho(field, metadata) {
        rho.view = Kokkos::create_mirror(
                Kokkos::WithoutInitializing, Field_t<3>::view_type::memory_space{},
                field.getView());
        Kokkos::deep_copy(rho.view, field.getView());
    }
    StepMetadata meta;
    DiagnosticField<Field_t<3>> rho;
};

H5BeamBeamDiagnosticsWriter::H5BeamBeamDiagnosticsWriter(const std::string& fileName)
    : fileName_m(fileName) {
    prepareDirectory(fileName);
}

H5BeamBeamDiagnosticsWriter::~H5BeamBeamDiagnosticsWriter() = default;

void H5BeamBeamDiagnosticsWriter::close() {
    preparedStep_m.reset();
    closed_m = true;
}

double H5BeamBeamDiagnosticsWriter::normalizeParticleMeanS(const StepMetadata& meta) {
    const double rzPhysicalS = meta.particleMeanR[2];
    const double legacyValue = meta.pathLengthS + rzPhysicalS;

    if (!std::isfinite(meta.particleMeanS) || !std::isfinite(meta.pathLengthS)
        || !std::isfinite(rzPhysicalS)) {
        return meta.particleMeanS;
    }

    const double scale = std::max(
            {1.0, std::abs(meta.particleMeanS), std::abs(legacyValue), std::abs(rzPhysicalS)});
    const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * scale;

    if (std::abs(meta.particleMeanS - legacyValue) <= tolerance) {
        return rzPhysicalS;
    }

    return meta.particleMeanS;
}

std::string H5BeamBeamDiagnosticsWriter::makeOutputFileName(
        const std::string& basename, const std::string& what, const std::string& type,
        const std::string& tag) {
    std::filesystem::path file("data");
    std::string name = basename + "-" + what + "_" + type;
    if (!tag.empty()) {
        name += "-" + tag;
    }
    name += ".h5";
    file /= name;
    return file.string();
}

void H5BeamBeamDiagnosticsWriter::writeScalarQuantity(
        const std::string& fileName, const std::string& fieldName, const StepMetadata& meta,
        const Field_t<3>& field) {
    writeQuantity(fileName, fieldName, meta, field);
}

void H5BeamBeamDiagnosticsWriter::writeVectorQuantity(
        const std::string& fileName, const std::string& fieldName, const StepMetadata& meta,
        const VField_t<double, 3>& field) {
    writeQuantity(fileName, fieldName, meta, field);
}

void H5BeamBeamDiagnosticsWriter::beginStep(
        const StepMetadata& meta, const Field_t<3>& rhoDensity) {
    if (closed_m) throw OpalException(kWhere, "beginStep() called after close().");
    preparedStep_m = std::make_unique<PreparedStep>(meta, rhoDensity);
}

void H5BeamBeamDiagnosticsWriter::endStep(
        const Field_t<3>& phiField, const VField_t<double, 3>& efield) {
    if (!preparedStep_m)
        throw OpalException(kWhere, "endStep() called without a matching beginStep().");
    const auto& step = *preparedStep_m;
    const DiagnosticField phi(phiField, step.meta);
    const DiagnosticField electric(efield, step.meta);
    writeSnapshot(fileName_m, !written_m, step.meta, true, [&](ippl::IOWriter& writer) {
        const auto unit = ippl::Units::dimensionless();
        writer.addCellCenteredField("rho", step.rho, unit, 1.);
        writer.addCellCenteredField("phi", phi, unit, 1.);
        writer.addCellCenteredField("E", electric, unit, 1.);
    });
    written_m = true;
    preparedStep_m.reset();
}
