#pragma once

#include "Utilities/GeneralOpalException.h"

#include <mpi.h>
#include <unistd.h>

#include <cstdlib>
#include <filesystem>
#include <string>

namespace opalx::detail {
    /// Stage a collective write beside its destination so rename stays on one filesystem.
    /// IPPL requires a nonexistent file. Reserve a private directory instead of a file.
    class StagedOutput {
    public:
        StagedOutput(const std::filesystem::path& target, MPI_Comm comm)
            : target_m(target), comm_m(comm) {
            MPI_Comm_rank(comm_m, &rank_m);
            auto directory = (target.parent_path() / ".opalx-XXXXXX").string();
            int length     = 0;
            if (rank_m == 0 && ::mkdtemp(directory.data()))
                length = static_cast<int>(directory.size());
            MPI_Bcast(&length, 1, MPI_INT, 0, comm_m);
            if (!length)
                throw GeneralOpalException("StagedOutput", "Cannot stage " + target.string());
            directory.resize(length);
            MPI_Bcast(directory.data(), length, MPI_CHAR, 0, comm_m);
            directory_m = directory;
            path_m      = directory_m / "output.h5";
        }

        StagedOutput(const StagedOutput&)            = delete;
        StagedOutput& operator=(const StagedOutput&) = delete;

        ~StagedOutput() {
            // Never enter a collective during exception unwinding or delete stale files
            // left by another run. A killed process cannot block the next reservation.
            if (rank_m == 0) {
                std::error_code ignored;
                std::filesystem::remove(path_m, ignored);
                std::filesystem::remove(directory_m, ignored);
            }
        }

        const std::filesystem::path& path() const { return path_m; }

        /// All ranks must close the writer before publishing the replacement.
        void publish() const {
            std::error_code error;
            if (rank_m == 0) std::filesystem::rename(path_m, target_m, error);
            int failed = error.value();
            MPI_Bcast(&failed, 1, MPI_INT, 0, comm_m);
            if (failed)
                throw GeneralOpalException("StagedOutput", "Cannot replace " + target_m.string());
        }

    private:
        std::filesystem::path target_m, directory_m, path_m;
        MPI_Comm comm_m;
        int rank_m;
    };
}  // namespace opalx::detail
