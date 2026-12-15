// -----------------------------------------------------------------------------
// consumer/main.cpp
//
// Downstream consumer for the OPALX install test (issue #704). Exercises the
// installed H5hut package exactly the way OPALX's own parallel checkpoint
// writer does: collective MPI file properties, parallel particle writes and
// reads, and a round-trip verification of the written data.
// -----------------------------------------------------------------------------

#include <H5hut.h>
#include <mpi.h>

#include <cstdio>
#include <vector>

namespace {
    int report(const char* what, long long code) {
        std::fprintf(stderr, "consumer: %s failed (%lld)\n", what, code);
        return 1;
    }
}  // namespace

int main(int argc, char** argv) {
    if (MPI_Init(&argc, &argv) != MPI_SUCCESS) return 1;

    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    // File properties as used by OPALX's parallel checkpoint writer.
    h5_prop_t properties = H5CreateFileProp();
    if (properties == static_cast<h5_prop_t>(H5_ERR)) return report("H5CreateFileProp", H5_ERR);
    MPI_Comm comm = MPI_COMM_WORLD;
    if (H5SetPropFileMPIOCollective(properties, &comm) != H5_OK)
        return report("H5SetPropFileMPIOCollective", H5_ERR);

    const h5_size_t particlesPerRank = 8;
    const h5_int64_t offset          = static_cast<h5_int64_t>(rank) * particlesPerRank;
    std::vector<double> written(particlesPerRank);
    for (h5_size_t i = 0; i < particlesPerRank; ++i)
        written[i] = 1000.0 * rank + i;

    // --- write pass -----------------------------------------------------------
    h5_file_t file = H5OpenFile("consumer_test.h5part", H5_O_WRONLY, properties);
    if (file == static_cast<h5_file_t>(H5_ERR) || file == 0)
        return report("H5OpenFile (write)", H5_ERR);
    if (H5PartSetNumParticles(file, particlesPerRank * size) != H5_OK) {
        H5CloseFile(file);
        return report("H5PartSetNumParticles", H5_ERR);
    }
    if (H5PartSetView(file, offset, offset + particlesPerRank - 1) != H5_OK) {
        H5CloseFile(file);
        return report("H5PartSetView (write)", H5_ERR);
    }
    if (H5PartWriteDataFloat64(file, "x", written.data()) != H5_OK) {
        H5CloseFile(file);
        return report("H5PartWriteDataFloat64", H5_ERR);
    }
    if (H5CloseFile(file) != H5_OK) return report("H5CloseFile (write)", H5_ERR);

    // --- read pass ------------------------------------------------------------
    h5_file_t reread = H5OpenFile("consumer_test.h5part", H5_O_RDONLY, properties);
    if (reread == static_cast<h5_file_t>(H5_ERR) || reread == 0)
        return report("H5OpenFile (read)", H5_ERR);
    if (H5SetStep(reread, 0) != H5_OK) {
        H5CloseFile(reread);
        return report("H5SetStep (read)", H5_ERR);
    }
    if (H5PartSetView(reread, offset, offset + particlesPerRank - 1) != H5_OK) {
        H5CloseFile(reread);
        return report("H5PartSetView (read)", H5_ERR);
    }
    std::vector<double> readBack(particlesPerRank, -1.0);
    if (H5PartReadDataFloat64(reread, "x", readBack.data()) != H5_OK) {
        H5CloseFile(reread);
        return report("H5PartReadDataFloat64", H5_ERR);
    }
    if (H5CloseFile(reread) != H5_OK) return report("H5CloseFile (read)", H5_ERR);
    if (H5CloseProp(properties) != H5_OK) return report("H5CloseProp", H5_ERR);

    for (h5_size_t i = 0; i < particlesPerRank; ++i)
        if (readBack[i] != written[i]) {
            std::fprintf(
                    stderr, "consumer: rank %d particle %llu: wrote %f read %f\n", rank,
                    static_cast<unsigned long long>(i), written[i], readBack[i]);
            MPI_Finalize();
            return 1;
        }

    if (rank == 0)
        std::printf(
                "consumer: round-trip of %lld particles verified\n",
                static_cast<long long>(particlesPerRank) * size);
    MPI_Finalize();
    return 0;
}
