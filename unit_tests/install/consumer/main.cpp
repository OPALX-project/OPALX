// Exercise installed IPPL using the buffered particle API used by OPALX.
#include "Ippl.h"
#include "Stream/IO/IOReader.h"
#include "Stream/IO/IOWriter.h"

int main(int argc, char** argv) {
    ippl::initialize(argc, argv);
    int failed = 0;
    {
        auto comm = ippl::Comm->getCommunicator();
        int rank  = ippl::Comm->rank();
        int size  = ippl::Comm->size();
        ippl::IOOptions options;
        options.backend   = ippl::IOBackend::H5hut;
        options.directory = ".";
        auto& file        = options.h5hut.particleFile.emplace();
        file.filename     = "roundtrip-" + std::to_string(size) + ".h5";
        std::vector<ippl::Vector<double, 3>> positions(
                1, ippl::Vector<double, 3>(rank + 0.5, 0., 0.));
        ippl::IOWriter writer(options, comm);
        writer.addBufferedParticles("beam", positions, {1.});
        writer.setParticleAttributeSelection(
                "beam", ippl::ParticleAttributeSelection::all().withRankIds(false));
        writer.open();
        writer.write({0, 0., 0.});
        writer.close();
        ippl::IOReader reader(file.filename, comm);
        reader.open();
        auto values = reader.readParticleComponent<double>(0, "particles", "x", "", 0, size);
        reader.close();
        for (int i = 0; i < size; ++i)
            if (values.at(i) != i + 0.5) failed = 1;
        ippl::Comm->barrier();
        if (!rank) std::filesystem::remove(file.filename);
    }
    ippl::finalize();
    return failed;
}
