//
//  Copyright & License: See Copyright.readme in src directory
//

#include "Structure/H5PartWrapper.h"

#include "Utilities/OpalException.h"

#include "Utility/PAssert.h"

H5PartWrapper::H5PartWrapper(const std::string& fileName, h5_int32_t flags)
    : file_m(0),
      fileName_m(fileName),
      numSteps_m(0),
      h5OpenCloseTimer_m(IpplTimings::getTimer("H5 open close")) {
    open(flags);
}

H5PartWrapper::~H5PartWrapper() { close(); }

void H5PartWrapper::close() {
    if (file_m) {
        IpplTimings::startTimer(h5OpenCloseTimer_m);
        ippl::Comm->barrier();

        REPORTONERROR(H5CloseFile(file_m));

        file_m = 0;
        IpplTimings::stopTimer(h5OpenCloseTimer_m);
    }
}

void H5PartWrapper::open(h5_int32_t flags) {
    IpplTimings::startTimer(h5OpenCloseTimer_m);
    h5_prop_t props = H5CreateFileProp();
    MPI_Comm comm   = ippl::Comm->getCommunicator();
    h5_err_t h5err  = H5SetPropFileMPIOCollective(props, &comm);
    (void)h5err;
    PAssert(h5err != H5_ERR);
    file_m = H5OpenFile(fileName_m.c_str(), flags, props);
    PAssert(file_m != (h5_file_t)H5_ERR);
    H5CloseProp(props);
    IpplTimings::stopTimer(h5OpenCloseTimer_m);
}

size_t H5PartWrapper::getNumParticles() const {
    if (!file_m) {
        throw OpalException("H5PartWrapper::getNumParticles", "no file opened");
    }

    REPORTONERROR(H5SetStep(file_m, numSteps_m - 1));
    h5_ssize_t numParticles = H5PartGetNumParticles(file_m);

    return numParticles;
}
