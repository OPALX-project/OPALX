#ifndef OPAL_H5PARTWRAPPER_H
#define OPAL_H5PARTWRAPPER_H

//
//  Copyright & License: See Copyright.readme in src directory
//

/*!
  H5PartWrapper: a class that manages calls to H5Part
*/

#include "Moments/BeamMoments.h"
#include "OPALTypes.h"
#include "Utility/IpplInfo.h"
#include "Utility/IpplTimings.h"

#include "H5hut.h"

#include <map>
#include <string>

#define REPORTONERROR(rc) H5PartWrapper::reportOnError(rc, __FILE__, __LINE__)
#define READFILEATTRIB(type, file, name, value) \
    REPORTONERROR(H5ReadFileAttrib##type(file, name, value));
#define WRITESTRINGFILEATTRIB(file, name, value) \
    REPORTONERROR(H5WriteFileAttribString(file, name, value));
#define WRITEFILEATTRIB(type, file, name, value, length) \
    REPORTONERROR(H5WriteFileAttrib##type(file, name, value, length));

#define READSTEPATTRIB(type, file, name, value) \
    REPORTONERROR(H5ReadStepAttrib##type(file, name, value));
#define WRITESTRINGSTEPATTRIB(file, name, value) \
    REPORTONERROR(H5WriteStepAttribString(file, name, value));
#define WRITESTEPATTRIB(type, file, name, value, length) \
    REPORTONERROR(H5WriteStepAttrib##type(file, name, value, length));

#define READDATA(type, file, name, value) REPORTONERROR(H5PartReadData##type(file, name, value));
#define WRITEDATA(type, file, name, value) REPORTONERROR(H5PartWriteData##type(file, name, value));

class H5PartWrapper {
public:
    virtual ~H5PartWrapper();

    void close();

    virtual void writeHeader() = 0;
    /// @param moments Snapshot of the container written, holding the groups the format reads.
    virtual void writeStep(
            PartBunch_t*, const opalx::moments::BeamMoments& moments,
            const std::map<std::string, double>&, size_t particleContainerIndex = 0) = 0;

    size_t getNumParticles() const;

protected:
    H5PartWrapper(const std::string& fileName, h5_int32_t flags = H5_O_WRONLY);

    void open(h5_int32_t flags);

    static void reportOnError(h5_int64_t rc, const char* file, int line);

    h5_file_t file_m;
    std::string fileName_m;
    h5_int64_t numSteps_m;
    IpplTimings::TimerRef h5OpenCloseTimer_m;
};

inline void H5PartWrapper::reportOnError(h5_int64_t rc, const char* file, int line) {
    if (rc != H5_SUCCESS)
        *ippl::Error << "H5 rc= " << rc << " in " << file << " @ line " << line << endl;
}

#endif  // OPAL_H5PARTWRAPPER_H
