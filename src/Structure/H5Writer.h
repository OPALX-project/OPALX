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
#ifndef OPAL_H5_WRITER_H
#define OPAL_H5_WRITER_H

#include <memory>
#include <string>
#include "Moments/BeamMoments.h"
#include "PartBunch/PartBunch.h"

class H5Writer {
public:
    /// Bind a standalone IPPL writer to one particle container. Append resumes
    /// contiguous output indices independently of the tracking step counter.
    H5Writer(const std::string& path, ParticleContainer_t& particles, bool append);
    ~H5Writer();

    void close();

    static constexpr opalx::moments::Request requiredMoments =
            opalx::moments::Moment::Bounds | opalx::moments::Moment::MeanPosition
            | opalx::moments::Moment::MeanMomentum | opalx::moments::Moment::Spread;

    void storeCavityInformation();

    void rewindToTime(double checkpointTime, double timeStep);

    /// Store physical position [m], normalized momentum [beta gamma], charge [C],
    /// and the existing beam moments. FDext contains reference B [T] then E [MV/m].
    void writePhaseSpace(
            PartBunch_t& beam, const opalx::moments::BeamMoments& moments,
            Vector_t<double, 3> FDext[], size_t particleContainerIndex = 0);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_m;
};

#endif
