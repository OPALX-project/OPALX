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

#include "Physics/Units.h"

H5Writer::H5Writer(H5PartWrapper* h5wrapper) : h5wrapper_m(h5wrapper) {
    if (!h5wrapper->startedFromExistingFile()) {
        h5wrapper->writeHeader();
    }
    h5wrapper->close();
}

void H5Writer::writePhaseSpace(
        PartBunch_t& beam, const opalx::moments::BeamMoments& moments,
        const ReferenceField& referenceField, size_t particleContainerIndex) {
    std::map<std::string, double> additionalAttributes = {
            std::make_pair("B-ref_x", referenceField.B(0)),
            std::make_pair("B-ref_y", referenceField.B(1)),
            std::make_pair("B-ref_z", referenceField.B(2)),
            std::make_pair("E-ref_x", referenceField.E(0) * Units::Vpm2MVpm),
            std::make_pair("E-ref_y", referenceField.E(1) * Units::Vpm2MVpm),
            std::make_pair("E-ref_z", referenceField.E(2) * Units::Vpm2MVpm)};

    h5wrapper_m->writeStep(&beam, moments, additionalAttributes, particleContainerIndex);
}
