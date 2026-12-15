//
// Class TrackParser
//   The parser class used by the OPAL tracking module.
//   As long as control remains in this class, OPAL recognizes only the
//   commands allowed in tracking mode.  Thus this parser has its own
//   command directory with a find() method which is used to find commands.
//
// Copyright (c) 200x - 2020, Paul Scherrer Institut, Villigen PSI, Switzerland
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
#include "Track/TrackParser.h"
#include "AbstractObjects/OpalData.h"
#include "OpalParser/Statement.h"
#include "Track/TrackEnd.h"
#include "Track/TrackRun.h"
#include "Utilities/Options.h"
#include "Utilities/ParseError.h"

TrackParser::TrackParser() : trackDirectory() {
    trackDirectory.insert("ENDTRACK", new TrackEnd());
    trackDirectory.insert("RUN", new TrackRun());
}

TrackParser::~TrackParser() {}

Object* TrackParser::find(const std::string& name) const { return trackDirectory.find(name); }

void TrackParser::execute(Object* object, const std::string& name) const {
    if (Options::parseOnly && dynamic_cast<TrackEnd*>(object)) {
        ended = true;
        if (!syntaxBody_m) stop();
        return;
    }
    OpalParser::execute(object, name);
}

void TrackParser::runParseOnly() const {
    ended = false;
    OpalParser::run();
    if (Options::parseOnly && !ended) {
        throw ParseError("TrackParser::runParseOnly", "TRACK block is missing ENDTRACK.");
    }
}

void TrackParser::validate(Statement& statement) const {
    TrackParser checker;
    checker.syntaxBody_m = true;
    validateBody(statement, checker);
}
