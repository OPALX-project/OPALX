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
#ifndef OPAL_TrackParser_HH
#define OPAL_TrackParser_HH

#include "AbstractObjects/Directory.h"
#include "OpalParser/OpalParser.h"

class TrackParser : public OpalParser {
public:
    TrackParser();
    virtual ~TrackParser();
    /// Read one validation-only TRACK block, requiring ENDTRACK.
    void runParseOnly() const;
    /// Check a controlled body with TRACK commands and independent ENDTRACK/stop state.
    void validate(Statement&) const override;

protected:
    void execute(Object*, const std::string&) const override;

    /// Find object by name in the track command directory.
    Object* find(const std::string&) const override;

private:
    // Not implemented.
    TrackParser(const TrackParser&);
    void operator=(const TrackParser&);

    // The sub-command directory.
    Directory trackDirectory;
    mutable bool ended = false;
    // A controlled body is traversed to its end, even after an ENDTRACK token.
    // A full TRACK stream instead stops there and returns to the outer grammar.
    bool syntaxBody_m = false;
};

#endif  // OPAL_TrackParser_HH
