//
// Class TravelingWaveRep
//   Representation for a traveling wave.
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
#ifndef OPALX_TravelingWaveRep_HH
#define OPALX_TravelingWaveRep_HH

#include "AbsBeamline/TravelingWave.h"
#include "BeamlineGeometry/Geometry.h"

class TravelingWaveRep : public TravelingWave {
public:
    /// Constructor with given name.
    explicit TravelingWaveRep(const std::string& name);

    TravelingWaveRep();
    /// Copy the cavity state and its independently owned geometry.
    TravelingWaveRep(const TravelingWaveRep&);
    virtual ~TravelingWaveRep();

    /// Return clone.
    //  Return an identical deep copy of the element.
    virtual ElementBase* clone() const;

    /// Construct a read/write channel.
    //  This method constructs a Channel permitting read/write access to
    //  the attribute [b]aKey[/b] and returns it.
    //  If the attribute does not exist, it returns nullptr.
    virtual Channel* getChannel(const std::string& aKey, bool = false);

    /// Get geometry.
    //  Return the element geometry.
    //  Version for non-constant object.
    virtual Geometry& getGeometry();

    /// Get geometry.
    //  Return the element geometry
    //  Version for constant object.
    virtual const Geometry& getGeometry() const;

    /// Get amplitude.
    //  Return the RF amplitude in Volts.
    virtual double getAmplitude() const;

    /// Get the RF angular frequency in rad/s.
    virtual double getFrequency() const;

    /// Get phase.
    //  Return the RF phase in radians.
    virtual double getPhase() const;

    /// Set amplitude.
    //  Assign the RF amplitude in Volts.
    virtual void setAmplitude(double V);

    /// Set the RF angular frequency in rad/s (also used by the FREQUENCY channel).
    virtual void setFrequency(double f);

    /// Set phase.
    //  Assing the RF phase in radians.
    virtual void setPhase(double phi);

    /// Set ignore switch.
    //  If [b]ignore[/b] is true, cavities are ignored for static calculations.
    static void setIgnore(bool ignore = false);

private:
    // Not implemented.
    void operator=(const TravelingWaveRep&);

    /// The cavity's geometry.
    Geometry geometry;

    /// Cavities are ignored (amplitude = 0) when this switch is set.
    static bool ignoreCavities;
};

#endif  // OPALX_TravelingWaveRep_HH
