//
// Class BeamBeamWindowAnimation
//   Text animation of the source bunch and its mirror along a BEAMBEAM element.
//
// Copyright (c) 2026, Paul Scherrer Institut, Villigen PSI, Switzerland
// All rights reserved
//
// This file is part of OPAL.
//
// OPAL is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//

#ifndef OPAL_BeamBeamWindowAnimation_HH
#define OPAL_BeamBeamWindowAnimation_HH

#include <cstddef>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

/**
 * @brief Text animation of the source bunch and its mirror along a BEAMBEAM element.
 *
 * A frame is a one-dimensional view along the element axis. Every position is the z of the
 * element frame in metres; the view shows the element and half its length before and after it.
 * A frame has four lines:
 * - the extent of the source, dotted;
 * - the axis: `[` and `]` at the ends of the view and of the element, `|` at the interaction
 *   point, the source extent dotted, the source centre as `*` and, while the mirror is on, the
 *   mirror centre as `+`, reflected about the interaction point. A centre outside the view is
 *   drawn as `<` or `>` at the edge, two centres in one column as `X`;
 * - the extent of the source again;
 * - the labels `S`, `IP` and `E` under the element entrance, the interaction point and the
 *   element exit.
 *
 * Frames go to the terminal, where each one is drawn over the previous one, and to a frame
 * file, by default `data/collision_ascii_frames.txt`.
 */
class BeamBeamWindowAnimation {
public:
    /**
     * @brief Open the frame file.
     *
     * @param outputPath Path of the frame file.
     * @param width Number of text columns of the view.
     * @pre Construct only on the output rank when visualization is requested.
     * Existing output is truncated; missing parent directories are created.
     * @throws OpalException If the output cannot be opened.
     */
    explicit BeamBeamWindowAnimation(
            const std::string& outputPath = "data/collision_ascii_frames.txt",
            std::size_t width             = 100);

    /**
     * @brief Draw one frame; every position is z in the element frame [m].
     *
     * @param sourceCentre Centre of the source.
     * @param sourceTail Smallest z of the source.
     * @param sourceHead Largest z of the source.
     * @param elementBegin Entrance of the element.
     * @param elementEnd Exit of the element.
     * @param interactionPoint The interaction point, the plane of the mirror.
     * @param mirrorOn Draw the mirror centre.
     * @throws OpalException If writing or flushing the frame file fails.
     */
    void render(
            double sourceCentre, double sourceTail, double sourceHead, double elementBegin,
            double elementEnd, double interactionPoint, bool mirrorOn);

private:
    /// The shown interval: the element and half its length on either side.
    std::pair<double, double> getDisplayRange(double elementBegin, double elementEnd) const;
    /// Test whether a longitudinal position lies inside the displayed interval.
    bool isInsideDisplay(double z, double displayMinZ, double displayMaxZ) const;
    /// Map a longitudinal coordinate to an ASCII column index.
    std::size_t mapToDisplayIndex(double z, double displayMinZ, double displayMaxZ) const;
    /// Write a short label such as `S`, `IP`, or `E` into a line buffer.
    void placeLabel(std::string& line, std::size_t pos, const std::string& label) const;
    /// Return true if a character cell may be overwritten by a marker.
    bool isMarkerBackground(char ch) const;
    /// Place a bunch marker into a line buffer while preserving nearby frame delimiters.
    void placeMarker(std::string& line, std::size_t idx, char marker) const;
    /// Render the dotted extent of the source shown above and below the axis.
    std::string renderMeshEnvelope(
            double sourceTail, double sourceHead, double elementBegin, double elementEnd) const;
    /// Render the axis with `S`, `IP`, `E`, the source and the mirror.
    std::string renderCenters(
            double sourceCentre, double sourceTail, double sourceHead, double elementBegin,
            double elementEnd, double interactionPoint, bool mirrorOn) const;
    /// Render the label line of the element ends and the interaction point.
    std::string renderLabels(double elementBegin, double elementEnd, double interactionPoint) const;
    /// Update the live terminal animation.
    void writeToTerminal(const std::vector<std::string>& lines);
    /// Append one frame to the frame file.
    void writeToFile(const std::vector<std::string>& lines);

    /// Output stream of the frame file.
    std::ofstream dump_m;
    /// Number of ASCII columns in the rendered view.
    std::size_t width_m;
    /// True until the first frame has been written to the terminal.
    bool firstFrame_m;
    /// Sequential frame identifier used in the frame file.
    std::size_t frameId_m;
    /// Number of terminal lines occupied by the previously rendered frame.
    std::size_t prevLineCount_m;
};

#endif
