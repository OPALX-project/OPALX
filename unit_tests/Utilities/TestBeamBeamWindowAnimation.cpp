/**
 * @file TestBeamBeamWindowAnimation.cpp
 * @brief The text animation of a BEAMBEAM crossing: its output file and the frame drawn for a
 *        known bunch extent.
 */
#include <gtest/gtest.h>

#include "Utilities/BeamBeamWindowAnimation.h"
#include "Utilities/OpalException.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>

namespace {
    /// A directory of its own, removed at the end of the test.
    struct ScratchDirectory {
        std::filesystem::path path;
        ScratchDirectory() {
            char pattern[] = "animation-output-XXXXXX";
            if (const char* made = mkdtemp(pattern)) path = made;
        }
        ~ScratchDirectory() {
            std::error_code error;
            std::filesystem::remove_all(path, error);
        }
    };

    std::string contentOf(const std::filesystem::path& file) {
        std::ifstream input(file);
        return {std::istreambuf_iterator<char>(input), {}};
    }
}  // namespace

TEST(BeamBeamWindowAnimationTest, AnimationCreatesParentAndReportsOpenFailure) {
    ScratchDirectory directory;
    ASSERT_FALSE(directory.path.empty());
    const auto frames = directory.path / "nested" / "frames.txt";
    {
        BeamBeamWindowAnimation animation(frames.string());
        animation.render(0.0, -0.01, 0.01, -0.01, 0.01, 0.0, true, true);
    }
    EXPECT_NE(contentOf(frames).find("FRAME 0"), std::string::npos);
    // A regular file cannot serve as the parent of another output file.
    EXPECT_THROW(BeamBeamWindowAnimation((frames / "child.txt").string()), OpalException);
}

// An element from 0 to 16 mm with the IP at 8 mm, shown from -8 mm to 24 mm in 21 columns (1.6 mm
// per column); the source from 3 to 5 mm, its centre at 4 mm, the mirror centre at 12 mm.
TEST(BeamBeamWindowAnimationTest, FrameOfAKnownExtent) {
    ScratchDirectory directory;
    ASSERT_FALSE(directory.path.empty());
    const auto frames = directory.path / "frames.txt";
    std::ostringstream terminal;
    std::streambuf* const previous = std::cout.rdbuf(terminal.rdbuf());
    {
        BeamBeamWindowAnimation animation(frames.string(), 21);
        animation.render(4e-3, 3e-3, 5e-3, 0.0, 16e-3, 8e-3, true, false);
        animation.render(4e-3, 3e-3, 5e-3, 0.0, 16e-3, 8e-3, false, false);
    }
    std::cout.rdbuf(previous);

    const std::string envelope = "       ..            ";
    const std::string labels   = "     S    IP   E     ";
    const std::string first    = envelope + "\n[----[-.*-|--+-]----]\n" + envelope + "\n" + labels;
    const std::string second   = envelope + "\n[----[-.*-|----]----]\n" + envelope + "\n" + labels;
    EXPECT_EQ(contentOf(frames), "FRAME 0\n" + first + "\n\nFRAME 1\n" + second + "\n\n");
    // The terminal gets the first frame as it is and redraws the following ones in place.
    EXPECT_EQ(terminal.str().rfind(first, 0), 0u);
    EXPECT_NE(terminal.str().find("\033[1A"), std::string::npos);
}
