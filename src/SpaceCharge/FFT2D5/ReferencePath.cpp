/**
 * @file ReferencePath.cpp
 * @brief Implements loading the FFT2D5 reference path and building its geometry on the host.
 */

#include "SpaceCharge/FFT2D5/ReferencePath.h"

#include "Utilities/OpalException.h"
#include "VectorMath.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>

namespace opalx::spacecharge {
    namespace {

        using Vector = ReferencePath::Vector;

        std::vector<Vector> readPoints(const std::string& filename) {
            if (filename.empty()) {
                throw OpalException(
                        "ReferencePath::load", "The FFT2D5 reference-path filename is empty.");
            }
            if (!std::filesystem::exists(filename)) {
                throw OpalException("ReferencePath::load", "File does not exist: " + filename);
            }
            std::ifstream file(filename);
            if (!file) {
                throw OpalException(
                        "ReferencePath::load", "Failed to open reference path: " + filename);
            }
            std::string line;
            std::getline(file, line);
            std::vector<Vector> points;
            while (std::getline(file, line)) {
                std::istringstream input(line);
                double s, rx, ry, rz, px, py, pz, ex, ey, ez, bx, by, bz, ke, time;
                input >> s >> rx >> ry >> rz >> px >> py >> pz >> ex >> ey >> ez >> bx >> by >> bz
                        >> ke >> time;
                if (input.fail()) {
                    throw OpalException("ReferencePath::load", "Failed to parse line: " + line);
                }
                points.emplace_back(rx, ry, rz);
            }
            return points;
        }

        std::size_t leafCount(std::size_t segments) {
            std::size_t leaves = 1;
            while (leaves < segments)
                leaves *= 2;
            return leaves;
        }

        /// Fills (d, d.d, |d|, S) per segment and returns the path length.
        template <class Data>
        double fillSegmentData(const Data& data, const std::vector<Vector>& points) {
            double length = 0.0;
            for (std::size_t i = 0; i + 1 < points.size(); ++i) {
                const Vector d = points[i + 1] - points[i];
                for (unsigned c = 0; c < 3; ++c)
                    data(i, c) = d[c];
                data(i, 3) = d.dot(d);
                data(i, 4) = euclidean_norm(d);
                data(i, 5) = length;
                length += data(i, 4);
            }
            return length;
        }

        template <class Bounds>
        void fillBounds(
                const Bounds& bounds, std::size_t leaves, const std::vector<Vector>& points) {
            constexpr double huge = std::numeric_limits<double>::max();
            for (std::size_t i = 0; i < leaves; ++i) {
                for (unsigned d = 0; d < 3; ++d) {
                    const bool used       = i + 1 < points.size();
                    bounds(leaves + i, d) = used ? std::min(points[i][d], points[i + 1][d]) : huge;
                    bounds(leaves + i, d + 3) =
                            used ? std::max(points[i][d], points[i + 1][d]) : -huge;
                }
            }
            for (std::size_t node = leaves - 1; node > 0; --node) {
                for (unsigned d = 0; d < 3; ++d) {
                    bounds(node, d) = std::min(bounds(2 * node, d), bounds(2 * node + 1, d));
                    bounds(node, d + 3) =
                            std::max(bounds(2 * node, d + 3), bounds(2 * node + 1, d + 3));
                }
            }
        }

    }  // namespace

    ReferencePath ReferencePath::load(const std::string& filename) {
        const std::vector<Vector> points = readPoints(filename);
        const auto tooShort              = [] {
            return OpalException(
                    "ReferencePath::load",
                    "FFT2D5 requires at least two distinct reference-path points.");
        };
        if (points.size() < 2) throw tooShort();
        ReferencePath path(points);
        if (!(path.length() > 0.0)) throw tooShort();
        return path;
    }

    ReferencePath::ReferencePath(const std::vector<Vector>& points)
        : points_m("FFT2D5ReferencePath", points.size()),
          segmentData_m("FFT2D5SegmentData", points.size() - 1),
          bounds_m("FFT2D5SegmentBounds", 2 * leafCount(points.size() - 1)),
          leaves_m(leafCount(points.size() - 1)) {
        auto hostPoints = Kokkos::create_mirror_view(points_m);
        auto data       = Kokkos::create_mirror_view(segmentData_m);
        auto bounds     = Kokkos::create_mirror_view(bounds_m);
        for (std::size_t i = 0; i < points.size(); ++i)
            hostPoints(i) = points[i];
        length_m = fillSegmentData(data, points);
        fillBounds(bounds, leaves_m, points);
        Kokkos::deep_copy(points_m, hostPoints);
        Kokkos::deep_copy(segmentData_m, data);
        Kokkos::deep_copy(bounds_m, bounds);
    }

    PathView ReferencePath::view() const {
        return {points_m, segmentData_m, bounds_m, points_m.extent(0) - 1, leaves_m, length_m};
    }

}  // namespace opalx::spacecharge
