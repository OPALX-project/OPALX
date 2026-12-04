/**
 * @file ReferencePath.h
 * @brief Reference path of FFT2D5: lab-frame polyline, segment data and a bounding-box tree.
 */

#ifndef OPALX_SPACE_CHARGE_FFT2D5_REFERENCE_PATH_H
#define OPALX_SPACE_CHARGE_FFT2D5_REFERENCE_PATH_H

#include "Ippl.h"

#include <Kokkos_Core.hpp>
#include <Kokkos_NumericTraits.hpp>

#include <cstddef>
#include <string>
#include <vector>

namespace opalx::spacecharge {

    /// Nearest-point projection of a lab position onto the path.
    struct PathProjection {
        ippl::Vector<double, 3> local;  ///< (x, y, s) [m]: binormal and normal offset, arc length.
        std::size_t segment;            ///< Nearest segment.
    };

    /**
     * @brief Device handle of the path geometry, copied by value into kernels.
     *
     * Segment i runs from point i to point i + 1, in the lab frame [m]. segmentData(i, 0..5) is
     * (d, d.d, |d|, S) with d = p(i + 1) - p(i) and S the arc length at p(i), summed in segment
     * order. bounds is a complete binary heap of axis-aligned boxes (columns 0..2 lower, 3..5
     * upper corner): node 1 is the root, node n has the children 2n and 2n + 1, and leaf
     * leaves + i holds segment i; leaves is the smallest power of two >= segments, and padded
     * leaves hold empty boxes.
     *
     * The local frame of segment i has the tangent t = d / |d|, the fixed normal n = (0, 1, 0)
     * and the binormal b = n x t; it is not orthonormal where t has a y component.
     */
    struct PathView {
        using Vector = ippl::Vector<double, 3>;

        Kokkos::View<const Vector*> points;
        Kokkos::View<const double* [6]> segmentData;
        Kokkos::View<const double* [6]> bounds;
        std::size_t segments = 0;
        std::size_t leaves   = 0;
        double length        = 0.0;

        /**
         * @brief Nearest point of the path to @p position [m, lab frame].
         *
         * Returns the exact nearest segment of an exhaustive scan, the lowest index on ties, and
         * the clamped fraction along it; @p seed (a previous result, or anything >= segments)
         * only speeds up the search. Zero-length segments are never selected.
         */
        KOKKOS_INLINE_FUNCTION PathProjection
        project(const Vector& position, std::size_t seed) const;

        KOKKOS_INLINE_FUNCTION Vector tangent(std::size_t segment) const {
            return Vector(segmentData(segment, 0), segmentData(segment, 1), segmentData(segment, 2))
                   / segmentData(segment, 4);
        }

    private:
        struct Candidate {
            double distance2    = Kokkos::Experimental::finite_max_v<double>;
            std::size_t segment = 0;
            double fraction     = 0.0;
            Vector closest      = Vector(0.0);
        };

        KOKKOS_INLINE_FUNCTION void evaluate(
                std::size_t i, const Vector& position, Candidate& best) const;
        KOKKOS_INLINE_FUNCTION double boxDistance2(std::size_t node, const Vector& position) const;
        KOKKOS_INLINE_FUNCTION double roundoffAllowance(const Vector& position) const;
        KOKKOS_INLINE_FUNCTION bool searchTree(const Vector& position, Candidate& best) const;
    };

    /**
     * @brief Path read from a text file, with its geometry built on the host.
     *
     * The file has one header line, then one line per point with 15 whitespace-separated
     * columns; columns 2 to 4 are the lab position [m], the others are read and ignored.
     * Nothing about the path changes after load().
     */
    class ReferencePath final {
    public:
        using Vector = ippl::Vector<double, 3>;
        using View   = Kokkos::View<Vector*>;

        /// @throws OpalException for a missing or unreadable file, or a path of zero length.
        [[nodiscard]] static ReferencePath load(const std::string& filename);

        ReferencePath(const ReferencePath&)            = delete;
        ReferencePath& operator=(const ReferencePath&) = delete;
        ReferencePath(ReferencePath&&)                 = default;
        ReferencePath& operator=(ReferencePath&&)      = default;

        [[nodiscard]] PathView view() const;
        [[nodiscard]] double length() const { return length_m; }
        [[nodiscard]] std::size_t pointCount() const { return points_m.extent(0); }

    private:
        explicit ReferencePath(const std::vector<Vector>& points);

        View points_m;
        Kokkos::View<double* [6]> segmentData_m;
        Kokkos::View<double* [6]> bounds_m;
        std::size_t leaves_m = 1;
        double length_m      = 0.0;
    };

    KOKKOS_INLINE_FUNCTION PathProjection
    PathView::project(const Vector& position, std::size_t seed) const {
        Candidate best;
        evaluate(seed < segments ? seed : 0, position, best);
        if (!searchTree(position, best)) {
            for (std::size_t i = 0; i < segments; ++i)
                evaluate(i, position, best);
        }
        const Vector t      = tangent(best.segment);
        const Vector n      = Vector(0.0, 1.0, 0.0);
        const Vector b      = ippl::cross(n, t);
        const Vector offset = position - best.closest;
        return {Vector(offset.dot(b), offset.dot(n),
                       segmentData(best.segment, 5) + best.fraction * segmentData(best.segment, 4)),
                best.segment};
    }

    /**
     * Depth-first search, nearer child first. A stack entry holds a node and the squared distance
     * to its box, computed when its parent pushed it (the root enters with 0), so that a node's
     * box is read once, by its parent. A child beyond the current bound is not pushed, and an
     * entry is pruned against the bound when popped. False if the 64-entry stack would overflow.
     */
    KOKKOS_INLINE_FUNCTION bool PathView::searchTree(
            const Vector& position, Candidate& best) const {
        const double allowance = roundoffAllowance(position);
        std::size_t nodes[64];
        double distances[64];
        unsigned top    = 0;
        const auto push = [&](std::size_t node, double distance2) {
            if (distance2 > best.distance2 + allowance) return;
            nodes[top]       = node;
            distances[top++] = distance2;
        };
        push(1, 0.0);
        while (top != 0) {
            --top;
            const std::size_t node = nodes[top];
            if (distances[top] > best.distance2 + allowance) continue;
            if (node >= leaves) {
                if (node - leaves < segments) evaluate(node - leaves, position, best);
                continue;
            }
            if (top + 2 > 64) return false;
            const std::size_t left = 2 * node, right = left + 1;
            const double toLeft  = boxDistance2(left, position);
            const double toRight = boxDistance2(right, position);
            if (toLeft <= toRight) {
                push(right, toRight);
                push(left, toLeft);
            } else {
                push(left, toLeft);
                push(right, toRight);
            }
        }
        return true;
    }

    KOKKOS_INLINE_FUNCTION void PathView::evaluate(
            std::size_t i, const Vector& position, Candidate& best) const {
        const double length2 = segmentData(i, 3);
        if (length2 <= 0.0) return;
        const Vector direction(segmentData(i, 0), segmentData(i, 1), segmentData(i, 2));
        const Vector start    = points(i);
        const double fraction = Kokkos::clamp(direction.dot(position - start) / length2, 0.0, 1.0);
        const Vector point    = start + fraction * direction;
        const Vector difference = position - point;
        const double distance2  = difference.dot(difference);
        if (distance2 < best.distance2 || (distance2 == best.distance2 && i < best.segment)) {
            best.segment   = i;
            best.fraction  = fraction;
            best.closest   = point;
            best.distance2 = distance2;
        }
    }

    KOKKOS_INLINE_FUNCTION double PathView::boxDistance2(
            std::size_t node, const Vector& position) const {
        double distance2 = 0.0;
        for (unsigned d = 0; d < 3; ++d) {
            const double gap = Kokkos::max(
                    0.0,
                    Kokkos::max(bounds(node, d) - position[d], position[d] - bounds(node, d + 3)));
            distance2 += gap * gap;
        }
        return distance2;
    }

    /**
     * Bound on the rounding of the computed squared distances, with L the largest absolute
     * coordinate of the position and the path: 256 eps L^2 + 256 min_normal. A box is pruned
     * only if its lower bound exceeds the incumbent by more; overflow never prunes.
     */
    KOKKOS_INLINE_FUNCTION double PathView::roundoffAllowance(const Vector& position) const {
        double scale = 0.0;
        for (unsigned d = 0; d < 3; ++d) {
            scale = Kokkos::max(scale, Kokkos::abs(position[d]));
            scale = Kokkos::max(scale, Kokkos::abs(bounds(1, d)));
            scale = Kokkos::max(scale, Kokkos::abs(bounds(1, d + 3)));
        }
        return 256 * Kokkos::Experimental::epsilon_v<double> * scale * scale
               + 256 * Kokkos::Experimental::norm_min_v<double>;
    }

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_FFT2D5_REFERENCE_PATH_H
