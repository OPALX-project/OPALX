#include <gtest/gtest.h>

#include "../TemporaryDirectory.h"
#include "Physics/Physics.h"
#include "SpaceCharge/FFT2D5/ReferencePath.h"
#include "Utilities/OpalException.h"
#include "VectorMath.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <vector>

namespace opalx::spacecharge {
    namespace {

        using Vector    = ReferencePath::Vector;
        using Vectors   = Kokkos::View<Vector*>;
        using Indices   = Kokkos::View<std::size_t*>;
        using Distances = Kokkos::View<double*>;

        // Kernel launch sites are free functions: CUDA cannot launch lambdas from a TestBody.
        void projectAll(PathView path, Vectors positions, Indices seeds, Vectors local) {
            Kokkos::parallel_for(
                    "projectAll", positions.extent(0), KOKKOS_LAMBDA(std::size_t n) {
                        const PathProjection projection = path.project(positions(n), seeds(n));
                        local(n)                        = projection.local;
                        seeds(n)                        = projection.segment;
                    });
        }

        /**
         * Exhaustive scan of the points alone, without the segment data and the tree: the
         * smallest squared distance to a segment, and the squared distance and local coordinates
         * of the segment @p chosen by the search (infinite and NaN if it is not a segment of
         * nonzero length).
         */
        void projectExhaustively(
                PathView path, Vectors positions, Indices chosen, Distances nearest,
                Distances distances, Vectors local) {
            const auto ref = path.points;
            Kokkos::parallel_for(
                    "projectExhaustively", positions.extent(0), KOKKOS_LAMBDA(std::size_t n) {
                        const Vector r = positions(n);
                        double best    = Kokkos::Experimental::infinity_v<double>;
                        double prefix  = 0.;
                        distances(n)   = Kokkos::Experimental::infinity_v<double>;
                        // A local copy: the Vector constructor takes a reference, and nvcc
                        // cannot bind one to the host constant.
                        const double nan = Kokkos::Experimental::quiet_NaN_v<double>;
                        local(n)         = Vector(nan);
                        for (std::size_t i = 0; i + 1 < ref.extent(0); ++i) {
                            const Vector d       = ref(i + 1) - ref(i);
                            const double length2 = d.dot(d);
                            const double length  = euclidean_norm(d);
                            if (length2 > 0.) {
                                const double u = Kokkos::clamp(d.dot(r - ref(i)) / length2, 0., 1.);
                                const Vector offset   = r - (ref(i) + u * d);
                                const double distance = offset.dot(offset);
                                best                  = Kokkos::min(best, distance);
                                if (i == chosen(n)) {
                                    const Vector normal(0., 1., 0.);
                                    const Vector binormal = ippl::cross(normal, Vector(d / length));
                                    distances(n)          = distance;
                                    local(n) =
                                            Vector(offset.dot(binormal), offset.dot(normal),
                                                   prefix + u * length);
                                }
                            }
                            prefix += length;
                        }
                        nearest(n) = best;
                    });
        }

        bool same(const Vector& a, const Vector& b) {
            return a[0] == b[0] && a[1] == b[1] && a[2] == b[2];
        }

        struct Projections {
            std::vector<std::size_t> segments;
            std::vector<Vector> local;
        };

        Projections toHost(const Indices& segments, const Vectors& local) {
            const auto s = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), segments);
            const auto l = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), local);
            return {std::vector<std::size_t>(s.data(), s.data() + s.extent(0)),
                    std::vector<Vector>(l.data(), l.data() + l.extent(0))};
        }

        Vectors toDevice(const std::vector<Vector>& values) {
            Vectors view("positions", values.size());
            auto host = Kokkos::create_mirror_view(view);
            for (std::size_t n = 0; n < values.size(); ++n)
                host(n) = values[n];
            Kokkos::deep_copy(view, host);
            return view;
        }

        class ReferencePathTest : public ::testing::Test {
        protected:
            static void SetUpTestSuite() {
                int argc    = 0;
                char** argv = nullptr;
                ippl::initialize(argc, argv);
            }
            static void TearDownTestSuite() { ippl::finalize(); }

            void SetUp() override {
                file_m = directory_m.create("opalx-reference-path", ippl::Comm->getCommunicator())
                         / "path.dat";
            }

            ReferencePath load(const std::vector<Vector>& points, bool dropTime = false) const {
                ippl::Comm->barrier();  // every rank has read the previous file
                if (ippl::Comm->rank() == 0) {
                    std::ofstream path(file_m);
                    path << std::setprecision(17) << "s rx ry rz px py pz ex ey ez bx by bz ke t\n";
                    for (const auto& p : points)
                        path << "0 " << p[0] << " " << p[1] << " " << p[2]
                             << (dropTime ? " 0 0 1 0 0 0 0 0 0 0\n" : " 0 0 1 0 0 0 0 0 0 0 0\n");
                }
                ippl::Comm->barrier();
                return ReferencePath::load(file_m.string());
            }

            /**
             * Projects with seeds carried over from the previous call and checks the search
             * against the exhaustive scan: the chosen segment is a nearest one and its local
             * coordinates agree. The two kernels round differently (the scan does not read the
             * segment data built on the host, and GPU compilers contract a * b + c into FMAs
             * differently in each), so both hold to rounding and a near tie may go either way.
             * The bounds take L as the largest absolute coordinate of the probe and the path:
             * the distance allowance of PathView::searchTree, 16 eps L for each coordinate, and
             * one more eps times the path length per segment summed into s.
             */
            void expectOracle(const ReferencePath& path, const std::vector<Vector>& probes) {
                const auto view      = path.view();
                const auto positions = toDevice(probes);
                if (seeds_m.extent(0) != probes.size()) {
                    seeds_m = Indices("seeds", probes.size());
                    Kokkos::deep_copy(seeds_m, view.segments);
                }
                Vectors local("local", probes.size()), expectedLocal("expected", probes.size());
                Distances nearest("nearest", probes.size()), distances("distances", probes.size());
                projectAll(view, positions, seeds_m, local);
                projectExhaustively(view, positions, seeds_m, nearest, distances, expectedLocal);
                last_m              = toHost(seeds_m, local);  // valid even if a check fails
                const auto expected = toHost(seeds_m, expectedLocal);
                const auto nearestDistance =
                        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), nearest);
                const auto chosenDistance =
                        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), distances);
                const auto points =
                        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), view.points);
                double pathScale = 0.;
                for (std::size_t i = 0; i < points.extent(0); ++i)
                    for (unsigned d = 0; d < 3; ++d)
                        pathScale = std::max(pathScale, std::abs(points(i)[d]));
                constexpr double eps = std::numeric_limits<double>::epsilon();
                const double sum     = eps * path.length() * double(view.segments);
                for (std::size_t n = 0; n < probes.size(); ++n) {
                    double scale = pathScale;
                    for (unsigned d = 0; d < 3; ++d)
                        scale = std::max(scale, std::abs(probes[n][d]));
                    const double allowance =
                            256 * eps * scale * scale + 256 * std::numeric_limits<double>::min();
                    ASSERT_LE(chosenDistance(n), nearestDistance(n) + allowance)
                            << n << ": segment " << last_m.segments[n] << " is not a nearest one";
                    for (unsigned d = 0; d < 3; ++d)
                        ASSERT_NEAR(
                                last_m.local[n][d], expected.local[n][d],
                                16 * eps * scale + (d == 2 ? sum : 0.))
                                << n << " " << d;
                }
            }

            Projections projectOnce(const ReferencePath& path, const std::vector<Vector>& probes) {
                seeds_m = Indices();
                expectOracle(path, probes);
                return last_m;
            }

            opalx::test::TemporaryDirectory directory_m;
            std::filesystem::path file_m;
            Indices seeds_m;
            Projections last_m;
        };

        std::vector<Vector> scenarioPoints(unsigned scenario, double scale, const Vector& shift) {
            if (scenario == 5)
                return {Vector(0, 0, 0), Vector(0, 0, 1), Vector(1, 0, 1), Vector(1, 0, 0),
                        Vector(0, 0, 0), Vector(0, 0, 1), Vector(0, 0, 1), Vector(0, 0, 0)};
            const unsigned intervals = (scenario == 0 || scenario == 6) ? 1
                                       : scenario == 7                  ? 2606
                                                                        : 257;
            std::vector<Vector> points;
            for (unsigned i = 0; i <= intervals; ++i) {
                const double angle = 2 * Physics::pi * i / intervals;
                points.push_back(shift + scale * Vector(std::sin(angle), 0., std::sin(2 * angle)));
            }
            if (intervals == 1)
                points[1] = shift + scale * Vector(0, 0, 1);
            else
                points.insert(points.begin() + 80, points[79]);
            return points;
        }

        TEST_F(ReferencePathTest, ProjectionMatchesExhaustiveScan) {
            // Self-intersections, non-power-of-two leaf counts, repeated vertices, large
            // translations, tiny and large scales, and equally near segments.
            for (unsigned scenario = 0; scenario < 8; ++scenario) {
                SCOPED_TRACE(scenario);
                const double scale = scenario == 3   ? 1e-140
                                     : scenario == 4 ? 1e140
                                     : scenario == 6 ? 1e-160
                                                     : 1.;
                const Vector shift = scenario == 2 ? Vector(1e8, -1e8, 1e8) : Vector(0.);
                const auto points  = scenarioPoints(scenario, scale, shift);
                const auto path    = load(points);
                seeds_m            = Indices();
                for (unsigned repeat = 0; repeat < 3; ++repeat) {
                    // Each repeat moves and reorders the probes, so the seeds are stale.
                    std::vector<Vector> probes(2048 + 8 * scenario);
                    for (std::size_t n = 0; n < probes.size(); ++n) {
                        const std::size_t i = (n * 7919 + repeat * 104729) % 104729;
                        probes[n]           = shift
                                    + scale
                                              * Vector(
                                                      2.4 * double(i % 997) / 996. - 1.2,
                                                      0.1 * double(i % 89) / 88. - 0.05,
                                                      2.4 * double(i % 991) / 990. - 1.2);
                    }
                    probes[0] = points[0];
                    probes[1] = points[1];
                    probes[2] = probes[3] = (points[0] + points[1]) * 0.5;
                    probes[3][0] =
                            std::nextafter(probes[3][0], std::numeric_limits<double>::infinity());
                    expectOracle(path, probes);
                    if (scenario == 5) EXPECT_EQ(last_m.segments[2], 0u);
                }
            }
        }

        TEST_F(ReferencePathTest, LargePathsHaveOrderedPrefixesAndExactBoxes) {
            for (std::size_t segments : {32768u, 32769u}) {
                SCOPED_TRACE(segments);
                std::vector<Vector> points;
                for (std::size_t i = 0; i <= segments; ++i) {
                    const double angle = 2 * Physics::pi * i / segments;
                    points.push_back(
                            i > 0 && i % 101 == 0
                                    ? points.back()
                                    : Vector(.25 * std::sin(angle), 0., .25 * std::cos(angle)));
                }
                const auto path = load(points);
                const auto view = path.view();
                const auto data =
                        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), view.segmentData);
                const auto bounds =
                        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), view.bounds);
                ASSERT_EQ(view.segments, segments);
                ASSERT_EQ(view.leaves, segments == 32768u ? 32768u : 65536u);
                double prefix = 0.0;
                for (std::size_t i = 0; i < segments; ++i) {
                    const Vector d = points[i + 1] - points[i];
                    for (unsigned c = 0; c < 3; ++c)
                        ASSERT_EQ(data(i, c), d[c]);
                    // Independent evaluations may contract floating-point operations differently.
                    ASSERT_DOUBLE_EQ(data(i, 3), d.dot(d));
                    ASSERT_DOUBLE_EQ(data(i, 4), euclidean_norm(d));
                    ASSERT_EQ(data(i, 5), prefix);
                    prefix += data(i, 4);
                }
                EXPECT_EQ(path.length(), prefix);
                for (std::size_t node = 2 * view.leaves - 1; node > 0; --node)
                    for (unsigned d = 0; d < 3; ++d) {
                        const bool leaf     = node >= view.leaves;
                        const std::size_t i = node - view.leaves;
                        const double lower =
                                !leaf ? std::min(bounds(2 * node, d), bounds(2 * node + 1, d))
                                : i < segments ? std::min(points[i][d], points[i + 1][d])
                                               : std::numeric_limits<double>::max();
                        const double upper = !leaf ? std::max(
                                                             bounds(2 * node, d + 3),
                                                             bounds(2 * node + 1, d + 3))
                                             : i < segments
                                                     ? std::max(points[i][d], points[i + 1][d])
                                                     : -std::numeric_limits<double>::max();
                        ASSERT_EQ(bounds(node, d), lower) << node;
                        ASSERT_EQ(bounds(node, d + 3), upper) << node;
                    }
                std::vector<Vector> probes;
                for (int n = 0; n < 512; ++n)
                    probes.emplace_back(
                            0.3 * std::sin(0.37 * n), 0.01 * std::cos(n), 0.3 * std::cos(0.53 * n));
                expectOracle(path, probes);
            }
        }

        TEST_F(ReferencePathTest, HandComputedCoordinatesOnLinesCornersAndAnArc) {
            const double r = 1 / std::sqrt(2.0);
            auto local     = projectOnce(load({{0, 0, 0}, {0, 0, 1}}), {{0.3, -0.2, 0.4}}).local[0];
            EXPECT_TRUE(same(local, Vector(0.3, -0.2, 0.4)));
            for (const auto& points : std::vector<std::vector<Vector>>{
                         {{0, 0, 0}, {0, 0, 1}, {1, 0, 2}},
                         {{0, 0, 0}, {0, 0, 0}, {0, 0, 1}, {1, 0, 2}}}) {
                local = projectOnce(load(points), {{0, 0, 2}}).local[0];
                EXPECT_NEAR(local[0], -r, 1e-15);
                EXPECT_EQ(local[1], 0.0);
                EXPECT_NEAR(local[2], 1 + r, 1e-15);
            }
            local = projectOnce(load({{0, 0, 0}, {0, 0, 1}, {1, 0, 2}, {0, 0, 3}}), {{2, 0, 2}})
                            .local[0];
            EXPECT_NEAR(local[0], r, 1e-15);
            EXPECT_NEAR(local[2], 1 + 2 * r, 1e-15);
            // Quarter circle of radius 1 bending from +z towards +x; probes outside each chord.
            constexpr int n        = 8;
            constexpr double delta = 0.01, eta = 0.003, step = Physics::pi / 2 / n;
            const double chord = 2 * std::sin(step / 2);
            std::vector<Vector> arc, probes;
            for (int k = 0; k <= n; ++k)
                arc.emplace_back(1 - std::cos(k * step), 0, std::sin(k * step));
            for (int k = 0; k < n; ++k) {
                const double phi = (k + 0.5) * step;
                probes.push_back(
                        (arc[k] + arc[k + 1]) * 0.5
                        + Vector(-delta * std::cos(phi), eta, delta * std::sin(phi)));
            }
            const auto projections = projectOnce(load(arc), probes);
            for (int k = 0; k < n; ++k) {
                EXPECT_EQ(projections.segments[k], std::size_t(k));
                EXPECT_NEAR(projections.local[k][0], -delta, 1e-14);
                EXPECT_NEAR(projections.local[k][1], eta, 1e-14);
                EXPECT_NEAR(projections.local[k][2], (k + 0.5) * chord, 1e-14);
            }
        }

        TEST_F(ReferencePathTest, FileErrorsAndPointAccess) {
            EXPECT_THROW((void)ReferencePath::load(""), OpalException);
            EXPECT_THROW(
                    (void)ReferencePath::load((file_m.parent_path() / "missing").string()),
                    OpalException);
            EXPECT_THROW((void)load({{0, 0, 0}, {0, 0, 1}}, true), OpalException);
            EXPECT_THROW((void)load({}), OpalException);
            EXPECT_THROW((void)load({{0, 0, 0}}), OpalException);
            EXPECT_THROW((void)load({{0, 0, 1}, {0, 0, 1}, {0, 0, 1}}), OpalException);
            const std::vector<Vector> points{{0, 0, 0}, {0, 0, 1}, {1, 0, 2}, {0, 0, 3}};
            const auto path = load(points);
            EXPECT_EQ(path.pointCount(), 4u);
            EXPECT_DOUBLE_EQ(path.length(), 1 + 2 * std::sqrt(2.0));
            const auto stored =
                    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), path.view().points);
            for (std::size_t i = 0; i < points.size(); ++i)
                EXPECT_TRUE(same(stored(i), points[i]));
        }

    }  // namespace
}  // namespace opalx::spacecharge
