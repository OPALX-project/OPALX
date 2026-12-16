/**
 * @file FFT2D5Algorithm.cpp
 * @brief Implements the FFT2D5 solve: projection, deposit, slice fields and gather.
 */

#include "SpaceCharge/FFT2D5/FFT2D5Algorithm.h"

#include "Moments/BeamMoments.h"
#include "PartBunch/BunchStateHandler.h"
#include "Physics/Physics.h"
#include "SpaceCharge/FFT2D5/SlabMigration.h"
#include "SpaceCharge/FFT2D5/SliceKernels.h"
#include "Utilities/OpalException.h"
#include "VectorMath.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <string>
#include <utility>

namespace opalx::spacecharge {
    namespace {

        using Particles  = FFT2D5Algorithm::ParticleContainer;
        using Projection = FFT2D5Algorithm::Projection;
        using Vector     = FFT2D5Algorithm::Vector;

        enum Timer {
            Solve,
            Project,
            Migration,
            Scatter,
            LineDensityTimer,
            Poisson,
            Gather,
            Initialize
        };

        class ScopedTimer {
        public:
            explicit ScopedTimer(IpplTimings::TimerRef timer) : timer_m(timer) {
                IpplTimings::startTimer(timer_m);
            }
            ~ScopedTimer() { IpplTimings::stopTimer(timer_m); }
            ScopedTimer(const ScopedTimer&)            = delete;
            ScopedTimer& operator=(const ScopedTimer&) = delete;

        private:
            IpplTimings::TimerRef timer_m;
        };

        /// Same names and order on every rank: IPPL prints the timers collectively.
        std::array<IpplTimings::TimerRef, 8> registerTimers() {
            return {IpplTimings::getTimer("2D5 Solve"),
                    IpplTimings::getTimer("2D5 Project"),
                    IpplTimings::getTimer("2D5 Migration"),
                    IpplTimings::getTimer("2D5 Scatter"),
                    IpplTimings::getTimer("2D5 Line density"),
                    IpplTimings::getTimer("2D5 Poisson"),
                    IpplTimings::getTimer("2D5 Gather"),
                    IpplTimings::getTimer("2D5 Initialize")};
        }

        FFT2D5Config validated(FFT2D5Config config) {
            validateSpaceChargeConfig(SpaceChargeConfig(config));
            return config;
        }

        std::vector<Particles*> nonEmpty(std::span<Particles* const> particles) {
            if (particles.empty()
                || std::find(particles.begin(), particles.end(), nullptr) != particles.end()) {
                throw OpalException(
                        "FFT2D5Algorithm::FFT2D5Algorithm",
                        "FFT2D5 requires at least one particle container and no null container.");
            }
            return {particles.begin(), particles.end()};
        }

        std::shared_ptr<const BunchStateHandler> nonNull(
                std::shared_ptr<const BunchStateHandler> state) {
            if (state == nullptr)
                throw OpalException(
                        "FFT2D5Algorithm::FFT2D5Algorithm", "The bunch state handler is null.");
            return state;
        }

        int batchCapacity(const FFT2D5Config& config, const SliceGrid& grid) {
            return static_cast<int>(
                    std::min<std::size_t>(config.sliceBatchSize, grid.localSlices()));
        }

        /**
         * Writes the path coordinates and nearest segments of the valid particles, positions
         * mapped to the lab in registers. Returns the number of valid particles beyond an end of
         * an open path if @p tolerance is positive; @p wrapSeam maps s >= length to 0.
         */
        std::size_t projectContainer(
                const Particles& particles, const PathView& path, const Projection& cache,
                double tolerance, bool wrapSeam) {
            const auto positions       = particles.R.getView();
            const auto invalid         = particles.InvalidMask.getView();
            const RigidTransform toLab = particles.getToLabTrafo().rigid();
            const auto local           = cache.local;
            const auto segment         = cache.segment;
            std::size_t uncovered      = 0;
            Kokkos::parallel_reduce(
                    "FFT2D5::projectParticles", particles.getLocalNum(),
                    KOKKOS_LAMBDA(std::size_t n, std::size_t& count) {
                        if (invalid(n)) {
                            local(n)   = Vector(0.0);
                            segment(n) = path.segments;
                            return;
                        }
                        const Vector lab = toLab.pointTo(positions(n));
                        PathProjection p = path.project(lab, segment(n));
                        if (wrapSeam && p.local[2] >= path.length) p.local[2] = 0.0;
                        local(n)   = p.local;
                        segment(n) = p.segment;
                        if (!(tolerance > 0.0)) return;
                        const Vector t      = path.tangent(p.segment);
                        const double before = Vector(lab - path.points(0)).dot(t);
                        const double after  = Vector(lab - path.points(path.segments)).dot(t);
                        if ((p.local[2] <= tolerance && before < -tolerance)
                            || (p.local[2] >= path.length - tolerance && after > tolerance))
                            ++count;
                    },
                    uncovered);
            return uncovered;
        }

        /// Deposits q dt_i / @p denominator per valid particle inside the transverse box and
        /// flags the planes it writes.
        template <bool Longitudinal>
        void depositContainer(
                const Particles& particles, const Projection& cache, const SliceGrid& grid,
                double denominator) {
            const auto rho      = grid.chargeDensity().getView();
            const auto flags    = grid.chargedPlanes();
            const auto geometry = grid.geometry();
            const auto local    = cache.local;
            const auto invalid  = particles.InvalidMask.getView();
            const auto dt       = particles.dt.getView();
            const auto charges  = particles.getQView();
            const bool perParticle =
                    particles.getQMStorageMode() == Particles::QMStorageMode::Attributes;
            Kokkos::parallel_for(
                    "FFT2D5::depositCharge", particles.getLocalNum(), KOKKOS_LAMBDA(std::size_t n) {
                        CicStencil stencil;
                        if (invalid(n) || !cicStencil(geometry, local(n), stencil)) return;
                        const double q = perParticle ? charges(n) : charges(0);
                        depositWeight<Longitudinal>(rho, stencil, q * dt(n) / denominator);
                        markDepositPlanes<Longitudinal>(flags, stencil);
                    });
        }

        struct Beam {
            double coupling;  ///< g / (4 pi eps0) [m/F]
            double beta;
            double gamma;
        };

        /**
         * Writes E and B of the valid particles in their container's reference axes; invalid
         * particles get zero fields.
         */
        template <bool Longitudinal>
        void gatherContainer(
                Particles& particles, const Projection& cache, const PathView& path,
                const SliceGrid& grid, const LineDensity& lineDensity, const Beam& beam) {
            const auto field           = grid.electricField().getView();
            const auto geometry        = grid.geometry();
            const auto gradient        = lineDensity.gradient();
            const bool closed          = grid.closedRing();
            const auto local           = cache.local;
            const auto segment         = cache.segment;
            const auto invalid         = particles.InvalidMask.getView();
            const auto electric        = particles.E.getView();
            const auto magnetic        = particles.B.getView();
            const RigidTransform toLab = particles.getToLabTrafo().rigid();
            Kokkos::parallel_for(
                    "FFT2D5::gatherFields", particles.getLocalNum(), KOKKOS_LAMBDA(std::size_t n) {
                        if (invalid(n)) {
                            electric(n) = Vector(0.0);
                            magnetic(n) = Vector(0.0);
                            return;
                        }
                        CicStencil stencil;
                        Vector e(0.0);
                        if (cicStencil(geometry, local(n), stencil))
                            e = gatherField<Longitudinal>(field, stencil);
                        const Vector b(
                                -beam.beta * e[1] / Physics::c, beam.beta * e[0] / Physics::c, 0.0);
                        const double slope = sampleProfile<Longitudinal>(
                                gradient, geometry, local(n)[2], closed);
                        e[2]                  = -beam.coupling * slope / beam.gamma / beam.gamma;
                        const Vector t        = path.tangent(segment(n));
                        const Vector normal   = Vector(0.0, 1.0, 0.0);
                        const Vector binormal = ippl::cross(normal, t);
                        electric(n)           = toLab.vectorFrom(
                                Vector(e[0] * binormal + e[1] * normal + e[2] * t));
                        magnetic(n) = toLab.vectorFrom(
                                Vector(b[0] * binormal + b[1] * normal + b[2] * t));
                    });
        }

    }  // namespace

    FFT2D5Algorithm::Workspace::Workspace(const FFT2D5Config& config)
        : path(ReferencePath::load(config.referencePathFile)),
          grid(config, path.length()),
          lineDensity(grid, config.longitudinalFieldMode),
          poisson(grid.cells()[0], grid.cells()[1], grid.spacing()[0], grid.spacing()[1],
                  batchCapacity(config, grid)) {}

    FFT2D5Algorithm::FFT2D5Algorithm(
            FFT2D5Config config, std::span<ParticleContainer* const> particles,
            std::shared_ptr<const BunchStateHandler> bunchState)
        : config_m(validated(std::move(config))),
          particles_m(nonEmpty(particles)),
          bunchState_m(nonNull(std::move(bunchState))),
          coupling_m(LineDensity::coupling(config_m)),
          projections_m(particles_m.size()),
          timers_m(registerTimers()) {}

    void FFT2D5Algorithm::initialize() {
        if (initialized()) return;
        ScopedTimer timer(timers_m[Initialize]);
        workspace_m       = std::make_unique<Workspace>(config_m);
        const auto& cells = workspace_m->grid.cells();
        Inform m("FFT2D5Algorithm");
        m << (config_m.closedRing ? "closed" : "open") << " reference path of "
          << workspace_m->path.length() << " m in " << workspace_m->path.view().segments
          << " segments, grid " << cells[0] << " x " << cells[1] << " x " << cells[2]
          << " cells, --2D5BatchSize " << config_m.sliceBatchSize << endl;
    }

    FFT2D5Algorithm::Workspace& FFT2D5Algorithm::workspace() const {
        if (!workspace_m) {
            throw OpalException("FFT2D5Algorithm::workspace", "FFT2D5 has not been initialized.");
        }
        return *workspace_m;
    }

    SpaceChargeSolveResult FFT2D5Algorithm::solve(const SpaceChargeSolveContext& context) {
        if (context.trackingActive().size() != particles_m.size()) {
            throw OpalException(
                    "FFT2D5Algorithm::solve", "The container activity set has the wrong size.");
        }
        if (bunchState_m->fixedCartesianDomain().has_value()) {
            throw OpalException(
                    "FFT2D5Algorithm::solve", "FFT2D5 does not support a fixed Cartesian domain.");
        }
        initialize();
        ScopedTimer timer(timers_m[Solve]);
        projectParticles(context);
        depositCharge(context);
        solveFields();
        gatherFields(context);
        // One backend solve per charged slice, summed over ranks, as the tracker reports it.
        SpaceChargeSolveResult result;
        result.backendSolves = static_cast<std::size_t>(workspace().grid.solvedSlices());
        if (ippl::Comm->size() > 1) {
            const std::size_t local = result.backendSolves;
            ippl::Comm->allreduce(local, result.backendSolves, 1, std::plus<std::size_t>());
        }
        return result;
    }

    void FFT2D5Algorithm::projectParticles(const SpaceChargeSolveContext& context) {
        {
            ScopedTimer timer(timers_m[Project]);
            projectActive(context, false);
        }
        if (ippl::Comm->size() == 1) return;
        {
            ScopedTimer timer(timers_m[Migration]);
            for (std::size_t c = 0; c < particles_m.size(); ++c)
                if (context.trackingActive()[c])
                    migrateToSlabs(*particles_m[c], projections_m[c].local, workspace().grid);
        }
        ScopedTimer timer(timers_m[Project]);
        projectActive(context, true);
    }

    void FFT2D5Algorithm::projectActive(
            const SpaceChargeSolveContext& context, bool afterMigration) {
        const PathView path  = workspace().path.view();
        const bool checkEnds = !config_m.closedRing && !afterMigration;
        const double tolerance =
                checkEnds ? 64 * std::numeric_limits<double>::epsilon() * std::max(1.0, path.length)
                          : 0.0;
        std::size_t uncovered = 0;
        for (std::size_t c = 0; c < particles_m.size(); ++c) {
            if (!context.trackingActive()[c]) continue;
            reserveProjection(c);
            uncovered += projectContainer(
                    *particles_m[c], path, projections_m[c], tolerance,
                    afterMigration && config_m.closedRing);
        }
        if (!checkEnds) return;
        if (ippl::Comm->size() > 1) ippl::Comm->allreduce(uncovered, 1, std::plus<std::size_t>());
        if (uncovered != 0) {
            throw OpalException(
                    "FFT2D5Algorithm::projectParticles",
                    "Open reference path does not cover " + std::to_string(uncovered)
                            + " active particle(s). Extend REFPATHFNAME to cover the full bunch "
                              "throughout tracking; endpoint clamping would pile up charge.");
        }
    }

    void FFT2D5Algorithm::reserveProjection(std::size_t index) {
        const std::size_t count = particles_m[index]->getLocalNum();
        Projection& cache       = projections_m[index];
        if (cache.local.extent(0) >= count) return;
        const std::size_t capacity = count + count / 4;
        cache.local                = Kokkos::View<Vector*>("FFT2D5::projectedLocal", capacity);
        cache.segment = Kokkos::View<std::size_t*>("FFT2D5::projectedSegment", capacity);
        Kokkos::deep_copy(cache.segment, workspace().path.view().segments);
    }

    void FFT2D5Algorithm::depositCharge(const SpaceChargeSolveContext& context) {
        ScopedTimer timer(timers_m[Scatter]);
        SliceGrid& sliceGrid     = workspace().grid;
        const auto& h            = sliceGrid.spacing();
        const double denominator = context.stepState().timeStep * (1.0 * h[0] * h[1] * h[2]);
        if (!std::isfinite(denominator) || denominator == 0.0) {
            throw OpalException(
                    "FFT2D5Algorithm::depositCharge",
                    "FFT2D5 deposition requires a finite nonzero time step and cell volume.");
        }
        sliceGrid.clear();
        for (std::size_t c = 0; c < particles_m.size(); ++c) {
            if (!context.trackingActive()[c]) continue;
            const Particles& particles = *particles_m[c];
            if (particles.getTotalNum() > 0 && particles.getChargePerParticle() == 0.0) {
                throw OpalException(
                        "FFT2D5Algorithm::depositCharge",
                        "Per-particle charge is zero for an active FFT2D5 container.");
            }
            if (config_m.scatterLongitudinally)
                depositContainer<true>(particles, projections_m[c], sliceGrid, denominator);
            else
                depositContainer<false>(particles, projections_m[c], sliceGrid, denominator);
        }
    }

    void FFT2D5Algorithm::solveFields() {
        Workspace& ws = workspace();
        {
            ScopedTimer timer(timers_m[LineDensityTimer]);
            ws.lineDensity.update(ws.grid);
        }
        ScopedTimer timer(timers_m[Poisson]);
        ws.grid.foldOrExchangeChargeHalos();
        ws.grid.solveTransverse(ws.poisson, 1 / Physics::epsilon_0);
        ws.grid.fillFieldGhosts();
    }

    void FFT2D5Algorithm::gatherFields(const SpaceChargeSolveContext& context) {
        ScopedTimer timer(timers_m[Gather]);
        const Workspace& ws = workspace();
        const PathView path = ws.path.view();
        for (std::size_t c = 0; c < particles_m.size(); ++c) {
            if (!context.trackingActive()[c]) continue;
            const Vector meanP =
                    moments::compute(*particles_m[c], moments::Moment::MeanMomentum).meanP();
            const double p     = euclidean_norm(meanP);
            const double gamma = std::sqrt(1.0 + p * p);
            const Beam beam{coupling_m, p / gamma, gamma};
            if (config_m.scatterLongitudinally)
                gatherContainer<true>(
                        *particles_m[c], projections_m[c], path, ws.grid, ws.lineDensity, beam);
            else
                gatherContainer<false>(
                        *particles_m[c], projections_m[c], path, ws.grid, ws.lineDensity, beam);
        }
    }

}  // namespace opalx::spacecharge
