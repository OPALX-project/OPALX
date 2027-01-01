/**
 * @file AxisymmetricRZAlgorithm.cpp
 * @brief Deposit signed charge, solve distributed targets and gather self-fields.
 * @see \ref axisymmetric_rz_solver
 */

#include "SpaceCharge/AxisymmetricRZ/AxisymmetricRZAlgorithm.h"

#include "FieldLayout/FieldLayout.h"
#include "Physics/Physics.h"
#include "SpaceCharge/SpaceChargeFrames.h"
#include "Utilities/OpalException.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <optional>
#include <utility>

namespace opalx::spacecharge {
    namespace {
        /// Components packed per cell in the order \f$E_r,E_z,B_\phi\f$ in the lab frame.
        constexpr std::size_t fieldComponents = 3;

        /// Adjacent cell indices and the fraction assigned to the upper cell.
        struct LinearWeights {
            std::size_t lower;
            std::size_t upper;
            double upperWeight;
        };

        /**
         * @brief Find linear weights relative to the cell centers.
         * @param position Coordinate from the lower grid edge, in units of the cell spacing.
         * @param cells Positive number of cells in the dimension.
         * @return Clamped cell indices and weights that preserve the deposited charge at faces.
         */
        KOKKOS_INLINE_FUNCTION LinearWeights cellWeights(double position, std::size_t cells) {
            const double centerIndex =
                    Kokkos::max(0.0, Kokkos::min(position - 0.5, static_cast<double>(cells - 1)));
            const auto lower = static_cast<std::size_t>(centerIndex);
            return {lower, Kokkos::min(lower + 1, cells - 1), centerIndex - lower};
        }

        KOKKOS_INLINE_FUNCTION void depositCharge(
                const Kokkos::View<double*>& mesh, const LinearWeights& radial,
                const LinearWeights& axial, std::size_t nr, double q) {
            const double lowerZCharge = (1.0 - axial.upperWeight) * q;
            const double upperZCharge = axial.upperWeight * q;
            Kokkos::atomic_add(
                    &mesh(axial.lower * nr + radial.lower),
                    (1.0 - radial.upperWeight) * lowerZCharge);
            Kokkos::atomic_add(
                    &mesh(axial.lower * nr + radial.upper), radial.upperWeight * lowerZCharge);
            Kokkos::atomic_add(
                    &mesh(axial.upper * nr + radial.lower),
                    (1.0 - radial.upperWeight) * upperZCharge);
            Kokkos::atomic_add(
                    &mesh(axial.upper * nr + radial.upper), radial.upperWeight * upperZCharge);
        }

        /**
         * @brief Weight a source by the fraction of the step for which it is present.
         * @param particleDt Particle step duration [s].
         * @param fullDt Tracker step duration [s].
         * @param emitting True to apply fractional weighting, false to use unit weight.
         * @pre @p fullDt is positive when @p emitting is true.
         */
        KOKKOS_INLINE_FUNCTION double chargeWeight(
                double particleDt, double fullDt, bool emitting) {
            return emitting ? Kokkos::max(0.0, Kokkos::min(1.0, particleDt / fullDt)) : 1.0;
        }

        // NVCC requires an accessible enclosing function for extended Kokkos lambdas.
        void reduceBunchMoments(
                SpaceChargeParticleContainer& particles, RigidTransform frame, double zOrigin,
                double (&sums)[5]) {
            const auto pos     = particles.R.getView();
            const auto charge  = particles.getQView();
            const auto invalid = particles.InvalidMask.getView();
            const bool perParticleCharge =
                    particles.getQMStorageMode()
                    == SpaceChargeParticleContainer::QMStorageMode::Attributes;
            Kokkos::parallel_reduce(
                    "AxisymmetricRZ reuse moments", particles.getLocalNum(),
                    KOKKOS_LAMBDA(
                            std::size_t i, double& population, double& signedCharge, double& zSum,
                            double& zSecond, double& rSecond) {
                        if (invalid(i)) return;
                        const auto p   = frame.pointTo(pos(i));
                        const double q = charge(perParticleCharge ? i : 0);
                        const double w = Kokkos::abs(q);
                        const double z = p[2] - zOrigin;
                        population += 1.0;
                        signedCharge += q;
                        zSum += w * z;
                        zSecond += w * z * z;
                        rSecond += w * (p[0] * p[0] + p[1] * p[1]);
                    },
                    Kokkos::Sum<double>(sums[0]), Kokkos::Sum<double>(sums[1]),
                    Kokkos::Sum<double>(sums[2]), Kokkos::Sum<double>(sums[3]),
                    Kokkos::Sum<double>(sums[4]));
        }

        void depositBunchProfile(
                SpaceChargeParticleContainer& particles, const Kokkos::View<double*>& profile,
                RigidTransform frame, double dr, double dz, double lowerZ, std::size_t nr,
                std::size_t nz) {
            const auto pos     = particles.R.getView();
            const auto charge  = particles.getQView();
            const auto invalid = particles.InvalidMask.getView();
            const bool perParticleCharge =
                    particles.getQMStorageMode()
                    == SpaceChargeParticleContainer::QMStorageMode::Attributes;
            Kokkos::deep_copy(profile, 0.0);
            Kokkos::parallel_for(
                    "AxisymmetricRZ reuse profile", particles.getLocalNum(),
                    KOKKOS_LAMBDA(std::size_t i) {
                        if (invalid(i)) return;
                        const auto p      = frame.pointTo(pos(i));
                        const auto radial = cellWeights(Kokkos::hypot(p[0], p[1]) / dr, nr);
                        const auto axial  = cellWeights((p[2] - lowerZ) / dz, nz);
                        depositCharge(
                                profile, radial, axial, nr, charge(perParticleCharge ? i : 0));
                    });
        }

        struct GatherGrid {
            std::size_t nr;
            std::size_t nz;
            double dr;
            double dz;
            double lowerZ;
            std::optional<double> cathodeZ;
        };

        void gatherLabFields(
                SpaceChargeParticleContainer& particles, const Kokkos::View<double*>& fields,
                RigidTransform frame, const GatherGrid& grid, double radialScale, double axialScale,
                std::optional<double> betaOverC) {
            const auto pos              = particles.R.getView();
            const auto invalid          = particles.InvalidMask.getView();
            const auto nr               = grid.nr;
            const auto nz               = grid.nz;
            const double dr             = grid.dr;
            const double dz             = grid.dz;
            const double lowerZ         = grid.lowerZ;
            const bool deriveBphi       = betaOverC.has_value();
            const double magneticFactor = betaOverC.value_or(0.0);

            // Find the closest axial cell center strictly on each side of R0Z. At a
            // grid edge only one side may have samples, so use the closest cell there.
            const bool images       = grid.cathodeZ.has_value();
            const double cathodeZ   = grid.cathodeZ.value_or(lowerZ);
            const double planeIndex = (cathodeZ - lowerZ) / dz - 0.5;
            const double lastIndex  = static_cast<double>(nz - 1);
            const double lowerIndex = std::clamp(std::ceil(planeIndex) - 1.0, 0.0, lastIndex);
            const double upperIndex = std::clamp(std::floor(planeIndex) + 1.0, 0.0, lastIndex);
            // If the plane coincides with the end cell center, use its interior neighbor.
            const double below       = lowerIndex == planeIndex ? upperIndex : lowerIndex;
            const double above       = upperIndex == planeIndex ? lowerIndex : upperIndex;
            const double belowOffset = (below - planeIndex) * dz;
            const double aboveOffset = (above - planeIndex) * dz;

            const auto electric = particles.E.getView();
            const auto magnetic = particles.B.getView();
            Kokkos::parallel_for(
                    "AxisymmetricRZ gather", particles.getLocalNum(), KOKKOS_LAMBDA(std::size_t i) {
                        if (invalid(i)) {
                            electric(i) = Vector_t<double, 3>(0.0);
                            magnetic(i) = Vector_t<double, 3>(0.0);
                            return;
                        }
                        const auto point      = frame.pointTo(pos(i));
                        const double radius   = Kokkos::hypot(point[0], point[1]);
                        const double rCell    = radius / dr;
                        const double zCell    = (point[2] - lowerZ) / dz;
                        const auto radial     = cellWeights(rCell, nr);
                        const auto axial      = cellWeights(zCell, nz);
                        auto radialFieldAxial = axial;
                        double planeScale     = 1.0;
                        if (images) {
                            // Insert a zero-valued E_r sample at the conducting plane. Between
                            // it and the nearest center, interpolate using the sample on the
                            // particle's side, or its odd reflection if that side has no cells.
                            const double offset = point[2] - cathodeZ;
                            const auto row = static_cast<std::size_t>(offset < 0.0 ? below : above);
                            const double rowOffset = offset < 0.0 ? belowOffset : aboveOffset;
                            const double fraction =
                                    offset == 0.0 || rowOffset == 0.0 ? 0.0 : offset / rowOffset;
                            if (fraction < 1.0) {
                                radialFieldAxial = {row, row, 0.0};
                                planeScale       = Kokkos::max(-1.0, fraction);
                            }
                        }
                        double values[fieldComponents];
                        for (std::size_t component = 0; component < fieldComponents; ++component) {
                            const auto& axialWeights = component == 0 ? radialFieldAxial : axial;
                            const auto q00           = fields(
                                    fieldComponents * (axialWeights.lower * nr + radial.lower)
                                    + component);
                            const auto q01 = fields(
                                    fieldComponents * (axialWeights.lower * nr + radial.upper)
                                    + component);
                            const auto q10 = fields(
                                    fieldComponents * (axialWeights.upper * nr + radial.lower)
                                    + component);
                            const auto q11 = fields(
                                    fieldComponents * (axialWeights.upper * nr + radial.upper)
                                    + component);
                            const double lowZ  = q00 + radial.upperWeight * (q01 - q00);
                            const double highZ = q10 + radial.upperWeight * (q11 - q10);
                            values[component]  = lowZ + axialWeights.upperWeight * (highZ - lowZ);
                        }
                        // Er and Bphi are odd across the axis, Ez is even.
                        const double radialParity = Kokkos::min(1.0, 2.0 * rCell);
                        const double er = (values[0] * radialScale) * radialParity * planeScale;
                        const double bPhi =
                                deriveBphi ? er * magneticFactor : values[2] * radialParity;
                        const double x = radius > 0.0 ? point[0] / radius : 0.0;
                        const double y = radius > 0.0 ? point[1] / radius : 0.0;
                        electric(i)    = frame.vectorFrom(
                                Vector_t<double, 3>(er * x, er * y, values[1] * axialScale));
                        magnetic(i) =
                                frame.vectorFrom(Vector_t<double, 3>(-bPhi * y, bPhi * x, 0.0));
                    });
        }
    }  // namespace

    AxisymmetricRZAlgorithm::AxisymmetricRZAlgorithm(
            AxisymmetricRZConfig config, ParticleContainer<double, 3>& particles)
        : config_m(std::move(config)), particles_m(particles) {
        const auto nr   = config_m.radialCells;
        const auto nz   = config_m.longitudinalCells;
        const int ranks = ippl::Comm->size();
        const int rank  = ippl::Comm->rank();
        if (nz < static_cast<std::size_t>(ranks)
            || nr > static_cast<std::size_t>(std::numeric_limits<int>::max()) / fieldComponents
                               / nz) {
            throw OpalException(
                    "AxisymmetricRZAlgorithm",
                    "Use at least one longitudinal cell per MPI rank and a field grid that fits "
                    "the MPI count range.");
        }

        // Use IPPL's z-slab bounds to pack MPI target fields in global z order.
        const ippl::NDIndex<3> cells(
                ippl::Index(static_cast<int>(nr)), ippl::Index(1),
                ippl::Index(static_cast<int>(nz)));
        const ippl::FieldLayout<3> layout(
                ippl::Comm->getCommunicator(), cells, {false, false, true}, false);
        fieldCounts_m.resize(ranks);
        fieldOffsets_m.resize(ranks);
        for (int owner = 0; owner < ranks; ++owner) {
            const auto slab       = layout.getLocalNDIndex(owner)[2];
            fieldCounts_m[owner]  = static_cast<int>(fieldComponents * nr * slab.length());
            fieldOffsets_m[owner] = static_cast<int>(fieldComponents * nr * slab.first());
        }
        const auto localSlab = layout.getLocalNDIndex(rank)[2];
        firstLocalSlice_m    = static_cast<std::size_t>(localSlab.first());
        pastLocalSlice_m     = firstLocalSlice_m + static_cast<std::size_t>(localSlab.length());

        cellCharge_m = Kokkos::View<double*>("AxisymmetricRZ cell charge", nr * nz);
        labFields_m = Kokkos::View<double*>("AxisymmetricRZ lab fields", fieldComponents * nr * nz);
        hostCharge_m = Kokkos::create_mirror(cellCharge_m);
        hostFields_m = Kokkos::create_mirror(labFields_m);
        localFields_m.resize(fieldCounts_m[rank]);
        if (config_m.reuse.enabled) {
            profile_m = Kokkos::View<double*>(
                    "AxisymmetricRZ reuse profile", profileRadialCells * profileAxialCells);
            hostProfile_m = Kokkos::create_mirror(profile_m);
        }
    }

    SpaceChargeSolveResult AxisymmetricRZAlgorithm::solve(const SpaceChargeSolveContext& context) {
        if (!context.trackingActive().front()) {
            reuseAnchor_m.reset();
            return {};
        }

        const auto& step             = context.stepState();
        const auto frame             = step.frames.trackerToSolve.rigid();
        const auto pos               = particles_m.R.getView();
        const auto mom               = particles_m.P.getView();
        const auto charge            = particles_m.getQView();
        const auto invalid           = particles_m.InvalidMask.getView();
        const bool perParticleCharge = particles_m.getQMStorageMode()
                                       == SpaceChargeParticleContainer::QMStorageMode::Attributes;
        const auto particleDt          = particles_m.dt.getView();
        const auto localCount          = particles_m.getLocalNum();
        const bool fractionallyEmitted = step.emissionActive && step.timeStep > 0.0;
        const double dt                = step.timeStep;
        double maxR = 0.0, minZ = 0.0, maxZ = 0.0, absCharge = 0.0, weightedPz = 0.0;
        Kokkos::parallel_reduce(
                "AxisymmetricRZ bounds and boost", localCount,
                KOKKOS_LAMBDA(
                        std::size_t i, double& rUpper, double& zLower, double& zUpper,
                        double& totalWeight, double& totalPz) {
                    if (invalid(i)) return;
                    const double fraction = chargeWeight(particleDt(i), dt, fractionallyEmitted);
                    if (fraction == 0.0) return;
                    const auto r        = frame.pointTo(pos(i));
                    const double radius = Kokkos::hypot(r[0], r[1]);
                    rUpper              = Kokkos::max(rUpper, radius);
                    zLower              = Kokkos::min(zLower, r[2]);
                    zUpper              = Kokkos::max(zUpper, r[2]);
                    const double weight = Kokkos::abs(charge(perParticleCharge ? i : 0)) * fraction;
                    totalWeight += weight;
                    totalPz += weight * frame.vectorTo(mom(i))[2];
                },
                Kokkos::Max<double>(maxR), Kokkos::Min<double>(minZ), Kokkos::Max<double>(maxZ),
                Kokkos::Sum<double>(absCharge), Kokkos::Sum<double>(weightedPz));
        const int ranks = ippl::Comm->size();
        if (ranks > 1) {
            // Kokkos has reduced local particles. These host reductions produce common
            // bounds and boost parameters, including on ranks with an empty container.
            double bounds[] = {maxR, -minZ, maxZ};
            ippl::Comm->allreduce(bounds, 3, std::greater<double>());
            maxR          = bounds[0];
            minZ          = -bounds[1];
            maxZ          = bounds[2];
            double sums[] = {absCharge, weightedPz};
            ippl::Comm->allreduce(sums, 2, std::plus<double>());
            absCharge  = sums[0];
            weightedPz = sums[1];
        }
        if (absCharge == 0.0) {
            reuseAnchor_m.reset();
            clearSelfFields(particles_m);
            return {};
        }

        const double meanPz  = weightedPz / absCharge;
        const double gamma   = std::hypot(1.0, meanPz);
        const auto nr        = config_m.radialCells;
        const auto nz        = config_m.longitudinalCells;
        const double pad     = 0.01 * config_m.grid.boundingBoxIncreasePercent;
        const double minCell = config_m.minimumLongitudinalCellSize;
        const double dr      = std::max(maxR * (1.0 + pad), minCell) / static_cast<double>(nr);
        const auto& plane    = config_m.dirichletPlane;
        const bool images =
                plane.enabled() && (plane.maximumSteps == 0 || step.step < plane.maximumSteps);
        const double zSpan   = std::max(maxZ - minZ, minCell * static_cast<double>(nz) / gamma);
        const double zPad    = 0.5 * pad * zSpan;
        const double zCenter = 0.5 * (minZ + maxZ);
        const double lower   = zCenter - 0.5 * zSpan - zPad;
        const double upper   = zCenter + 0.5 * zSpan + zPad;
        // Align the lower face with the cathode when the plane borders the source grid.
        const bool planeAtLowerFace = images && plane.planeZ >= lower && plane.planeZ <= minZ;
        const double zLower         = planeAtLowerFace ? plane.planeZ : lower;
        const double dz = std::max((upper - zLower) / static_cast<double>(nz), minCell / gamma);
        const auto imageDistance =
                images ? std::optional<double>(gamma * (zLower - plane.planeZ)) : std::nullopt;
        const Mesh mesh{dr, dz, zLower, images ? std::optional{plane.planeZ} : std::nullopt};

        std::optional<BunchShape> shape;
        if (config_m.reuse.enabled && !step.emissionActive && !images && std::isfinite(step.time)) {
            const auto measured = measureBunch(frame, absCharge, zCenter);
            // Use a charge scale only for a single charge sign. Signed mixtures keep
            // the fresh path even when their net charge stays constant.
            if (measured.rmsR > 0.0 && measured.rmsZ > 0.0 && std::isfinite(measured.rmsR)
                && std::isfinite(measured.rmsZ)
                && std::abs(std::abs(measured.signedCharge) - absCharge) <= 1.0e-12 * absCharge) {
                shape = measured;
                if (tryReuse(step, frame, *shape, absCharge, gamma, meanPz, maxR, minZ, maxZ)) {
                    return {};
                }
            }
        }
        reuseAnchor_m.reset();

        const auto cellCharge = cellCharge_m;
        Kokkos::deep_copy(cellCharge, 0.0);
        Kokkos::parallel_for(
                "AxisymmetricRZ deposit", localCount, KOKKOS_LAMBDA(std::size_t i) {
                    if (invalid(i)) return;
                    const double fraction = chargeWeight(particleDt(i), dt, fractionallyEmitted);
                    if (fraction == 0.0) return;
                    const auto point  = frame.pointTo(pos(i));
                    const auto radial = cellWeights(Kokkos::hypot(point[0], point[1]) / dr, nr);
                    const auto axial  = cellWeights((point[2] - zLower) / dz, nz);
                    // The native mover gives newborns a fractional dt. Deposit the same
                    // fraction of their charge over this space-charge step.
                    const double q = charge(perParticleCharge ? i : 0) * fraction;
                    depositCharge(cellCharge, radial, axial, nr, q);
                });
        if (ranks > 1) {
            // Stage the Kokkos charge grid through host memory for MPI, then make the
            // globally summed source cells available to each rank's target kernel.
            Kokkos::deep_copy(hostCharge_m, cellCharge);
            ippl::Comm->allreduce(hostCharge_m.data(), cellCharge.extent(0), std::plus<double>());
            Kokkos::deep_copy(cellCharge, hostCharge_m);
        }

        const auto restFields = poisson_m.solve(
                nr, nz, dr, gamma * dz, firstLocalSlice_m, pastLocalSlice_m, cellCharge,
                imageDistance);
        // The host copy completes the local device solve before field composition and
        // MPI_Allgatherv. After assembly, copy the complete grid back for local gathering.
        const auto hostLocal = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), restFields);
        for (std::size_t cell = 0; cell < hostLocal.extent(0); ++cell) {
            const auto field                          = hostLocal(cell);
            localFields_m[fieldComponents * cell]     = gamma * (field.er + field.imageEr);
            localFields_m[fieldComponents * cell + 1] = field.ez + field.imageEz;
            // Image sources have the opposite velocity as well as opposite charge.
            localFields_m[fieldComponents * cell + 2] =
                    (meanPz / Physics::c) * (field.er - field.imageEr);
        }
        if (ranks > 1) {
            MPI_Allgatherv(
                    localFields_m.data(), static_cast<int>(localFields_m.size()), MPI_DOUBLE,
                    hostFields_m.data(), fieldCounts_m.data(), fieldOffsets_m.data(), MPI_DOUBLE,
                    ippl::Comm->getCommunicator());
        } else {
            std::copy(localFields_m.begin(), localFields_m.end(), hostFields_m.data());
        }
        Kokkos::deep_copy(labFields_m, hostFields_m);
        if (shape) {
            reuseAnchor_m = ReuseAnchor{mesh,     *shape,    chargeProfile(frame, mesh, absCharge),
                                        gamma,    step.time, step.time,
                                        step.step};
        }
        // The ASTRA single-velocity model uses the total interpolated Er, including
        // its zero at the cathode. Otherwise gather the counter-moving Bphi grid.
        std::optional<double> betaOverC;
        if (images && config_m.astraImageBphi) {
            betaOverC = meanPz / (gamma * Physics::c);
        }
        gather(frame, mesh, 1.0, 1.0, betaOverC);
        return {.backendSolves = 1};
    }

    AxisymmetricRZAlgorithm::BunchShape AxisymmetricRZAlgorithm::measureBunch(
            RigidTransform frame, double absCharge, double zOrigin) const {
        double sums[5]{};
        reduceBunchMoments(particles_m, frame, zOrigin, sums);
        if (ippl::Comm->size() > 1) ippl::Comm->allreduce(sums, 5, std::plus<double>());
        const double meanOffset = sums[2] / absCharge;
        const double zVariance  = sums[3] / absCharge - meanOffset * meanOffset;
        return {zOrigin + meanOffset, std::sqrt(sums[4] / absCharge),
                std::sqrt(std::max(0.0, zVariance)), sums[1], sums[0]};
    }

    AxisymmetricRZAlgorithm::ChargeProfile AxisymmetricRZAlgorithm::chargeProfile(
            RigidTransform frame, const Mesh& mesh, double absCharge) {
        const double dr =
                mesh.dr * (static_cast<double>(config_m.radialCells) / profileRadialCells);
        const double dz =
                mesh.dz * (static_cast<double>(config_m.longitudinalCells) / profileAxialCells);
        const double lowerZ = mesh.lowerZ;
        depositBunchProfile(
                particles_m, profile_m, frame, dr, dz, lowerZ, profileRadialCells,
                profileAxialCells);
        Kokkos::deep_copy(hostProfile_m, profile_m);
        ChargeProfile result;
        for (std::size_t cell = 0; cell < result.size(); ++cell) {
            result[cell] = hostProfile_m(cell) / absCharge;
        }
        if (ippl::Comm->size() > 1) {
            ippl::Comm->allreduce(result.data(), result.size(), std::plus<double>());
        }
        return result;
    }

    bool AxisymmetricRZAlgorithm::tryReuse(
            const SpaceChargeStepState& step, RigidTransform frame, const BunchShape& shape,
            double absCharge, double gamma, double meanPz, double maxR, double minZ, double maxZ) {
        if (!reuseAnchor_m) return false;
        auto& anchor              = *reuseAnchor_m;
        const auto& policy        = config_m.reuse;
        constexpr double roundoff = 16.0 * std::numeric_limits<double>::epsilon();
        const double timeSlack =
                roundoff * std::max(std::abs(step.time), std::abs(anchor.solveTime));
        if (step.step <= anchor.lastStep || step.step - anchor.lastStep != 1
            || step.time <= anchor.lastTime
            || step.time - anchor.solveTime > policy.maximumTime + timeSlack
            || anchor.reuses >= policy.maximumSteps || shape.population != anchor.shape.population
            || std::abs(shape.signedCharge - anchor.shape.signedCharge) > 1.0e-12 * absCharge) {
            return false;
        }

        const double aR          = shape.rmsR / anchor.shape.rmsR;
        const double stretchLabZ = shape.rmsZ / anchor.shape.rmsZ;
        const double gammaRatio  = gamma / anchor.gamma;
        const double aZ          = gammaRatio * stretchLabZ;
        const double chargeScale = shape.signedCharge / anchor.shape.signedCharge;
        // Pull back the last rest potential and differentiate the mapped coordinates.
        const double radialScale = gammaRatio * chargeScale / (aR * aR);
        const double axialScale  = chargeScale / (aR * aZ);
        if (!std::isfinite(radialScale) || !std::isfinite(axialScale)
            || std::abs(radialScale - 1.0) > policy.tolerance
            || std::abs(axialScale - 1.0) > policy.tolerance
            || std::abs(std::log(aZ / aR)) > policy.tolerance) {
            return false;
        }
        const Mesh mapped{
                aR * anchor.mesh.dr, stretchLabZ * anchor.mesh.dz,
                shape.centerZ + stretchLabZ * (anchor.mesh.lowerZ - anchor.shape.centerZ),
                std::nullopt};
        const double radialExtent = mapped.dr * static_cast<double>(config_m.radialCells);
        const double upperZ =
                mapped.lowerZ + mapped.dz * static_cast<double>(config_m.longitudinalCells);
        const double zSlack  = roundoff * std::max(std::abs(mapped.lowerZ), std::abs(upperZ));
        const double minCell = config_m.minimumLongitudinalCellSize;
        if (radialExtent < minCell || gamma * mapped.dz < minCell
            || maxR > radialExtent * (1.0 + roundoff) || minZ < mapped.lowerZ - zSlack
            || maxZ > upperZ + zSlack) {
            return false;
        }

        const auto profile = chargeProfile(frame, mapped, absCharge);
        double drift       = 0.0;
        for (std::size_t cell = 0; cell < profile.size(); ++cell) {
            drift += std::abs(profile[cell] - anchor.profile[cell]);
        }
        if (!(drift <= policy.tolerance)) return false;

        gather(frame, mapped, radialScale, axialScale, meanPz / (gamma * Physics::c));
        anchor.lastStep = step.step;
        anchor.lastTime = step.time;
        ++anchor.reuses;
        return true;
    }

    void AxisymmetricRZAlgorithm::gather(
            RigidTransform frame, const Mesh& mesh, double radialScale, double axialScale,
            std::optional<double> betaOverC) {
        gatherLabFields(
                particles_m, labFields_m, frame,
                {config_m.radialCells, config_m.longitudinalCells, mesh.dr, mesh.dz, mesh.lowerZ,
                 mesh.cathodeZ},
                radialScale, axialScale, betaOverC);
    }

}  // namespace opalx::spacecharge
