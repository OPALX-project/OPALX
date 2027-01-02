/**
 * @file SpaceChargeConfig.cpp
 * @brief Validates space-charge configuration and derives particle-domain setup.
 */

#include "SpaceCharge/SpaceChargeConfig.h"

#include "Ippl.h"
#include "Utilities/OpalException.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>

namespace opalx::spacecharge {
    namespace {

        void validateGrid(const CartesianGridConfig& grid) {
            if (std::any_of(grid.meshSize.begin(), grid.meshSize.end(), [](std::size_t size) {
                    return size == 0
                           || size > static_cast<std::size_t>(std::numeric_limits<int>::max());
                })) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "Mesh dimensions must fit in a positive IPPL Index.");
            }
            if (!std::isfinite(grid.boundingBoxIncreasePercent)
                || grid.boundingBoxIncreasePercent < 0.0) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "The bounding-box increase must not be negative.");
            }
        }

        void validateDirichletPlane(const DirichletPlaneConfig& dirichletPlane) {
            if (!std::isfinite(dirichletPlane.planeZ)) {
                throw OpalException(
                        "validateSpaceChargeConfig", "Dirichlet-plane position must be finite.");
            }
            switch (dirichletPlane.kind) {
                case DirichletPlaneType::None:
                case DirichletPlaneType::ImageCharge:
                case DirichletPlaneType::ShiftedGreen:
                    break;
                default:
                    throw OpalException("validateSpaceChargeConfig", "Unknown Dirichlet plane.");
            }
            if (dirichletPlane.kind != DirichletPlaneType::ImageCharge
                && dirichletPlane.planeDumpFrequency != 0) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "Dirichlet-plane potential output requires an image-charge Dirichlet "
                        "plane.");
            }
        }

        void validateBinning(const BinningConfig& binning) {
            if (!std::isfinite(binning.desiredWidth) || !(binning.desiredWidth > 0.0)
                || !std::isfinite(binning.alpha) || !std::isfinite(binning.beta)) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "Binning needs a finite positive width and finite cost parameters.");
            }
            if (binning.maximumBins == 0) {
                throw OpalException(
                        "validateSpaceChargeConfig", "Binning requires at least one bin.");
            }
            if (!binning.dumpFile.empty() && binning.dumpFrequency == 0) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "DUMPBINSFREQ must be positive when bin dumping is enabled.");
            }
            if (binning.parameter != BinningVariable::VelocityZ
                && binning.parameter != BinningVariable::GammaZ) {
                throw OpalException(
                        "validateSpaceChargeConfig", "Binning supports only VELOCITYZ and GAMMAZ.");
            }
        }

        void validateCartesian(const CartesianPIC3DConfig& config) {
            validateGrid(config.grid);
            validateDirichletPlane(config.dirichletPlane);
            if (config.binning.has_value()) {
                validateBinning(*config.binning);
            }
            if (!std::isfinite(config.loadBalancingThreshold)
                || config.loadBalancingThreshold < 0.0) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "The load-balancing threshold must not be negative.");
            }
            if (!(config.loadBalancingPairWeight >= 0.0 && config.loadBalancingPairWeight <= 1.0)) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "LOADBALANCINGPAIRWEIGHT must be in the range [0, 1].");
            }
            if (config.loadBalancingPairWeight > 0.0 && config.backend != PoissonSolverType::P3M) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "LOADBALANCINGPAIRWEIGHT above 0 weights ORB by P3M pair counts and "
                        "requires FIELDSOLVER TYPE=P3M.");
            }
            validatePoissonSolverConfig(makePoissonSolverConfig(config));
            const bool p3mShiftedPlane =
                    config.backend == PoissonSolverType::P3M
                    && config.dirichletPlane.kind == DirichletPlaneType::ShiftedGreen
                    && std::all_of(
                            config.boundaryConditions.begin(), config.boundaryConditions.end(),
                            [](FieldBoundaryCondition boundary) {
                                return boundary == FieldBoundaryCondition::Open;
                            });
            if (config.dirichletPlane.enabled() && config.backend != PoissonSolverType::Open
                && !p3mShiftedPlane) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "Dirichlet planes require TYPE=OPEN, or TYPE=P3M with OPEN domain "
                        "boundaries and SHIFTED_GREENS_FUNCTION.");
            }
            if (config.dirichletPlane.enabled() && config.repeatCount > 0) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "REPEATS cannot be combined with a Dirichlet plane: the image solve "
                        "does not include the bunch copies.");
            }
            if (config.dirichletPlane.planeDumpFrequency != 0 && config.binning.has_value()) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "Dirichlet-plane potential diagnostics are not supported with binning.");
            }
        }

        void validateFFT2D5(const FFT2D5Config& config) {
            validateGrid(config.grid);
            if (config.grid.decomposition[0] || config.grid.decomposition[1]) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "FFT2D5 supports only longitudinal decomposition (PARFFTZ).");
            }
            if (!std::isfinite(config.pipeSizeX) || !std::isfinite(config.pipeSizeY)
                || !std::isfinite(config.beamRadius) || !(config.pipeSizeX > 0.0)
                || !(config.pipeSizeY > 0.0) || !(config.beamRadius > 0.0)) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "FFT2D5 pipe dimensions and beam radius must be positive.");
            }
            switch (config.longitudinalFieldMode) {
                case FFT2D5LongitudinalFieldMode::Open:
                case FFT2D5LongitudinalFieldMode::Cylindrical:
                case FFT2D5LongitudinalFieldMode::Plates:
                case FFT2D5LongitudinalFieldMode::None:
                    break;
                default:
                    throw OpalException(
                            "validateSpaceChargeConfig", "Unknown FFT2D5 longitudinal mode.");
            }
            if (config.sliceBatchSize < 1) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "The FFT2D5 slice batch size must be positive.");
            }
        }

        void validateAxisymmetricRZ(const AxisymmetricRZConfig& config) {
            if (config.rk4StageSolves && config.reuse.enabled) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "RK4_STAGE_SOLVES requires REUSE_FIELDS=FALSE.");
            }
            if (config.astraImageBphi && !config.dirichletPlane.enabled()) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "ASTRA_IMAGE_BPHI requires a conducting cathode plane.");
            }
            validateGrid(config.grid);
            validateDirichletPlane(config.dirichletPlane);
            const auto& decomposition = config.grid.decomposition;
            if (decomposition[0] || decomposition[1]
                || (!decomposition[2] && ippl::Comm && ippl::Comm->size() > 1)) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "AXISYMMETRIC uses only longitudinal particle decomposition. Set "
                        "PARFFTX=FALSE, PARFFTY=FALSE, and PARFFTZ=TRUE for multiple ranks.");
            }
            // Each gathered field cell carries Er, Ez and Bphi in a single MPI_Allgatherv.
            constexpr auto maximumCells =
                    static_cast<std::size_t>(std::numeric_limits<int>::max()) / 3;
            if (config.radialCells == 0 || config.longitudinalCells == 0
                || config.radialCells > maximumCells / config.longitudinalCells) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "AXISYMMETRIC needs positive NR and NZ with 3*NR*NZ fitting an MPI count.");
            }
            if (ippl::Comm
                && config.longitudinalCells < static_cast<std::size_t>(ippl::Comm->size())) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "AXISYMMETRIC needs at least one longitudinal cell (NZ) per MPI rank.");
            }
            if (!std::isfinite(config.minimumLongitudinalCellSize)
                || config.minimumLongitudinalCellSize <= 0.0) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "AXISYMMETRIC MIN_GRID must be finite and positive [m].");
            }
            if (config.reuse.maximumSteps == 0) {
                throw OpalException(
                        "validateSpaceChargeConfig", "REUSE_MAXSTEPS must be a positive integer.");
            }
            if (!std::isfinite(config.reuse.maximumTime) || config.reuse.maximumTime <= 0.0) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "REUSE_MAXTIME must be finite and positive [s].");
            }
            if (!std::isfinite(config.reuse.tolerance) || config.reuse.tolerance <= 0.0
                || config.reuse.tolerance >= 1.0) {
                throw OpalException(
                        "validateSpaceChargeConfig", "REUSE_TOL must be a fraction in (0, 1).");
            }
            if (config.dirichletPlane.planeDumpFrequency != 0) {
                throw OpalException(
                        "validateSpaceChargeConfig",
                        "AXISYMMETRIC does not support ZEROFACEPLANEDUMP.");
            }
        }

    }  // namespace

    PoissonSolverConfig makePoissonSolverConfig(const CartesianPIC3DConfig& config) {
        return {config.backend,        config.greenFunction,
                config.p3mCutoff,      config.boundaryConditions,
                config.p3mCutoffCells, config.repeatCount,
                config.repeatSpacing};
    }

    void validatePoissonSolverConfig(const PoissonSolverConfig& config) {
        const auto& boundaries = config.boundaryConditions;
        const bool allOpen = std::all_of(boundaries.begin(), boundaries.end(), [](auto boundary) {
            return boundary == FieldBoundaryCondition::Open;
        });
        const bool allPeriodic =
                std::all_of(boundaries.begin(), boundaries.end(), [](auto boundary) {
                    return boundary == FieldBoundaryCondition::Periodic;
                });
        if (config.type == PoissonSolverType::ConjugateGradient) {
            throw OpalException(
                    "validateSpaceChargeConfig",
                    "The CG backend is recognized but not implemented.");
        }
        if (!allOpen && !allPeriodic) {
            throw OpalException(
                    "validateSpaceChargeConfig",
                    "Implemented Poisson backends require uniform OPEN or PERIODIC "
                    "domain boundaries. DIRICHLET mesh faces and mixed boundaries are "
                    "not implemented. Dirichlet planes are configured separately.");
        }
        switch (config.type) {
            case PoissonSolverType::None:
            case PoissonSolverType::P3M:
                break;
            case PoissonSolverType::Open:
                if (!allOpen) {
                    throw OpalException(
                            "validateSpaceChargeConfig",
                            "TYPE=OPEN requires OPEN domain boundaries.");
                }
                break;
            case PoissonSolverType::PeriodicFFT:
                if (!allPeriodic) {
                    throw OpalException(
                            "validateSpaceChargeConfig",
                            "TYPE=FFT requires PERIODIC domain boundaries.");
                }
                break;
            default:
                throw OpalException("validateSpaceChargeConfig", "Unknown Poisson backend.");
        }
        if (config.greenFunction != GreenFunctionType::Standard
            && config.greenFunction != GreenFunctionType::Integrated) {
            throw OpalException("validateSpaceChargeConfig", "Unknown open Green function.");
        }
        const bool fixedCutoff = config.p3mCutoff != 0.0;
        const bool meshCutoff  = config.p3mCutoffCells != 0.0;
        if (!std::isfinite(config.p3mCutoff) || !std::isfinite(config.p3mCutoffCells)
            || config.p3mCutoff < 0.0 || config.p3mCutoffCells < 0.0
            || (config.type == PoissonSolverType::P3M ? fixedCutoff == meshCutoff
                                                      : fixedCutoff || meshCutoff)) {
            throw OpalException(
                    "validateSpaceChargeConfig",
                    "P3M requires exactly one finite positive cutoff, RCUT in metres or "
                    "RCUT_CELLS in mesh spacings; other backends require neither.");
        }
        if (config.repeatCount < 0
            || (config.repeatCount > 0
                && (!(config.repeatSpacing > 0.0) || !std::isfinite(config.repeatSpacing)
                    || !allOpen
                    || (config.type != PoissonSolverType::Open
                        && config.type != PoissonSolverType::P3M)))) {
            throw OpalException(
                    "validateSpaceChargeConfig",
                    "REPEATS needs a finite positive REPEAT_SPACING and TYPE=OPEN or TYPE=P3M "
                    "with OPEN domain boundaries.");
        }
    }

    void validateSpaceChargeConfig(const SpaceChargeConfig& config) {
        std::visit(
                [](const auto& selected) {
                    using Config = std::decay_t<decltype(selected)>;
                    if constexpr (std::is_same_v<Config, CartesianPIC3DConfig>) {
                        const bool allPeriodic = std::all_of(
                                selected.boundaryConditions.begin(),
                                selected.boundaryConditions.end(), [](auto boundary) {
                                    return boundary == FieldBoundaryCondition::Periodic;
                                });
                        if (!std::isfinite(selected.periodicBox) || selected.periodicBox < 0.0
                            || (selected.periodicBox > 0.0
                                && (!allPeriodic || selected.binning.has_value()))) {
                            throw OpalException(
                                    "validateSpaceChargeConfig",
                                    "PERIODICBOX must be non-negative and needs PERIODIC "
                                    "boundaries on all faces and no BINS.");
                        }
                        validateCartesian(selected);
                    } else if constexpr (std::is_same_v<Config, FFT2D5Config>) {
                        validateFFT2D5(selected);
                    } else if constexpr (std::is_same_v<Config, AxisymmetricRZConfig>) {
                        validateAxisymmetricRZ(selected);
                    } else if constexpr (std::is_same_v<Config, CoastingKvConfig>) {
                        validateGrid(selected.grid);
                        if (!std::isfinite(selected.current) || selected.current < 0)
                            throw OpalException(
                                    "validateSpaceChargeConfig",
                                    "KV CURRENT must be finite and nonnegative [A].");
                    } else {
                        static_assert(
                                std::is_same_v<Config, void>, "Add validation for this algorithm");
                    }
                },
                config);
    }

    CartesianDomainConfig3D makeCartesianDomainConfig(const SpaceChargeConfig& config) {
        CartesianDomainConfig3D domain;
        std::visit(
                [&domain](const auto& selected) {
                    domain.meshSize                   = selected.grid.meshSize;
                    domain.decomposition              = selected.grid.decomposition;
                    domain.boundingBoxIncreasePercent = selected.grid.boundingBoxIncreasePercent;
                    using Config                      = std::decay_t<decltype(selected)>;
                    if constexpr (std::is_same_v<Config, CartesianPIC3DConfig>) {
                        domain.periodicParticleBoundary = std::all_of(
                                selected.boundaryConditions.begin(),
                                selected.boundaryConditions.end(),
                                [](FieldBoundaryCondition boundary) {
                                    return boundary == FieldBoundaryCondition::Periodic;
                                });
                        if (selected.backend == PoissonSolverType::P3M) {
                            domain.layoutType         = ParticleLayoutType::SpatialOverlap;
                            domain.overlapCutoff      = selected.p3mCutoff;
                            domain.overlapCutoffCells = selected.p3mCutoffCells;
                        }
                    } else if constexpr (std::is_same_v<Config, AxisymmetricRZConfig>) {
                        // The r-z solver's NZ is independent of the number of MPI ranks.
                        // Give the Cartesian particle layout enough indices for all z slabs.
                        if (domain.decomposition[2] && ippl::Comm) {
                            domain.meshSize[2] = std::max(
                                    domain.meshSize[2],
                                    static_cast<std::size_t>(ippl::Comm->size()));
                        }
                    }
                },
                config);
        return domain;
    }

}  // namespace opalx::spacecharge
