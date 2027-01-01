/**
 * @file TestSpaceChargeConfig.cpp
 * @brief Tests of space-charge input validation and of the conversion from input commands to the
 * runtime configuration.
 *
 * `SpaceChargeConfigTest` calls `validateSpaceChargeConfig` and the domain helpers directly on
 * configuration structs:
 * - P3M: overlap particle layout and boundary mode, exactly one cutoff mode (`RCUT` or
 *   `RCUT_CELLS`), rejected combinations, binning with any `MAXBINS`, and a shifted-Green
 *   Dirichlet plane only with open boundaries.
 * - `LOADBALANCINGPAIRWEIGHT` must lie in [0, 1] and needs P3M when it is above 0.
 * - The boundary conditions each Poisson backend accepts, unsupported Dirichlet-plane
 *   combinations, invalid enum values, and the separate FFT2D5 domain.
 * - A shifted-Green plane works with or without binning and with either Green function.
 * - AXISYMMETRIC field reuse defaults, validation and rejection on other solver types.
 *
 * `SpaceChargeConfigBuilderTest` starts from parsed `FIELDSOLVER` and `EMISSIONSOURCE` commands:
 * the P3M shifted source plane, the choice between `RCUT` and `RCUT_CELLS` (by default a
 * mesh-tied cutoff of two cells), early rejection of `TYPE=CG` and of invalid mesh sizes,
 * leaving compatibility checks to the validation step, and the FFT2D5 slice batch taken from
 * `--2D5BatchSize`.
 *
 * The tests use configuration structs and command objects only; no particles or fields are
 * created.
 */

#include <gtest/gtest.h>
#include <limits>
#include <memory>
#include <utility>

#include "AbstractObjects/OpalData.h"
#include "Attributes/Attributes.h"
#include "Distribution/Distribution.h"
#include "SpaceCharge/SpaceChargeConfig.h"
#include "SpaceCharge/SpaceChargeConfigBuilder.h"
#include "Structure/EmissionSource.h"
#include "Structure/FieldSolverCmd.h"
#include "Utilities/OpalException.h"
#include "Utilities/Options.h"

namespace opalx::spacecharge {
    namespace {

        class TestableFieldSolverCmd : public FieldSolverCmd {
        public:
            void setType(const std::string& type) {
                Attributes::setPredefinedString(itsAttr[FIELDSOLVER::TYPE], type);
            }
            void setCutoff(double cutoff) {
                Attributes::setReal(itsAttr[FIELDSOLVER::P3MRCUT], cutoff);
            }
            void setCutoffCells(double cells) {
                Attributes::setReal(itsAttr[FIELDSOLVER::P3MRCUTCELLS], cells);
            }
        };

        class TestableEmissionSource : public EmissionSource {
        public:
            void enableShiftedPlane(double planeZ, int maximumSteps) {
                Attributes::setString(itsAttr[DISTRIBUTION], "P3M_PLANE_TEST_DISTRIBUTION");
                Attributes::setBool(itsAttr[SHIFTED_GREENS_FUNCTION], true);
                Attributes::setReal(itsAttr[R0Z], planeZ);
                Attributes::setReal(itsAttr[ZEROFACE_MAXSTEPS], maximumSteps);
            }
        };

        CartesianPIC3DConfig p3mConfig(FieldBoundaryCondition boundary) {
            CartesianPIC3DConfig config;
            config.backend            = PoissonSolverType::P3M;
            config.p3mCutoff          = 0.025;
            config.boundaryConditions = {boundary, boundary, boundary};
            return config;
        }

        TEST(SpaceChargeConfigTest, ExplicitOriginalModelPreservesDefaultAndRejectsOtherTypes) {
            TestableFieldSolverCmd parsed;
            EXPECT_EQ(parsed.getFFT2D5Model(), "ORIGINAL");
            EXPECT_FALSE(parsed.hasFFT2D5Model());
            parsed.setFFT2D5Model("ORIGINAL");
            EXPECT_TRUE(parsed.hasFFT2D5Model());
            EXPECT_EQ(parsed.getFFT2D5Model(), "ORIGINAL");
            parsed.setType("FFT");
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
        }

        TEST(SpaceChargeConfigTest, CoastingKvNeedsExplicitCurrentAndRejectsMeshModels) {
            TestableFieldSolverCmd parsed;
            parsed.setType("KV");
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
            Attributes::setReal(*parsed.findAttribute("CURRENT"), 1000);
            const auto config = buildSpaceChargeConfig(parsed, {});
            ASSERT_TRUE(std::holds_alternative<CoastingKvConfig>(config));
            EXPECT_DOUBLE_EQ(std::get<CoastingKvConfig>(config).current, 1000);
            EXPECT_EQ(makeCartesianDomainConfig(config).layoutType, ParticleLayoutType::Spatial);
            for (const char* name : {"RCUT", "RCUT_CELLS", "REPEAT_SPACING", "NX"}) {
                TestableFieldSolverCmd invalid;
                invalid.setType("KV");
                Attributes::setReal(*invalid.findAttribute("CURRENT"), 1000);
                ASSERT_NE(invalid.findAttribute(name), nullptr);
                Attributes::setReal(*invalid.findAttribute(name), 1);
                EXPECT_THROW((void)buildSpaceChargeConfig(invalid, {}), OpalException);
            }
            Attributes::setReal(*parsed.findAttribute("CURRENT"), -1);
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
            parsed.setType("NONE");
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
        }

        TEST(SpaceChargeConfigTest, BuildsAxisymmetricGridAndSourcePlane) {
            TestableFieldSolverCmd parsed;
            parsed.setType("AXISYMMETRIC");
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
            Attributes::setReal(*parsed.findAttribute("NR"), 10);
            parsed.setNZ(45);

            auto config = buildSpaceChargeConfig(parsed, {});
            ASSERT_TRUE(std::holds_alternative<AxisymmetricRZConfig>(config));
            const auto& defaults = std::get<AxisymmetricRZConfig>(config);
            EXPECT_EQ(defaults.radialCells, 10);
            EXPECT_EQ(defaults.longitudinalCells, 45);
            EXPECT_DOUBLE_EQ(defaults.minimumLongitudinalCellSize, 1e-7);
            EXPECT_FALSE(defaults.dirichletPlane.enabled());
            const auto particleDomain = makeCartesianDomainConfig(config);
            EXPECT_GE(particleDomain.meshSize[2], 45);
            EXPECT_EQ(particleDomain.decomposition, (std::array<bool, 3>{false, false, true}));

            Attributes::setReal(*parsed.findAttribute("MIN_GRID"), 2e-7);
            Attributes::setReal(*parsed.findAttribute("BBOXINCR"), 5);
            TestableEmissionSource source;
            source.enableShiftedPlane(0.02, 3);
            config            = buildSpaceChargeConfig(parsed, {{&source}});
            const auto& plane = std::get<AxisymmetricRZConfig>(config).dirichletPlane;
            EXPECT_EQ(plane.kind, DirichletPlaneType::ShiftedGreen);
            EXPECT_DOUBLE_EQ(plane.planeZ, 0.02);
            EXPECT_EQ(plane.maximumSteps, 3);
            EXPECT_DOUBLE_EQ(
                    std::get<AxisymmetricRZConfig>(config).minimumLongitudinalCellSize, 2e-7);
            EXPECT_DOUBLE_EQ(makeCartesianDomainConfig(config).boundingBoxIncreasePercent, 5);
        }

        TEST(SpaceChargeConfigTest, RejectsIncompatibleAxisymmetricInputs) {
            TestableFieldSolverCmd parsed;
            parsed.setType("AXISYMMETRIC");
            auto& radialCells = *parsed.findAttribute("NR");
            auto& minimumCell = *parsed.findAttribute("MIN_GRID");
            parsed.setNZ(9);
            Attributes::setReal(radialCells, 6.5);
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
            Attributes::setReal(radialCells, std::numeric_limits<int>::max() / 9);
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
            Attributes::setReal(radialCells, 6);
            Attributes::setReal(minimumCell, 0);
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
            Attributes::setReal(minimumCell, 1e-7);
            Attributes::setBool(*parsed.findAttribute("PARFFTX"), true);
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
            Attributes::setBool(*parsed.findAttribute("PARFFTX"), false);

            TestableEmissionSource source;
            Attributes::setBool(*source.findAttribute("ZEROFACE_R0Z"), true);
            auto config = buildSpaceChargeConfig(parsed, {{&source}});
            EXPECT_EQ(
                    std::get<AxisymmetricRZConfig>(config).dirichletPlane.kind,
                    DirichletPlaneType::ImageCharge);
            Attributes::setReal(*source.findAttribute("ZEROFACEPLANEDUMP"), 1);
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {{&source}}), OpalException);
            parsed.setNX(8);
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
            parsed.setType("OPEN");
            parsed.setNY(8);
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
        }

        TEST(SpaceChargeConfigTest, StageSolvesAreOptInWithOrWithoutACathode) {
            TestableFieldSolverCmd parsed;
            parsed.setType("AXISYMMETRIC");
            Attributes::setReal(*parsed.findAttribute("NR"), 8);
            parsed.setNZ(16);
            const auto defaults = buildSpaceChargeConfig(parsed, {});
            EXPECT_FALSE(std::get<AxisymmetricRZConfig>(defaults).rk4StageSolves);
            Attributes::setBool(*parsed.findAttribute("RK4_STAGE_SOLVES"), true);
            const auto free = buildSpaceChargeConfig(parsed, {});
            EXPECT_TRUE(std::get<AxisymmetricRZConfig>(free).rk4StageSolves);

            TestableEmissionSource source;
            Attributes::setBool(*source.findAttribute("ZEROFACE_R0Z"), true);
            Attributes::setReal(*source.findAttribute("R0Z"), 0.02);
            for (bool compatible : {false, true}) {
                Attributes::setBool(*parsed.findAttribute("ASTRA_IMAGE_BPHI"), compatible);
                const auto config = buildSpaceChargeConfig(parsed, {{&source}});
                const auto& rz    = std::get<AxisymmetricRZConfig>(config);
                EXPECT_TRUE(rz.rk4StageSolves);
                EXPECT_EQ(rz.astraImageBphi, compatible);
                EXPECT_TRUE(rz.dirichletPlane.enabled());
                EXPECT_DOUBLE_EQ(rz.dirichletPlane.planeZ, 0.02);
            }
        }

        TEST(SpaceChargeConfigTest, StageSolvesRequireFreshAxisymmetricFields) {
            TestableFieldSolverCmd parsed;
            parsed.setType("AXISYMMETRIC");
            Attributes::setReal(*parsed.findAttribute("NR"), 8);
            parsed.setNZ(16);
            Attributes::setBool(*parsed.findAttribute("RK4_STAGE_SOLVES"), true);
            Attributes::setBool(*parsed.findAttribute("REUSE_FIELDS"), true);
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
            TestableFieldSolverCmd other;
            other.setType("NONE");
            Attributes::setBool(*other.findAttribute("RK4_STAGE_SOLVES"), true);
            EXPECT_THROW((void)buildSpaceChargeConfig(other, {}), OpalException);
        }

        TEST(SpaceChargeConfigTest, AstraImageBphiRequiresAnAxisymmetricCathode) {
            TestableFieldSolverCmd parsed;
            parsed.setType("AXISYMMETRIC");
            Attributes::setReal(*parsed.findAttribute("NR"), 8);
            parsed.setNZ(16);
            TestableEmissionSource source;
            Attributes::setBool(*source.findAttribute("ZEROFACE_R0Z"), true);
            const auto defaults = buildSpaceChargeConfig(parsed, {{&source}});
            EXPECT_FALSE(std::get<AxisymmetricRZConfig>(defaults).astraImageBphi);
            Attributes::setBool(*parsed.findAttribute("ASTRA_IMAGE_BPHI"), true);
            const auto selected = buildSpaceChargeConfig(parsed, {{&source}});
            EXPECT_TRUE(std::get<AxisymmetricRZConfig>(selected).astraImageBphi);
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);

            TestableFieldSolverCmd other;
            other.setType("NONE");
            Attributes::setBool(*other.findAttribute("ASTRA_IMAGE_BPHI"), true);
            EXPECT_THROW((void)buildSpaceChargeConfig(other, {}), OpalException);
        }

        TEST(SpaceChargeConfigTest, AxisymmetricFieldReuseIsOptIn) {
            TestableFieldSolverCmd parsed;
            parsed.setType("AXISYMMETRIC");
            Attributes::setReal(*parsed.findAttribute("NR"), 8);
            parsed.setNZ(16);

            const auto defaults =
                    std::get<AxisymmetricRZConfig>(buildSpaceChargeConfig(parsed, {}));
            EXPECT_FALSE(defaults.reuse.enabled);
            EXPECT_EQ(defaults.reuse.maximumSteps, 8u);
            EXPECT_DOUBLE_EQ(defaults.reuse.maximumTime, 24e-12);
            EXPECT_DOUBLE_EQ(defaults.reuse.tolerance, 0.01);

            Attributes::setBool(*parsed.findAttribute("REUSE_FIELDS"), true);
            Attributes::setReal(*parsed.findAttribute("REUSE_MAXSTEPS"), 5.0);
            Attributes::setReal(*parsed.findAttribute("REUSE_MAXTIME"), 6e-12);
            Attributes::setReal(*parsed.findAttribute("REUSE_TOL"), 0.025);
            const auto selected =
                    std::get<AxisymmetricRZConfig>(buildSpaceChargeConfig(parsed, {}));
            EXPECT_TRUE(selected.reuse.enabled);
            EXPECT_EQ(selected.reuse.maximumSteps, 5u);
            EXPECT_DOUBLE_EQ(selected.reuse.maximumTime, 6e-12);
            EXPECT_DOUBLE_EQ(selected.reuse.tolerance, 0.025);
        }

        TEST(SpaceChargeConfigTest, RejectsInvalidAxisymmetricFieldReuseLimits) {
            constexpr double infinity = std::numeric_limits<double>::infinity();
            constexpr double nan      = std::numeric_limits<double>::quiet_NaN();
            for (const auto& [attribute, value] :
                 {std::pair{"REUSE_MAXSTEPS", 0.0}, std::pair{"REUSE_MAXSTEPS", -1.0},
                  std::pair{"REUSE_MAXSTEPS", 1.5}, std::pair{"REUSE_MAXSTEPS", infinity},
                  std::pair{"REUSE_MAXSTEPS", std::numeric_limits<double>::max()},
                  std::pair{"REUSE_MAXTIME", 0.0}, std::pair{"REUSE_MAXTIME", -1e-12},
                  std::pair{"REUSE_MAXTIME", infinity}, std::pair{"REUSE_MAXTIME", nan},
                  std::pair{"REUSE_TOL", 0.0}, std::pair{"REUSE_TOL", -0.01},
                  std::pair{"REUSE_TOL", 1.0}, std::pair{"REUSE_TOL", 1.1},
                  std::pair{"REUSE_TOL", nan}}) {
                SCOPED_TRACE(::testing::Message() << attribute << '=' << value);
                TestableFieldSolverCmd parsed;
                parsed.setType("AXISYMMETRIC");
                Attributes::setReal(*parsed.findAttribute("NR"), 8);
                parsed.setNZ(16);
                Attributes::setReal(*parsed.findAttribute(attribute), value);
                EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
            }

            AxisymmetricRZConfig config;
            config.radialCells        = 8;
            config.longitudinalCells  = 16;
            config.reuse.maximumSteps = 0;
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(config)), OpalException);
        }

        TEST(SpaceChargeConfigTest, RejectsExplicitAxisymmetricFieldReuseOnOtherSolvers) {
            TestableFieldSolverCmd parsed;
            parsed.setType("OPEN");
            parsed.setNX(8);
            parsed.setNY(8);
            parsed.setNZ(16);
            EXPECT_NO_THROW((void)buildSpaceChargeConfig(parsed, {}));

            // Even explicitly supplying the default is invalid for another solver.
            for (const auto& [attribute, value] :
                 {std::pair{"REUSE_MAXSTEPS", 8.0}, std::pair{"REUSE_MAXTIME", 24e-12},
                  std::pair{"REUSE_TOL", 0.01}}) {
                SCOPED_TRACE(attribute);
                TestableFieldSolverCmd invalid;
                invalid.setType("OPEN");
                invalid.setNX(8);
                invalid.setNY(8);
                invalid.setNZ(16);
                Attributes::setReal(*invalid.findAttribute(attribute), value);
                EXPECT_THROW((void)buildSpaceChargeConfig(invalid, {}), OpalException);
            }
            Attributes::setBool(*parsed.findAttribute("REUSE_FIELDS"), false);
            EXPECT_THROW((void)buildSpaceChargeConfig(parsed, {}), OpalException);
        }

        TEST(SpaceChargeConfigTest, DerivesP3MParticleLayoutAndBoundaryMode) {
            SpaceChargeConfig open = p3mConfig(FieldBoundaryCondition::Open);
            validateSpaceChargeConfig(open);
            const CartesianDomainConfig3D openDomain = makeCartesianDomainConfig(open);
            EXPECT_EQ(openDomain.layoutType, ParticleLayoutType::SpatialOverlap);
            EXPECT_DOUBLE_EQ(openDomain.overlapCutoff, 0.025);
            EXPECT_FALSE(openDomain.periodicParticleBoundary);

            SpaceChargeConfig periodic = p3mConfig(FieldBoundaryCondition::Periodic);
            validateSpaceChargeConfig(periodic);
            EXPECT_TRUE(makeCartesianDomainConfig(periodic).periodicParticleBoundary);
        }

        TEST(SpaceChargeConfigTest, ValidatesP3MCutoffModes) {
            auto config           = p3mConfig(FieldBoundaryCondition::Open);
            config.p3mCutoff      = 0.0;
            config.p3mCutoffCells = 2.0;
            EXPECT_NO_THROW(validateSpaceChargeConfig(SpaceChargeConfig(config)));
            const CartesianDomainConfig3D domain = makeCartesianDomainConfig(config);
            EXPECT_DOUBLE_EQ(domain.overlapCutoff, 0.0);
            EXPECT_DOUBLE_EQ(domain.overlapCutoffCells, 2.0);
            EXPECT_DOUBLE_EQ(makePoissonSolverConfig(config).p3mCutoffCells, 2.0);

            for (const auto& [cutoff, cells] :
                 {std::pair{0.025, 2.0}, std::pair{0.0, -1.0},
                  std::pair{0.0, std::numeric_limits<double>::infinity()}}) {
                config.p3mCutoff      = cutoff;
                config.p3mCutoffCells = cells;
                EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(config)), OpalException);
            }
            config.backend        = PoissonSolverType::Open;
            config.p3mCutoff      = 0.0;
            config.p3mCutoffCells = 2.0;
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(config)), OpalException);

            // The mesh-tied cutoff is the multiple of the largest spacing.
            EXPECT_DOUBLE_EQ(
                    resolveOverlapCutoff<3>(0.0, 2.0, std::array<double, 3>{0.1, 0.4, 0.2}), 0.8);
            EXPECT_DOUBLE_EQ(
                    resolveOverlapCutoff<3>(0.025, 0.0, std::array<double, 3>{0.1, 0.4, 0.2}),
                    0.025);
        }

        TEST(SpaceChargeConfigTest, RejectsInvalidP3MCombinations) {
            auto config      = p3mConfig(FieldBoundaryCondition::Open);
            config.p3mCutoff = 0.0;
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(config)), OpalException);

            config                       = p3mConfig(FieldBoundaryCondition::Open);
            config.boundaryConditions[1] = FieldBoundaryCondition::Periodic;
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(config)), OpalException);

            config                = p3mConfig(FieldBoundaryCondition::Open);
            config.dirichletPlane = {.kind = DirichletPlaneType::ImageCharge};
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(config)), OpalException);
        }

        TEST(SpaceChargeConfigTest, ValidatesRepeatedBunchCopies) {
            CartesianPIC3DConfig open;
            open.backend       = PoissonSolverType::Open;
            open.repeatCount   = 3;
            open.repeatSpacing = 0.0542;
            EXPECT_NO_THROW(validateSpaceChargeConfig(SpaceChargeConfig(open)));
            const PoissonSolverConfig poisson = makePoissonSolverConfig(open);
            EXPECT_EQ(poisson.repeatCount, 3);
            EXPECT_DOUBLE_EQ(poisson.repeatSpacing, 0.0542);

            auto p3m          = p3mConfig(FieldBoundaryCondition::Open);
            p3m.repeatCount   = 2;
            p3m.repeatSpacing = 0.0542;
            EXPECT_NO_THROW(validateSpaceChargeConfig(SpaceChargeConfig(p3m)));

            auto invalid          = open;
            invalid.repeatSpacing = 0.0;
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(invalid)), OpalException);
            invalid             = open;
            invalid.repeatCount = -1;
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(invalid)), OpalException);
            invalid                     = open;
            invalid.dirichletPlane.kind = DirichletPlaneType::ShiftedGreen;
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(invalid)), OpalException);
            auto periodic          = p3mConfig(FieldBoundaryCondition::Periodic);
            periodic.repeatCount   = 1;
            periodic.repeatSpacing = 0.0542;
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(periodic)), OpalException);
        }

        TEST(SpaceChargeConfigTest, P3MAcceptsAnyBinCount) {
            for (auto boundary : {FieldBoundaryCondition::Open, FieldBoundaryCondition::Periodic}) {
                auto config = p3mConfig(boundary);
                config.binning.emplace();
                for (bool adaptive : {true, false}) {
                    config.binning->adaptive = adaptive;
                    for (std::size_t bins : {1u, 2u, 128u}) {
                        config.binning->maximumBins = bins;
                        EXPECT_NO_THROW(validateSpaceChargeConfig(SpaceChargeConfig(config)));
                    }
                }
            }
        }

        TEST(SpaceChargeConfigTest, PairWeightNeedsP3MAndUnitRange) {
            auto config = p3mConfig(FieldBoundaryCondition::Open);
            for (const double weight : {0.0, 0.5, 1.0}) {
                config.loadBalancingPairWeight = weight;
                EXPECT_NO_THROW(validateSpaceChargeConfig(SpaceChargeConfig(config)));
            }
            for (const double weight : {-0.1, 1.5, std::numeric_limits<double>::quiet_NaN()}) {
                config.loadBalancingPairWeight = weight;
                EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(config)), OpalException);
            }

            config.backend                 = PoissonSolverType::Open;
            config.p3mCutoff               = 0.0;
            config.loadBalancingPairWeight = 0.0;
            EXPECT_NO_THROW(validateSpaceChargeConfig(SpaceChargeConfig(config)));
            config.loadBalancingPairWeight = 0.5;
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(config)), OpalException);
        }

        TEST(SpaceChargeConfigTest, P3MShiftedPlaneRequiresOpenDomain) {
            for (auto green : {GreenFunctionType::Standard, GreenFunctionType::Integrated}) {
                auto config           = p3mConfig(FieldBoundaryCondition::Open);
                config.greenFunction  = green;
                config.dirichletPlane = {.kind = DirichletPlaneType::ShiftedGreen, .planeZ = 0.2};
                EXPECT_NO_THROW(validateSpaceChargeConfig(config));
                EXPECT_EQ(
                        makeCartesianDomainConfig(config).layoutType,
                        ParticleLayoutType::SpatialOverlap);
                config.boundaryConditions.fill(FieldBoundaryCondition::Periodic);
                EXPECT_THROW(validateSpaceChargeConfig(config), OpalException);
                config.boundaryConditions.fill(FieldBoundaryCondition::Open);
                config.binning.emplace();
                for (std::size_t bins : {1u, 128u}) {
                    config.binning->maximumBins = bins;
                    EXPECT_NO_THROW(validateSpaceChargeConfig(config));
                }
                config.dirichletPlane.planeDumpFrequency = 1;
                EXPECT_THROW(validateSpaceChargeConfig(config), OpalException);
                config.binning.reset();
                EXPECT_THROW(validateSpaceChargeConfig(config), OpalException);
            }
        }

        TEST(SpaceChargeConfigBuilderTest, BuildsP3MShiftedSourcePlane) {
            Distribution distribution;
            OpalData::getInstance()->define(distribution.clone("P3M_PLANE_TEST_DISTRIBUTION"));
            TestableFieldSolverCmd command;
            command.setType("P3M");
            command.setCutoff(0.025);
            command.setNX(16);
            command.setNY(16);
            command.setNZ(16);
            TestableEmissionSource source;
            source.enableShiftedPlane(0.125, 7);
            const auto config =
                    std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(command, {{&source}}));
            OpalData::getInstance()->erase("P3M_PLANE_TEST_DISTRIBUTION");
            EXPECT_EQ(config.backend, PoissonSolverType::P3M);
            EXPECT_EQ(config.dirichletPlane.kind, DirichletPlaneType::ShiftedGreen);
            EXPECT_DOUBLE_EQ(config.dirichletPlane.planeZ, 0.125);
            EXPECT_EQ(config.dirichletPlane.maximumSteps, 7u);
            EXPECT_DOUBLE_EQ(config.p3mCutoff, 0.025);
        }

        TEST(SpaceChargeConfigTest, DerivesIndependentFFT2D5Domain) {
            FFT2D5Config config;
            config.grid.meshSize       = {16, 18, 20};
            config.grid.decomposition  = {false, false, false};
            config.pipeSizeX           = 0.1;
            config.pipeSizeY           = 0.2;
            config.beamRadius          = 0.01;
            config.referencePathFile   = "design-path.dat";
            SpaceChargeConfig selected = config;
            validateSpaceChargeConfig(selected);

            EXPECT_TRUE(std::holds_alternative<FFT2D5Config>(selected));
            const auto domain = makeCartesianDomainConfig(selected);
            EXPECT_EQ(domain.meshSize, config.grid.meshSize);
            EXPECT_EQ(domain.decomposition, config.grid.decomposition);
            EXPECT_EQ(domain.layoutType, ParticleLayoutType::Spatial);
            EXPECT_FALSE(domain.periodicParticleBoundary);
        }

        TEST(SpaceChargeConfigTest, RejectsUnsupportedDirichletPlaneCombinations) {
            CartesianPIC3DConfig shifted;
            shifted.backend             = PoissonSolverType::Open;
            shifted.dirichletPlane.kind = DirichletPlaneType::ShiftedGreen;
            EXPECT_NO_THROW(validateSpaceChargeConfig(SpaceChargeConfig(shifted)));

            shifted.binning.emplace();
            EXPECT_NO_THROW(validateSpaceChargeConfig(SpaceChargeConfig(shifted)));

            CartesianPIC3DConfig binnedDump;
            binnedDump.backend = PoissonSolverType::Open;
            binnedDump.binning.emplace();
            binnedDump.dirichletPlane.kind               = DirichletPlaneType::ImageCharge;
            binnedDump.dirichletPlane.planeDumpFrequency = 1;
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(binnedDump)), OpalException);
        }

        TEST(SpaceChargeConfigTest, RejectsInvalidEnumValues) {
            CartesianPIC3DConfig cartesian;
            cartesian.backend = static_cast<PoissonSolverType>(255);
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(cartesian)), OpalException);

            cartesian                     = {};
            cartesian.dirichletPlane.kind = static_cast<DirichletPlaneType>(255);
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(cartesian)), OpalException);

            FFT2D5Config fft2d5;
            fft2d5.longitudinalFieldMode = static_cast<FFT2D5LongitudinalFieldMode>(255);
            EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(fft2d5)), OpalException);
        }

        TEST(SpaceChargeConfigBuilderTest, RejectsRecognizedCGBeforeRuntimeConstruction) {
            TestableFieldSolverCmd command;
            command.setType("CG");
            EXPECT_THROW(static_cast<void>(buildSpaceChargeConfig(command, {})), OpalException);
        }

        TEST(SpaceChargeConfigTest, ValidatesPoissonDomainBoundaryMatrix) {
            for (const auto backend :
                 {PoissonSolverType::None, PoissonSolverType::Open, PoissonSolverType::PeriodicFFT,
                  PoissonSolverType::P3M, PoissonSolverType::ConjugateGradient}) {
                for (const auto boundary :
                     {FieldBoundaryCondition::Open, FieldBoundaryCondition::Periodic,
                      FieldBoundaryCondition::Dirichlet}) {
                    PoissonSolverConfig config;
                    config.type      = backend;
                    config.p3mCutoff = backend == PoissonSolverType::P3M ? 0.1 : 0.0;
                    config.boundaryConditions.fill(boundary);
                    const bool accepted = boundary != FieldBoundaryCondition::Dirichlet
                                          && backend != PoissonSolverType::ConjugateGradient
                                          && (backend != PoissonSolverType::Open
                                              || boundary == FieldBoundaryCondition::Open)
                                          && (backend != PoissonSolverType::PeriodicFFT
                                              || boundary == FieldBoundaryCondition::Periodic);
                    if (accepted) {
                        EXPECT_NO_THROW(validatePoissonSolverConfig(config));
                    } else {
                        EXPECT_THROW(validatePoissonSolverConfig(config), OpalException);
                    }
                    config.boundaryConditions[0] = FieldBoundaryCondition::Dirichlet;
                    EXPECT_THROW(validatePoissonSolverConfig(config), OpalException);
                }
            }
        }

        TEST(SpaceChargeConfigTest, ShiftedGreenIsIndependentOfBinningAndKernelDiscretization) {
            CartesianPIC3DConfig config;
            config.backend             = PoissonSolverType::Open;
            config.dirichletPlane.kind = DirichletPlaneType::ShiftedGreen;
            for (auto green : {GreenFunctionType::Standard, GreenFunctionType::Integrated}) {
                config.greenFunction = green;
                config.binning.reset();
                EXPECT_NO_THROW(validateSpaceChargeConfig(config));
                config.binning.emplace();
                EXPECT_NO_THROW(validateSpaceChargeConfig(config));
            }
            config.boundaryConditions.fill(FieldBoundaryCondition::Periodic);
            EXPECT_THROW(validateSpaceChargeConfig(config), OpalException);
        }

        TEST(SpaceChargeConfigBuilderTest, ParserDefersCompatibilityAndReadsCurrentAttributes) {
            TestableFieldSolverCmd command;
            command.setType("P3M");
            command.setNX(8);
            command.setNY(8);
            command.setNZ(8);
            EXPECT_NO_THROW(command.execute());
            // Without RCUT, P3M ties its cutoff to the mesh with the default RCUT_CELLS = 2.
            const auto p3m = std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(command, {}));
            EXPECT_DOUBLE_EQ(p3m.p3mCutoff, 0.0);
            EXPECT_DOUBLE_EQ(p3m.p3mCutoffCells, 2.0);
            command.setType("OPEN");
            EXPECT_EQ(command.getFieldSolverCmdType(), FieldSolverCmdType::OPEN);
            const auto snapshot =
                    std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(command, {}));
            command.setNX(16);
            EXPECT_EQ(snapshot.grid.meshSize[0], 8u);
            EXPECT_EQ(
                    std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(command, {}))
                            .grid.meshSize[0],
                    16u);
        }

        TEST(SpaceChargeConfigBuilderTest, SelectsOneP3MCutoffMode) {
            auto makeCommand = [](const std::string& type) {
                auto command = std::make_unique<TestableFieldSolverCmd>();
                command->setType(type);
                command->setNX(8);
                command->setNY(8);
                command->setNZ(8);
                return command;
            };

            auto fixed = makeCommand("P3M");
            fixed->setCutoff(0.025);
            const auto fixedConfig =
                    std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(*fixed, {}));
            EXPECT_DOUBLE_EQ(fixedConfig.p3mCutoff, 0.025);
            EXPECT_DOUBLE_EQ(fixedConfig.p3mCutoffCells, 0.0);

            auto meshTied = makeCommand("P3M");
            meshTied->setCutoffCells(3.0);
            const auto meshTiedConfig =
                    std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(*meshTied, {}));
            EXPECT_DOUBLE_EQ(meshTiedConfig.p3mCutoff, 0.0);
            EXPECT_DOUBLE_EQ(meshTiedConfig.p3mCutoffCells, 3.0);

            auto both = makeCommand("P3M");
            both->setCutoff(0.025);
            both->setCutoffCells(2.0);
            EXPECT_THROW((void)buildSpaceChargeConfig(*both, {}), OpalException);

            // Other solvers ignore the RCUT_CELLS default but reject an explicit value.
            auto open = makeCommand("OPEN");
            EXPECT_DOUBLE_EQ(
                    std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(*open, {}))
                            .p3mCutoffCells,
                    0.0);
            open->setCutoffCells(2.0);
            EXPECT_THROW((void)buildSpaceChargeConfig(*open, {}), OpalException);
        }

        TEST(SpaceChargeConfigBuilderTest, RejectsInvalidMeshValuesBeforeIntegerConversion) {
            TestableFieldSolverCmd command;
            command.setType("OPEN");
            command.setNY(8);
            command.setNZ(8);
            for (double value :
                 {0.0, -1.0, 8.5, std::numeric_limits<double>::quiet_NaN(),
                  std::numeric_limits<double>::infinity(),
                  double(std::numeric_limits<int>::max()) + 1.0}) {
                command.setNX(value);
                EXPECT_THROW((void)buildSpaceChargeConfig(command, {}), OpalException);
            }
        }

        TEST(SpaceChargeConfigBuilderTest, TakesFFT2D5SliceBatchFromCommandLineOption) {
            TestableFieldSolverCmd command;
            command.setType("FFT2D5");
            command.setNX(8);
            command.setNY(8);
            command.setNZ(8);
            command.setRefPathFileName("design-path.dat");
            const int previous = Options::fft2d5BatchSize;
            // 0 means --2D5BatchSize was not given.
            for (const auto& [option, expected] :
                 {std::pair{0, 64}, std::pair{1, 1}, std::pair{8, 8}}) {
                Options::fft2d5BatchSize = option;
                const auto config = std::get<FFT2D5Config>(buildSpaceChargeConfig(command, {}));
                EXPECT_EQ(config.sliceBatchSize, expected) << "option " << option;
                EXPECT_EQ(config.referencePathFile, "design-path.dat");
            }
            Options::fft2d5BatchSize = previous;

            FFT2D5Config invalid;
            for (const int batch : {-1, 0}) {
                invalid.sliceBatchSize = batch;
                EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(invalid)), OpalException);
            }
        }

    }  // namespace
}  // namespace opalx::spacecharge
