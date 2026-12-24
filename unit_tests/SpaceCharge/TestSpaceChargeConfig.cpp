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
 *
 * `SpaceChargeConfigBuilderTest` starts from parsed `FIELDSOLVER` and `EMISSIONSOURCE` commands:
 * the P3M shifted source plane, the choice between `RCUT` and `RCUT_CELLS` (by default a
 * mesh-tied cutoff of two cells), early rejection of `TYPE=CG` and of invalid mesh sizes,
 * leaving compatibility checks to the validation step, and `TYPE=FFT2D5` with its positive
 * `SLICEBATCH`, required `REFPATHFNAME`, longitudinal slabs only and no binning. `TYPE=KV`
 * takes a `CURRENT` that is not negative, no mesh and no binning.
 *
 * The tests use configuration structs and command objects only; no particles or fields are
 * created.
 */

#include <gtest/gtest.h>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <variant>

#include "../KeywordObjects.h"
#include "AbstractObjects/OpalData.h"
#include "Attributes/Attributes.h"
#include "SpaceCharge/SpaceChargeConfig.h"
#include "SpaceCharge/SpaceChargeConfigBuilder.h"
#include "Structure/EmissionSource.h"
#include "Structure/FieldSolverCmd.h"
#include "Utilities/OpalException.h"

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
            void setReferencePath(const std::string& fileName) {
                Attributes::setString(itsAttr[FIELDSOLVER::REFPATHFNAME], fileName);
            }
            void setSliceBatch(double batch) {
                Attributes::setReal(itsAttr[FIELDSOLVER::SLICEBATCH], batch);
            }
            void setParallelDimensions(bool x, bool y, bool z) {
                Attributes::setBool(itsAttr[FIELDSOLVER::PARFFTX], x);
                Attributes::setBool(itsAttr[FIELDSOLVER::PARFFTY], y);
                Attributes::setBool(itsAttr[FIELDSOLVER::PARFFTZ], z);
            }
            void setCurrent(double current) {
                Attributes::setReal(itsAttr[FIELDSOLVER::CURRENT], current);
            }
            void setBinsName(const std::string& name) {
                Attributes::setString(itsAttr[FIELDSOLVER::BINS], name);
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
            TestableFieldSolverCmd command;
            command.setType("P3M");
            command.setCutoff(0.025);
            command.setNX(16);
            command.setNY(16);
            command.setNZ(16);
            TestableEmissionSource source;
            source.enableShiftedPlane(0.125, 7);
            const auto config = std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(
                    opalx::test::valuesOf(command), std::nullopt, {opalx::test::valuesOf(source)},
                    {}, 0, 0.05, 0.0));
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

        TEST(SpaceChargeConfigBuilderTest, ReadsFFT2D5SliceBatch) {
            TestableFieldSolverCmd command;
            command.setType("FFT2D5");
            command.setNX(8);
            command.setNY(8);
            command.setNZ(8);
            command.setReferencePath("design-path.dat");
            auto build = [&command] {
                return std::get<FFT2D5Config>(buildSpaceChargeConfig(
                        opalx::test::valuesOf(command), std::nullopt, {}, {}, 0, 0.05, 0.0));
            };
            const FFT2D5Config defaults = build();
            EXPECT_EQ(defaults.sliceBatchSize, 64);
            EXPECT_EQ(defaults.referencePathFile, "design-path.dat");
            for (const int batch : {1, 8}) {
                command.setSliceBatch(batch);
                EXPECT_EQ(build().sliceBatchSize, batch);
            }
            for (const double invalid :
                 {-1.0, 0.0, 2.5, std::numeric_limits<double>::quiet_NaN()}) {
                command.setSliceBatch(invalid);
                EXPECT_THROW((void)build(), OpalException);
            }

            for (const int batch : {-1, 0}) {
                FFT2D5Config invalid   = defaults;
                invalid.sliceBatchSize = batch;
                EXPECT_THROW(validateSpaceChargeConfig(SpaceChargeConfig(invalid)), OpalException);
            }
        }

        TEST(SpaceChargeConfigBuilderTest, KvNeedsACurrentButNoMesh) {
            TestableFieldSolverCmd command;
            command.setType("KV");
            auto build = [&command] {
                return buildSpaceChargeConfig(
                        opalx::test::valuesOf(command), std::nullopt, {}, {}, 0, 0.05, 0.0);
            };
            EXPECT_EQ(std::get<KvConfig>(build()).current, 0.0);
            command.setCurrent(100.0);
            EXPECT_EQ(std::get<KvConfig>(build()).current, 100.0);
            EXPECT_EQ(
                    makeCartesianDomainConfig(build()).meshSize,
                    CartesianDomainConfig3D{}.meshSize);
            for (const double invalid : {-1.0, std::numeric_limits<double>::quiet_NaN()}) {
                command.setCurrent(invalid);
                EXPECT_THROW((void)build(), OpalException);
            }
            command.setCurrent(100.0);
            command.setBinsName("BINS");
            EXPECT_THROW((void)build(), OpalException);
        }

        TEST(SpaceChargeConfigBuilderTest, FFT2D5AcceptsOnlyLongitudinalSlabsAndNoBinning) {
            TestableFieldSolverCmd command;
            command.setType("FFT2D5");
            command.setNX(8);
            command.setNY(8);
            command.setNZ(8);
            command.setReferencePath("design-path.dat");
            const auto build = [&command] {
                return buildSpaceChargeConfig(
                        opalx::test::valuesOf(command), std::nullopt, {}, {}, 0, 0.05, 0.0);
            };
            // PARFFTZ stays on: without it the builder asks IPPL for the rank count.
            command.setParallelDimensions(false, false, true);
            EXPECT_NO_THROW((void)build());
            command.setParallelDimensions(true, false, true);
            EXPECT_THROW((void)build(), OpalException);
            command.setParallelDimensions(false, false, true);
            command.setBinsName("UNUSED_BINNING");
            EXPECT_THROW((void)build(), OpalException);
        }

        TEST(SpaceChargeConfigBuilderTest, FFT2D5RequiresReferencePathFile) {
            TestableFieldSolverCmd command;
            command.setType("FFT2D5");
            command.setNX(8);
            command.setNY(8);
            command.setNZ(8);
            try {
                (void)buildSpaceChargeConfig(
                        opalx::test::valuesOf(command), std::nullopt, {}, {}, 0, 0.05, 0.0);
                FAIL() << "TYPE=FFT2D5 without REFPATHFNAME was accepted.";
            } catch (const OpalException& error) {
                EXPECT_NE(error.what().find("REFPATHFNAME"), std::string::npos) << error.what();
            }
        }

        TEST(SpaceChargeConfigBuilderTest, RejectsRecognizedCGBeforeRuntimeConstruction) {
            TestableFieldSolverCmd command;
            command.setType("CG");
            EXPECT_THROW(
                    static_cast<void>(buildSpaceChargeConfig(
                            opalx::test::valuesOf(command), std::nullopt, {}, {}, 0, 0.05, 0.0)),
                    OpalException);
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
            const auto p3m = std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(
                    opalx::test::valuesOf(command), std::nullopt, {}, {}, 0, 0.05, 0.0));
            EXPECT_DOUBLE_EQ(p3m.p3mCutoff, 0.0);
            EXPECT_DOUBLE_EQ(p3m.p3mCutoffCells, 2.0);
            command.setType("OPEN");
            EXPECT_EQ(
                    FieldSolverCmd::getFieldSolverCmdType(opalx::test::valuesOf(command)),
                    FieldSolverCmdType::OPEN);
            const auto snapshot = std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(
                    opalx::test::valuesOf(command), std::nullopt, {}, {}, 0, 0.05, 0.0));
            command.setNX(16);
            EXPECT_EQ(snapshot.grid.meshSize[0], 8u);
            EXPECT_EQ(
                    std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(
                                                           opalx::test::valuesOf(command),
                                                           std::nullopt, {}, {}, 0, 0.05, 0.0))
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
            const auto fixedConfig = std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(
                    opalx::test::valuesOf(*fixed), std::nullopt, {}, {}, 0, 0.05, 0.0));
            EXPECT_DOUBLE_EQ(fixedConfig.p3mCutoff, 0.025);
            EXPECT_DOUBLE_EQ(fixedConfig.p3mCutoffCells, 0.0);

            auto meshTied = makeCommand("P3M");
            meshTied->setCutoffCells(3.0);
            const auto meshTiedConfig = std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(
                    opalx::test::valuesOf(*meshTied), std::nullopt, {}, {}, 0, 0.05, 0.0));
            EXPECT_DOUBLE_EQ(meshTiedConfig.p3mCutoff, 0.0);
            EXPECT_DOUBLE_EQ(meshTiedConfig.p3mCutoffCells, 3.0);

            auto both = makeCommand("P3M");
            both->setCutoff(0.025);
            both->setCutoffCells(2.0);
            EXPECT_THROW(
                    (void)buildSpaceChargeConfig(
                            opalx::test::valuesOf(*both), std::nullopt, {}, {}, 0, 0.05, 0.0),
                    OpalException);

            // Other solvers ignore the RCUT_CELLS default but reject an explicit value.
            auto open = makeCommand("OPEN");
            EXPECT_DOUBLE_EQ(
                    std::get<CartesianPIC3DConfig>(buildSpaceChargeConfig(
                                                           opalx::test::valuesOf(*open),
                                                           std::nullopt, {}, {}, 0, 0.05, 0.0))
                            .p3mCutoffCells,
                    0.0);
            open->setCutoffCells(2.0);
            EXPECT_THROW(
                    (void)buildSpaceChargeConfig(
                            opalx::test::valuesOf(*open), std::nullopt, {}, {}, 0, 0.05, 0.0),
                    OpalException);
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
                EXPECT_THROW(
                        (void)buildSpaceChargeConfig(
                                opalx::test::valuesOf(command), std::nullopt, {}, {}, 0, 0.05, 0.0),
                        OpalException);
            }
        }

    }  // namespace
}  // namespace opalx::spacecharge
