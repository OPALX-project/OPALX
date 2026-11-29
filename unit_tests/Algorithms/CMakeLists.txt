file(RELATIVE_PATH _relPath "${PROJECT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}")
message(STATUS "Adding unit tests found in ${_relPath}")

add_opalx_test(TestPolynomialTimeDependence USE_GTEST_MAIN)
add_opalx_test(TestSinusoidalTimeDependence USE_GTEST_MAIN)
add_opalx_test(TestSplineTimeDependence USE_GTEST_MAIN)
add_opalx_test(TestQuaternion USE_GTEST_MAIN)
add_opalx_test(TestCoordinateSystemTrafo USE_GTEST_MAIN)
add_opalx_test(TestIndexMap USE_GTEST_MAIN)
add_opalx_test(TestOrbitThreader USE_GTEST_MAIN)
add_opalx_test(TestCyclotronMapCells USE_GTEST_MAIN)
add_opalx_test(TestCyclotronMapCellsMPI SOURCES TestCyclotronMapCells.cpp NUM_PROCS 2 USE_GTEST_MAIN)
add_opalx_test(TestTpsLinearTransferMap USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestSpaceChargeMap USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestSpaceChargeTransport USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestSpaceChargeTransportMPI SOURCES TestSpaceChargeTransport.cpp
               NUM_PROCS 2 USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestDbaKvSpaceCharge USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestDbaKvSpaceChargeMPI SOURCES TestDbaKvSpaceCharge.cpp
               NUM_PROCS 2 USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestSpaceChargeMapMPI SOURCES TestSpaceChargeMap.cpp
               NUM_PROCS 2 USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestTpsLinearTransferMapMPI SOURCES TestTpsLinearTransferMap.cpp
               NUM_PROCS 2 USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestSpectralTunes USE_GTEST_MAIN)
add_opalx_test(TestOneTurnMap USE_GTEST_MAIN)
add_opalx_test(TestTrackReferenceStep USE_GTEST_MAIN)
add_opalx_test(TestRFEventStep USE_GTEST_MAIN)
add_opalx_test(TestRFEventStepMPI SOURCES TestRFEventStep.cpp NUM_PROCS 2 USE_GTEST_MAIN)
add_opalx_test(TestDeviceExternalField USE_GTEST_MAIN)
add_opalx_test(TestBorisStepControl USE_GTEST_MAIN)
add_opalx_test(TestExperimentalBoundarySample USE_GTEST_MAIN)
add_opalx_test(TestPassiveProbe USE_GTEST_MAIN)
add_opalx_test(TestPassiveRingProbe USE_GTEST_MAIN)
add_opalx_test(TestBorisMidpoint USE_GTEST_MAIN)
add_opalx_test(TestClosedOrbitInitialState USE_GTEST_MAIN)
add_opalx_test(TestClosedOrbitSolver USE_GTEST_MAIN)
add_opalx_test(TestMatchedCovariance USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestMatchedCovarianceMPI SOURCES TestMatchedCovariance.cpp NUM_PROCS 2 USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestLinearMapEigenAnalysis USE_GTEST_MAIN)
add_opalx_test(TestCanonicalModes6D USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestCanonicalModes6DMPI SOURCES TestCanonicalModes6D.cpp
               NUM_PROCS 2 USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestTpsClosedOrbitMap USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestTpsClosedOrbitMapMPI SOURCES TestTpsClosedOrbitMap.cpp
               NUM_PROCS 2 USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestStepSizeConfig USE_GTEST_MAIN)

add_opalx_test(TestCyclotronProbe USE_GTEST_MAIN)
add_opalx_test(TestCyclotronProbeMPI SOURCES TestCyclotronProbe.cpp NUM_PROCS 2 USE_GTEST_MAIN)

# The executable uses its own Kokkos lifecycle, but its OPALX/MPI linkage still
# requires the one-rank launcher/uenv on CSCS, even though it never calls MPI_Init.
add_opalx_test(TestTransferMapStorageLifecycle NUM_PROCS 1 LABELS tps)
add_opalx_test(TestTransferMapStorageMPI SOURCES TestOrbitThreader.cpp NUM_PROCS 2
               USE_GTEST_MAIN LABELS tps
               ARGS --gtest_filter=OrbitThreaderTest.TpsCompositionKeepsSharedOverlapAndNonzeroOwnerlessTail:OrbitThreaderTest.CompleteOwnerlessPassSurvivesBuilderAndFailedRecalculation:OrbitThreaderTest.NearCoincidentMapBoundariesShareReferenceStates:OrbitThreaderTest.AppendInvalidatesOwnerlessPassAndSupportsUnmappedConstruction:OrbitThreaderTest.SharedOwnersInvalidateOnAppendAfterCopyAssignmentMergeAndSwap:OrbitThreaderTest.SharedBeamlinePassesKeepIndependentOwnerSnapshots)

add_opalx_test(TestTpsLinearMapAlgebra USE_GTEST_MAIN LABELS tps)
add_opalx_test(TestTpsLinearMapAlgebraMPI SOURCES TestTpsLinearMapAlgebra.cpp
               NUM_PROCS 2 USE_GTEST_MAIN LABELS tps)
