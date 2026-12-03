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
# Keep each independent numerical study bounded in Debug. Every GTest case
# runs exactly once per rank count through the standard test helper/launcher.
# Reserve two CPU slots per rank for the host/OpenMP work; CTest otherwise counts
# a two-rank job as one slot and oversubscribes concurrent numerical studies.
# The one-rank targets are SINGLE_THREAD: these host studies gain nothing from
# more threads, and sharing a core or spare threads slows them down by several
# times, up to the CTest timeout.
set(_dba_studies
    ActualDbaHalfMapsAndMidpointKicksConvergeToKvTransport
    FiniteBunchLengthConvergesToKvReference
    OuterIterationRecoversZeroCurrentAndConvergesToIndependentKvWithNs
    OuterIterationConvergesToIndependentKvAtFineResolution
    OuterIterationPreservesActionsAndAgreesForDifferentSeedsAndDamping
    OuterIterationKeepsPlaneActionsWhenPositivePhaseOrderIsReversed)
list(TRANSFORM _dba_studies PREPEND "DbaKvTest." OUTPUT_VARIABLE _dba_exclude)
list(JOIN _dba_exclude ":" _dba_exclude)
add_opalx_test(TestDbaKvSpaceCharge SINGLE_THREAD USE_GTEST_MAIN LABELS tps
               ARGS --gtest_filter=-${_dba_exclude} PROPERTIES PROCESSORS 2)
add_opalx_test(TestDbaKvSpaceChargeMPI SOURCES TestDbaKvSpaceCharge.cpp
               NUM_PROCS 2 USE_GTEST_MAIN LABELS tps ARGS --gtest_filter=-${_dba_exclude}
               PROPERTIES PROCESSORS 4)
foreach(_study IN LISTS _dba_studies)
  add_opalx_test(TestDbaKvSpaceCharge_${_study} SOURCES TestDbaKvSpaceCharge.cpp
                 SINGLE_THREAD USE_GTEST_MAIN LABELS tps
                 ARGS --gtest_filter=DbaKvTest.${_study} PROPERTIES PROCESSORS 2)
  add_opalx_test(TestDbaKvSpaceCharge_${_study}MPI SOURCES TestDbaKvSpaceCharge.cpp
                 NUM_PROCS 2 USE_GTEST_MAIN LABELS tps ARGS --gtest_filter=DbaKvTest.${_study}
                 PROPERTIES PROCESSORS 4)
endforeach()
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
add_opalx_test(TestExternalFieldTiming USE_GTEST_MAIN)
add_opalx_test(TestTrackingTiming USE_GTEST_MAIN)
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

# Unintegrated 6D/finite-bunch prototypes retain their numerical tests without
# shipping code or headers in the production library or installation.
add_library(opalx_match_prototypes STATIC
    support/CanonicalModes6D.cpp support/FiniteBunchTransport.cpp)
target_include_directories(opalx_match_prototypes PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(opalx_match_prototypes PUBLIC opalx PRIVATE OPALX::lapacke)
foreach(_target TestCanonicalModes6D TestCanonicalModes6DMPI
        TestSpaceChargeTransport TestSpaceChargeTransportMPI
        TestDbaKvSpaceCharge TestDbaKvSpaceChargeMPI)
  target_link_libraries(${_target} PRIVATE opalx_match_prototypes)
endforeach()
foreach(_study IN LISTS _dba_studies)
  target_link_libraries(TestDbaKvSpaceCharge_${_study} PRIVATE opalx_match_prototypes)
  target_link_libraries(TestDbaKvSpaceCharge_${_study}MPI PRIVATE opalx_match_prototypes)
endforeach()
