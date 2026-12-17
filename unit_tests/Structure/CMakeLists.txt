file(RELATIVE_PATH _relPath "${PROJECT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}")
message(STATUS "Adding unit tests found in ${_relPath}")

add_opalx_test(TestBinningCmd USE_GTEST_MAIN)
add_opalx_test(TestBinConfigWriter USE_GTEST_MAIN)
add_opalx_test(TestDirichletPlaneWriter USE_GTEST_MAIN)
add_opalx_test(TestLaser USE_GTEST_MAIN)
add_opalx_test(TestBeam USE_GTEST_MAIN)
# Collective I/O on any rank count; by hand on two: mpirun -n 2 ./TestBeamBeamDiagnosticsWriter
add_opalx_test(TestBeamBeamDiagnosticsWriter USE_GTEST_MAIN TIMEOUT 30)
add_opalx_test(TestLossDataSink USE_GTEST_MAIN)
add_opalx_test(TestLossDataSinkMPI
              SOURCES TestLossDataSink.cpp NUM_PROCS 2 TIMEOUT 60 USE_GTEST_MAIN
              ARGS --gtest_filter=LossDataSinkTest.EmptySinkDestructionIsRankLocal:LossDataSinkTest.EmptySinkUnwindingIsRankLocal:LossDataSinkTest.AsciiCreationDecisionIsCollectiveAcrossFileViews:LossDataSinkTest.OutputInspectionFailureIsCollective:LossDataSinkTest.TurnOnOneRankOnlyIsOneStep)
add_opalx_test(TestMeshGenerator USE_GTEST_MAIN)
add_opalx_test(TestDataSinkStepOutput USE_GTEST_MAIN)
add_opalx_test(TestDataSinkChargeDensity USE_GTEST_MAIN)
