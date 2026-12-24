file(RELATIVE_PATH _relPath "${PROJECT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}")
message(STATUS "Adding unit tests found in ${_relPath}")

add_opalx_test(TestPolynomialTimeDependence USE_GTEST_MAIN)
add_opalx_test(TestSinusoidalTimeDependence USE_GTEST_MAIN)
add_opalx_test(TestSplineTimeDependence USE_GTEST_MAIN)
add_opalx_test(TestQuaternion USE_GTEST_MAIN)
add_opalx_test(TestCoordinateSystemTrafo USE_GTEST_MAIN)
add_opalx_test(TestGeneralElementMapping USE_GTEST_MAIN)
add_opalx_test(TestBeamStop USE_GTEST_MAIN)
add_opalx_test(TestTrackReferenceStep USE_GTEST_MAIN)
add_opalx_test(TestBunchReference USE_GTEST_MAIN)
add_opalx_test(TestBunchReferenceMPI
              SOURCES TestBunchReference.cpp NUM_PROCS 2 TIMEOUT 60 USE_GTEST_MAIN
              ARGS --gtest_filter=BunchReferenceTest.MatchedBeamOfAWeakFocusingRing)
add_opalx_test(TestClosedOrbitFinder USE_GTEST_MAIN)
add_opalx_test(TestMatchedBeam USE_GTEST_MAIN)
