file(RELATIVE_PATH _relPath "${PROJECT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}")
message(STATUS "Adding unit tests found in ${_relPath}")

add_opalx_test(TestSpinTBMTPusher USE_GTEST_MAIN)
add_opalx_test(TestNumericalIntegrator USE_GTEST_MAIN)
add_opalx_test(TestSelfFieldRequestStep USE_GTEST_MAIN)
add_opalx_test(TestBeamBeamStep USE_GTEST_MAIN)
