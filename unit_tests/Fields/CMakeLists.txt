file(RELATIVE_PATH _relPath "${PROJECT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}")
message(STATUS "Adding unit tests found in ${_relPath}")

add_opalx_test(TestFM2DMagnetoStatic USE_GTEST_MAIN)
add_opalx_test(TestAstra1DDynamic USE_GTEST_MAIN)
add_opalx_test(TestAstra1DMagnetoStatic USE_GTEST_MAIN)
add_opalx_test(TestFM2DDynamic USE_GTEST_MAIN)
add_opalx_test(TestFM3DDynamic USE_GTEST_MAIN)
if(BUILD_TESTING AND TARGET TestFM3DDynamic AND MPIEXEC_EXECUTABLE)
  add_test(NAME TestFM3DH5BlockMPI2
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:TestFM3DDynamic> ${MPIEXEC_POSTFLAGS} --gtest_filter=FM3DDynamicTest.H5Block*)
  set_tests_properties(TestFM3DH5BlockMPI2 PROPERTIES
    TIMEOUT 20 PROCESSORS 2 LABELS "unit;mpi;fields"
    ENVIRONMENT "OMP_NUM_THREADS=1;OMP_PROC_BIND=false")
endif()
add_opalx_test(TestG4BL2DMagnetoStatic USE_GTEST_MAIN)
add_opalx_test(TestG4BL3DGrid USE_GTEST_MAIN)
