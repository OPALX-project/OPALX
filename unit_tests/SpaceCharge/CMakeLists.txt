file(RELATIVE_PATH _relPath "${PROJECT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}")
message(STATUS "Adding unit tests found in ${_relPath}")

add_opalx_test(TestSpaceChargeConfig USE_GTEST_MAIN)
add_opalx_test(TestAnalytic3DFieldTensor USE_GTEST_MAIN)
add_opalx_test(TestFFT2D5Algorithm USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestAnnularPoissonSolver USE_GTEST_MAIN SINGLE_THREAD)
add_opalx_test(TestAxisymmetricRZIntegration USE_GTEST_MAIN SINGLE_THREAD NUM_PROCS 1)
# Use mpirun -n 4 with the integration executable and one OpenMP thread per rank
# for a manual check when four MPI slots are available.
if(MPIEXEC_EXECUTABLE)
  add_test(NAME TestAxisymmetricRZIntegration2Ranks
           COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                   $<TARGET_FILE:TestAxisymmetricRZIntegration> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(TestAxisymmetricRZIntegration2Ranks PROPERTIES
                       LABELS unit PROCESSORS 2 TIMEOUT 300
                       ENVIRONMENT "OMP_NUM_THREADS=1;OMP_PROC_BIND=FALSE")
endif()
add_opalx_test(TestSpaceChargeSolver USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestParticleBinTraversal USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestCartesianPIC3DComponents USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestCartesianDomainLoadBalancing USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestCartesianDomainUpdaterORB USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestCartesianPIC3DAlgorithms USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestCartesianPIC3DFields USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestPoissonSolver USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestP3MShortRangeParallel USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestFFT2D5Parallel USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestSlicePoisson USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestReferencePath USE_GTEST_MAIN RUN_SERIAL)
add_opalx_test(TestSliceGrid USE_GTEST_MAIN RUN_SERIAL)

