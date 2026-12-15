file(RELATIVE_PATH _relPath "${PROJECT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}")
message(STATUS "Adding unit tests found in ${_relPath}")

add_opalx_test(TestDecayChain USE_GTEST_MAIN)
add_opalx_test(TestTrackRK4 SINGLE_THREAD USE_GTEST_MAIN)
add_opalx_test(TestTrackRK4MPI SOURCES TestTrackRK4.cpp NUM_PROCS 2 SINGLE_THREAD USE_GTEST_MAIN)

# Keep independent COF/MATCH lifecycles in bounded targets through the standard
# helper/launcher. Reserve two CPU slots per rank for the host/OpenMP work;
# timeout and MPI commands are unchanged. Every GTest case runs exactly once.
# The one-rank KV targets are SINGLE_THREAD, as the DbaKv studies in
# ../Algorithms are.
set(_kv_cases PreservesRetainedCofSnapshot FailedRerunsInvalidateResults)
list(TRANSFORM _kv_cases PREPEND "MatchCommandTest.CoastingKv" OUTPUT_VARIABLE _kv_exclude)
list(JOIN _kv_exclude ":" _kv_exclude)
add_opalx_test(TestMatchCmd USE_GTEST_MAIN LABELS tps
               ARGS --gtest_filter=-${_kv_exclude})
add_opalx_test(TestMatchCmdMPI SOURCES TestMatchCmd.cpp NUM_PROCS 2 USE_GTEST_MAIN LABELS tps
               ARGS --gtest_filter=-${_kv_exclude})
foreach(_case IN LISTS _kv_cases)
  add_opalx_test(TestMatchCmdKv_${_case} SOURCES TestMatchCmd.cpp
                 SINGLE_THREAD USE_GTEST_MAIN LABELS tps
                 ARGS --gtest_filter=MatchCommandTest.CoastingKv${_case}
                 PROPERTIES PROCESSORS 2)
  add_opalx_test(TestMatchCmdKv_${_case}MPI SOURCES TestMatchCmd.cpp NUM_PROCS 2
                 USE_GTEST_MAIN LABELS tps
                 ARGS --gtest_filter=MatchCommandTest.CoastingKv${_case}
                 PROPERTIES PROCESSORS 4)
endforeach()
