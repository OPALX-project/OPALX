file(RELATIVE_PATH _relPath "${PROJECT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}")
message(STATUS "Adding unit tests found in ${_relPath}")

add_opalx_test(TestDecayChain USE_GTEST_MAIN)

# Native COF/MATCH checks each do substantial ray work in Debug. Keep their
# independent lifecycles in bounded targets, using the standard helper/launcher
# and its unchanged 300-second timeout. Every GTest case runs exactly once.
set(_kv_cases PreservesRetainedCofSnapshot FailedRerunsInvalidateResults)
list(TRANSFORM _kv_cases PREPEND "MatchCommandTest.CoastingKv" OUTPUT_VARIABLE _kv_exclude)
list(JOIN _kv_exclude ":" _kv_exclude)
add_opalx_test(TestMatchCmd USE_GTEST_MAIN LABELS tps
               ARGS --gtest_filter=-${_kv_exclude})
add_opalx_test(TestMatchCmdMPI SOURCES TestMatchCmd.cpp NUM_PROCS 2 USE_GTEST_MAIN LABELS tps
               ARGS --gtest_filter=-${_kv_exclude})
foreach(_case IN LISTS _kv_cases)
  add_opalx_test(TestMatchCmdKv_${_case} SOURCES TestMatchCmd.cpp USE_GTEST_MAIN LABELS tps
                 ARGS --gtest_filter=MatchCommandTest.CoastingKv${_case})
  add_opalx_test(TestMatchCmdKv_${_case}MPI SOURCES TestMatchCmd.cpp NUM_PROCS 2
                 USE_GTEST_MAIN LABELS tps
                 ARGS --gtest_filter=MatchCommandTest.CoastingKv${_case})
endforeach()
