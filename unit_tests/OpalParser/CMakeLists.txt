add_opalx_test(TestMacro LABELS parser)

# Keep the driver outside MPI: each case launches a separate OPALX job so an
# expected MPI_Abort cannot terminate the driver or the other test cases.
# All input fixtures are embedded in C++; register coverage without Python.
add_executable(TestParseOnlyCLI TestParseOnlyCLI.cpp)
target_link_libraries(TestParseOnlyCLI PRIVATE GTest::gtest MPI::MPI_CXX opalx_test_support)
target_compile_features(TestParseOnlyCLI PRIVATE cxx_std_20)
add_dependencies(TestParseOnlyCLI opalx_exe)

if(BUILD_TESTING)
  set(_parse_only_launcher)
  if(MPIEXEC_EXECUTABLE)
    set(_parse_only_launcher ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1
                             ${MPIEXEC_PREFLAGS})
  endif()
  add_test(NAME ParseOnlyCLI
    COMMAND TestParseOnlyCLI "$<TARGET_FILE:opalx_exe>" --launcher ${_parse_only_launcher})
  set_tests_properties(ParseOnlyCLI PROPERTIES TIMEOUT 180 LABELS "integration;parser")
endif()
