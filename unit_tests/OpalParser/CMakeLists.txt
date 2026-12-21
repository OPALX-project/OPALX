add_opalx_test(TestMacro LABELS parser)

# Keep the driver outside MPI: each case launches a separate OPALX job so an
# expected MPI_Abort cannot terminate the driver or the other test cases.
# All input fixtures are embedded in C++; register coverage without Python.
add_executable(TestParseOnlyCLI TestParseOnlyCLI.cpp)
# The driver uses no MPI API. Linking MPI here would require its shared libraries
# before the child launcher can establish the MPI runtime environment.
target_link_libraries(TestParseOnlyCLI PRIVATE GTest::gtest opalx_test_support)
# TemporaryDirectory declares an unused MPI overload; only its headers are needed.
target_include_directories(TestParseOnlyCLI SYSTEM PRIVATE ${MPI_CXX_INCLUDE_DIRS})
# Prevent MPI headers from introducing unused C++ binding symbols into the driver.
target_compile_definitions(TestParseOnlyCLI PRIVATE OMPI_SKIP_MPICXX=1 MPICH_SKIP_MPICXX=1)
target_compile_features(TestParseOnlyCLI PRIVATE cxx_std_20)
add_dependencies(TestParseOnlyCLI opalx_exe)

if(BUILD_TESTING)
  # Launch every isolated OPALX process through MPI so site-specific runtime
  # environments (for example MPI library paths) are set up by the launcher.
  set(_parse_only_launcher)
  if(MPIEXEC_EXECUTABLE)
    set(_parse_only_launcher ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1
                             ${MPIEXEC_PREFLAGS})
  endif()
  add_test(NAME ParseOnlyCLI
    COMMAND TestParseOnlyCLI "$<TARGET_FILE:opalx_exe>" --launcher ${_parse_only_launcher})
  set_tests_properties(ParseOnlyCLI PROPERTIES TIMEOUT 180 LABELS "integration;parser")
endif()
