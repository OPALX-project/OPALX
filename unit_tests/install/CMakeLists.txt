# -----------------------------------------------------------------------------
# install/CMakeLists.txt
#
# Registers the end-to-end install test for issue #704. The test performs the
# equivalent of `make install` into a fresh prefix, validates the manifest,
# then configures, builds and runs a downstream consumer project against the
# installed H5hut package, and finally launches the installed CLI. It is a
# plain ctest entry so the existing CI ctest invocation picks it up without
# any workflow changes.
# -----------------------------------------------------------------------------

# The installed CLI links the CUDA runtime on CUDA platforms; the toolkit's
# library directory (known to the top-level CUDAToolkit discovery) is passed to
# the driver so the loader can resolve it.
set(_opalx_cuda_libdir "")
if(DEFINED CUDAToolkit_LIBRARY_DIR AND CUDAToolkit_LIBRARY_DIR)
    set(_opalx_cuda_libdir "${CUDAToolkit_LIBRARY_DIR}")
endif()

# The driver is invoked through a plain `cmake` command name rather than
# ${CMAKE_COMMAND}: ctest resolves it from PATH at runtime. CI systems that
# configure and test in different environments (e.g. a uenv build stage and a
# baremetal test stage) would otherwise record a configure-time path that does
# not exist when the tests run.
add_test(
    NAME opalx_install
    COMMAND cmake
        -DOPALX_BUILD_DIR:PATH=${PROJECT_BINARY_DIR}
        -DOPALX_CONSUMER_SRC:PATH=${CMAKE_CURRENT_SOURCE_DIR}/consumer
        -DOPALX_CONSUMER_BUILD:PATH=${CMAKE_CURRENT_BINARY_DIR}/consumer-build
        -DOPALX_TEST_PREFIX:PATH=${CMAKE_CURRENT_BINARY_DIR}/install-prefix
        -DOPALX_CONFIG:STRING=$<CONFIG>
        -DOPALX_MPIEXEC:FILEPATH=${MPIEXEC_EXECUTABLE}
        -DOPALX_CUDA_LIBDIR:PATH=${_opalx_cuda_libdir}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/install_check.cmake)

set_tests_properties(opalx_install PROPERTIES
    TIMEOUT 900
    LABELS "install")
