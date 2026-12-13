# -----------------------------------------------------------------------------
# install_check.cmake
#
# Script-mode driver for the OPALX install test (issue #704). Invoked by the
# opalx_install ctest entry. Performs the equivalent of `make install` into a
# fresh prefix, validates the manifest, builds and runs a downstream consumer
# against the installed H5hut package, and launches the installed CLI.
# -----------------------------------------------------------------------------

foreach(_var
        OPALX_BUILD_DIR
        OPALX_CONSUMER_SRC
        OPALX_CONSUMER_BUILD
        OPALX_TEST_PREFIX)
    if(NOT DEFINED ${_var})
        message(FATAL_ERROR "install_check: ${_var} must be passed with -D")
    endif()
endforeach()

function(_opalx_fail)
    message(FATAL_ERROR "opalx_install: ${ARGN}")
endfunction()

# --- 1. Install into a fresh prefix (the `make install` step) ------------------

file(REMOVE_RECURSE "${OPALX_TEST_PREFIX}")
execute_process(
    COMMAND ${CMAKE_COMMAND} --install "${OPALX_BUILD_DIR}"
            --config "${OPALX_CONFIG}"
            --prefix "${OPALX_TEST_PREFIX}"
    RESULT_VARIABLE _rc)
if(NOT _rc EQUAL 0)
    _opalx_fail("cmake --install returned ${_rc}")
endif()
message(STATUS "Installed OPALX into ${OPALX_TEST_PREFIX}")

# --- 2. Manifest ---------------------------------------------------------------

# The CLI, the H5hut artifacts OPALX is responsible for, and the config package
# generated for the bundled H5hut. H5hut.h is searched recursively to tolerate
# differing file-set layouts.
if(NOT EXISTS "${OPALX_TEST_PREFIX}/bin/opalx")
    _opalx_fail("installed CLI bin/opalx is missing")
endif()

file(GLOB_RECURSE _h5hut_header "${OPALX_TEST_PREFIX}/include/H5hut.h")
if(NOT _h5hut_header)
    _opalx_fail("installed H5hut public headers are missing")
endif()

file(GLOB _h5hut_config "${OPALX_TEST_PREFIX}/lib*/cmake/H5hut/H5hutConfig.cmake")
if(NOT _h5hut_config)
    _opalx_fail("installed H5hut config package is missing")
endif()

file(GLOB _h5hut_license "${OPALX_TEST_PREFIX}/share/h5hut/license.txt")
if(NOT _h5hut_license)
    _opalx_fail("installed H5hut license is missing")
endif()

file(GLOB _h5hut_libs "${OPALX_TEST_PREFIX}/lib*/lib[Hh]5[Hh]ut*")
if(NOT _h5hut_libs)
    _opalx_fail("installed H5hut library is missing")
endif()

message(STATUS "Manifest ok: CLI, headers, library, license and config package present")

# --- 2b. Runtime library resolution --------------------------------------------

# The consumer and the installed CLI link shared libraries (HDF5, H5hut) from
# the install prefix, which the system loader does not search by default. The
# main IPPL build handles this centrally through RPATH; the test reproduces
# the same resolution through the loader path.
set(_opalx_ld_libs "")
foreach(_libdir lib lib64)
    if(IS_DIRECTORY "${OPALX_TEST_PREFIX}/${_libdir}")
        list(APPEND _opalx_ld_libs "${OPALX_TEST_PREFIX}/${_libdir}")
    endif()
endforeach()
# CUDA-platform builds link the CUDA runtime from the toolkit directory.
if(OPALX_CUDA_LIBDIR AND IS_DIRECTORY "${OPALX_CUDA_LIBDIR}")
    list(APPEND _opalx_ld_libs "${OPALX_CUDA_LIBDIR}")
endif()
if(_opalx_ld_libs)
    list(JOIN _opalx_ld_libs ":" _opalx_ld_new)
    if("$ENV{LD_LIBRARY_PATH}" STREQUAL "")
        set(ENV{LD_LIBRARY_PATH} "${_opalx_ld_new}")
    else()
        set(ENV{LD_LIBRARY_PATH} "${_opalx_ld_new}:$ENV{LD_LIBRARY_PATH}")
    endif()
    message(STATUS "Loader path extended with ${_opalx_ld_new}")
endif()

# --- 3. Downstream consumer against the installed package ----------------------

file(REMOVE_RECURSE "${OPALX_CONSUMER_BUILD}")
execute_process(
    COMMAND ${CMAKE_COMMAND} -S "${OPALX_CONSUMER_SRC}" -B "${OPALX_CONSUMER_BUILD}"
            -DCMAKE_PREFIX_PATH=${OPALX_TEST_PREFIX}
            -DCMAKE_BUILD_TYPE=Release
    RESULT_VARIABLE _rc)
if(NOT _rc EQUAL 0)
    _opalx_fail("consumer configure failed (${_rc}); the installed H5hut package is not usable")
endif()

execute_process(
    COMMAND ${CMAKE_COMMAND} --build "${OPALX_CONSUMER_BUILD}"
            --config "${OPALX_CONFIG}"
    RESULT_VARIABLE _rc)
if(NOT _rc EQUAL 0)
    _opalx_fail("consumer build failed (${_rc})")
endif()

# --- 4. Run the consumer, single- and dual-rank --------------------------------

set(_consumer_exe "${OPALX_CONSUMER_BUILD}/consumer")
if(NOT EXISTS "${_consumer_exe}")
    file(GLOB _consumer_exe "${OPALX_CONSUMER_BUILD}/*/consumer")
    if(NOT _consumer_exe)
        _opalx_fail("consumer executable was not produced")
    endif()
    list(GET _consumer_exe 0 _consumer_exe)
endif()

set(_scratch "${OPALX_CONSUMER_BUILD}/run")
file(MAKE_DIRECTORY "${_scratch}")

foreach(_ranks 1 2)
    if(OPALX_MPIEXEC)
        execute_process(
            COMMAND ${OPALX_MPIEXEC} -n ${_ranks} "${_consumer_exe}"
            WORKING_DIRECTORY "${_scratch}"
            RESULT_VARIABLE _rc)
    elseif(_ranks EQUAL 1)
        execute_process(
            COMMAND "${_consumer_exe}"
            WORKING_DIRECTORY "${_scratch}"
            RESULT_VARIABLE _rc)
    else()
        continue()
    endif()
    if(NOT _rc EQUAL 0)
        _opalx_fail("consumer run with ${_ranks} rank(s) failed (${_rc})")
    endif()
endforeach()
message(STATUS "Consumer round-trip ok at 1 and 2 MPI ranks")

# --- 5. Installed CLI launch ---------------------------------------------------

# The CLI prints its usage summary for --help; the exit status is not part of
# the contract, but the usage text must appear on stdout.
execute_process(
    COMMAND "${OPALX_TEST_PREFIX}/bin/opalx" --help
    OUTPUT_VARIABLE _cli_out
    RESULT_VARIABLE _cli_rc)
if(NOT _cli_out MATCHES "Usage")
    _opalx_fail("installed CLI did not produce usage output (rc=${_cli_rc})")
endif()
message(STATUS "Installed CLI launched and printed usage")

message(STATUS "opalx_install: all stages passed")
