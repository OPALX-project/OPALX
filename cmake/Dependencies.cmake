# -----------------------------------------------------------------------------
# Dependencies.cmake
# ~~~
#
# Resolves third-party libraries: Kokkos and Heffte.
#
# Not responsible for:
#   - Selecting platform backends            → Platforms.cmake
#   - Enabling compiler flags                → CompilerOptions.cmake
#   - Version variables or target creation   → Version.cmake / src/
#
# ~~~
# -----------------------------------------------------------------------------
set(FETCHCONTENT_BASE_DIR "${PROJECT_BINARY_DIR}/_deps")
set(FETCHCONTENT_UPDATES_DISCONNECTED ON) # opt out of auto-updates
set(FETCHCONTENT_QUIET ON)

include(FetchContent)
include(CheckCCompilerFlag)
include(LapackDependency)

# ------------------------------------------------------------------------------
# MPI
# ------------------------------------------------------------------------------
find_package(MPI REQUIRED COMPONENTS C CXX)
colour_message(STATUS ${Green} "✅ MPI found ${MPI_CXX_VERSION}")

# ------------------------------------------------------------------------------
# CUDA
# ------------------------------------------------------------------------------
if("CUDA" IN_LIST IPPL_PLATFORMS)
  find_package(CUDAToolkit REQUIRED)
  colour_message(STATUS ${Green}
                 "✅ CUDA platform requested and CUDAToolkit found ${CUDAToolkit_VERSION}")
endif()

# ------------------------------------------------------------------------------
# OpenMP
# ------------------------------------------------------------------------------
if("OPENMP" IN_LIST IPPL_PLATFORMS)
  find_package(OpenMP REQUIRED)
  colour_message(STATUS ${Green} "✅ OpenMP platform requested OpenMP found ${OPENMP_VERSION}")
endif()

# ------------------------------------------------------------------------------
# Utility function to clear a list of vars one by one
# ------------------------------------------------------------------------------
function(unset_vars)
  foreach(VAR IN LISTS ARGN)
    unset(${VAR} PARENT_SCOPE)
  endforeach()
endfunction()

# ------------------------------------------------------------------------------
# Utility function to get git tag/sha/version from version string
# ------------------------------------------------------------------------------
function(extract_git_label VERSION_STRING RESULT_VAR)
  if("${${VERSION_STRING}}" MATCHES "^git\\.(.+)$")
    set(${RESULT_VAR} "${CMAKE_MATCH_1}" PARENT_SCOPE)
  else()
    unset(${RESULT_VAR} PARENT_SCOPE)
  endif()
endfunction()

# ------------------------------------------------------------------------------
# Utility function to get git tags from a repo before downloading (unused currently)
# ------------------------------------------------------------------------------
function(get_git_tags GIT_REPOSITORY RESULT_VAR)
  message("Fetching git tags for repo ${GIT_REPOSITORY}")
  execute_process(
    COMMAND git -c versionsort.suffix=- ls-remote --tags --sort=v:refname ${GIT_REPOSITORY}
    COMMAND cut --delimiter=/ --fields=3
    COMMAND grep -Po "^[\\d.]+$"
    OUTPUT_VARIABLE GIT_TAGS
    OUTPUT_STRIP_TRAILING_WHITESPACE)

  # Convert the output string into a CMake list
  string(REPLACE "\n" ";" GIT_TAGS_LIST "${GIT_TAGS}")
  set(${RESULT_VAR} "${GIT_TAGS_LIST}" PARENT_SCOPE)
endfunction()

# ------------------------------------------------------------------------------
# IPPL library
# ------------------------------------------------------------------------------
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if ("${IPPL_PLATFORMS}" STREQUAL "CUDA")
    set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -Wno-deprecated-gpu-targets")
endif()

# Disable compile time assert (used by IPPL)
add_definitions (-DNOCTAssert)

# Allow user to specify branch/tag, default to master. Numeric release versions such as
# 3.5.0 are accepted as shorthand for IPPL-3.5.0.
set(IPPL_GIT_TAG "master" CACHE STRING "Branch, tag, commit, or release version for IPPL (default: master)")
set(_opalx_ippl_fetch_ref "${IPPL_GIT_TAG}")
if("${_opalx_ippl_fetch_ref}" MATCHES "^[0-9]+(\\.[0-9]+)*$")
    set(_opalx_ippl_fetch_ref "IPPL-${_opalx_ippl_fetch_ref}")
endif()
string(REGEX MATCH "^[0-9a-fA-F]+$" _opalx_ippl_fetch_ref_hex "${_opalx_ippl_fetch_ref}")
string(LENGTH "${_opalx_ippl_fetch_ref}" _opalx_ippl_fetch_ref_length)
set(_opalx_ippl_git_shallow TRUE)
if(_opalx_ippl_fetch_ref_hex AND _opalx_ippl_fetch_ref_length EQUAL 40)
    set(_opalx_ippl_git_shallow FALSE)
endif()

if("${_opalx_ippl_fetch_ref}" STREQUAL "${IPPL_GIT_TAG}")
    message(STATUS "Fetching IPPL ref: ${_opalx_ippl_fetch_ref}")
else()
    message(STATUS "Fetching IPPL ref: ${_opalx_ippl_fetch_ref} (from IPPL_GIT_TAG=${IPPL_GIT_TAG})")
endif()
message(STATUS "IPPL shallow fetch: ${_opalx_ippl_git_shallow}")

FetchContent_Declare(
    IPPL
    GIT_REPOSITORY https://github.com/IPPL-framework/ippl.git
    GIT_TAG "${_opalx_ippl_fetch_ref}"
    GIT_SHALLOW ${_opalx_ippl_git_shallow}
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)

# Exact SHA pins may require fetching objects that are not present in an existing checkout.
set(_opalx_fetchcontent_updates_disconnected "${FETCHCONTENT_UPDATES_DISCONNECTED}")
if(NOT _opalx_ippl_git_shallow)
    set(FETCHCONTENT_UPDATES_DISCONNECTED OFF)
endif()


# Kokkos 5 removed these toggles. Stale cache entries or old site presets can make
# Kokkos fail during option validation, so remove them before IPPL adds Kokkos.
foreach(_opalx_removed_kokkos_option
        Kokkos_ENABLE_DEBUG_DUALVIEW_MODIFY_CHECK
        Kokkos_ENABLE_CUDA_UVM
        Kokkos_ENABLE_CUDA_LAMBDA
        Kokkos_ENABLE_CUDA_LDG_INTRINSIC)
    if(DEFINED ${_opalx_removed_kokkos_option})
        unset(${_opalx_removed_kokkos_option})
        unset(${_opalx_removed_kokkos_option} CACHE)
    endif()
endforeach()




FetchContent_MakeAvailable(IPPL)
set(FETCHCONTENT_UPDATES_DISCONNECTED "${_opalx_fetchcontent_updates_disconnected}")
message(STATUS "IPPL fetched ref: ${_opalx_ippl_fetch_ref}")
message(STATUS "IPPL include path: ${IPPL_SOURCE_DIR}/src")

# set(IPPL_INCLUDE_DIR "${IPPL_SOURCE_DIR}/src")
set(IPPL_LIBRARY ippl)

message(STATUS "Found IPPL_DIR: ${IPPL_DIR}")

# ------------------------------------------------------------------------------
# HDF5
# ------------------------------------------------------------------------------
if(OPALX_USE_INSTALLED_HDF5)

    message(STATUS "⚙ Using system-installed HDF5")

    # FindHDF5 provides the HDF5::HDF5 target and its public headers.
    find_package(HDF5 REQUIRED MODULE COMPONENTS C)

    if(NOT HDF5_FOUND)
        message(FATAL_ERROR "System HDF5 requested but not found.")
    endif()

    if (HDF5_VERSION VERSION_LESS "1.10.0")
    message(FATAL_ERROR
        "System HDF5 version ${HDF5_VERSION} is too old. "
        "Required version is >= 1.10.0")
    endif()

    set(OPALX_HDF5_TARGET HDF5::HDF5)

    message(STATUS "✔ Found system HDF5 version: ${HDF5_VERSION}")
    message(STATUS "✔ HDF5 include dirs: ${HDF5_INCLUDE_DIRS}")

else()
    message(STATUS "⚙ Building HDF5 from source (FetchContent)")
    set(HDF5_ENABLE_PARALLEL ON)
    set(HDF5_BUILD_HL_LIB OFF CACHE BOOL “” FORCE) # Disable high-level APIs for thread safety
    set(HDF5_BUILD_EXAMPLES OFF CACHE BOOL “” FORCE) # Disable examples
    set(HDF5_BUILD_TOOLS OFF CACHE BOOL “” FORCE) # Disable tools
    set(HDF5_ENABLE_THREADSAFE OFF CACHE BOOL “” FORCE)
    set(HDF5_TEST_PARALLEL OFF)
    set(HDF5_VERSION "2.2.0")

    if(HDF5_VERSION VERSION_LESS "2.0.0")
        set(HDF5_RELEASE_TAG "hdf5_${HDF5_VERSION}")
    else()
        set(HDF5_RELEASE_TAG "${HDF5_VERSION}")
    endif()

    if(HDF5_VERSION STREQUAL "1.14.6")
        set(HDF5_URL_HASH "SHA256=e4defbac30f50d64e1556374aa49e574417c9e72c6b1de7a4ff88c4b1bea6e9b")
    elseif(HDF5_VERSION STREQUAL "2.2.0")
        set(HDF5_URL_HASH "SHA256=1a1ab8209b35586fbc1aa279ba76d102130b95badcb20ca329587219112d8c16")
    else()
        message(FATAL_ERROR
            "No SHA256 hash is configured for HDF5 ${HDF5_VERSION}. "
            "Add the release tarball hash to cmake/Dependencies.cmake.")
    endif()

    set(HDF5_ENABLE_FLOAT16 OFF CACHE BOOL "Disable half-precision floats" FORCE)
    FetchContent_Declare(
        HDF5
        URL https://github.com/HDFGroup/hdf5/releases/download/${HDF5_RELEASE_TAG}/hdf5-${HDF5_VERSION}.tar.gz
        URL_HASH ${HDF5_URL_HASH}
    )

    # Now FetchContent_MakeAvailable will see the option
    FetchContent_MakeAvailable(HDF5)

    # HDF5 2.2.0 triggers this Clang diagnostic in H5Dint.c. Keep the
    # suppression private to the bundled dependency so OPALX retains it,
    # and only enable it for Clang variants that recognize the option.
    if(CMAKE_C_COMPILER_ID MATCHES "Clang")
        check_c_compiler_flag(
            "-Werror=unknown-warning-option -Wno-uninitialized-const-pointer"
            OPALX_C_SUPPORTS_WNO_UNINITIALIZED_CONST_POINTER)
        if(OPALX_C_SUPPORTS_WNO_UNINITIALIZED_CONST_POINTER)
            foreach(_opalx_hdf5_target hdf5-static hdf5-shared)
                if(TARGET ${_opalx_hdf5_target})
                    target_compile_options(
                        ${_opalx_hdf5_target}
                        PRIVATE -Wno-uninitialized-const-pointer)
                endif()
            endforeach()
        endif()
    endif()

    set(HDF5_FOUND TRUE)

    if (TARGET hdf5-shared)
        add_library(hdf5::hdf5 ALIAS hdf5-shared)
    elseif(TARGET hdf5-static)
        add_library(hdf5::hdf5 ALIAS hdf5-static)
    endif()

    set(OPALX_HDF5_TARGET hdf5::hdf5)
endif()

message(STATUS "HDF5 target: ${OPALX_HDF5_TARGET}")

# ------------------------------------------------------------------------------
# H5hut
# ------------------------------------------------------------------------------
if(OPALX_USE_INSTALLED_H5HUT)
    message(STATUS "⚙ Using system-installed H5hut")

    find_package(H5hut QUIET CONFIG)
    if(NOT TARGET H5hut::H5hut AND NOT TARGET H5hut)
        find_package(H5hut REQUIRED MODULE)
    endif()
else()
    message(STATUS "⚙ Building H5hut from source (FetchContent)")
    set(H5hut_WITH_MPI ON)
    if(OPALX_USE_INSTALLED_HDF5)
        # HDF5 2.x package configs publish parallel support under a new name.
        if(DEFINED HDF5_PROVIDES_PARALLEL)
            set(_opalx_hdf5_parallel "${HDF5_PROVIDES_PARALLEL}")
        else()
            set(_opalx_hdf5_parallel "${HDF5_IS_PARALLEL}")
        endif()
        # A plain variable is discarded when the fetched H5hut declares its own
        # options and does not survive CMake GUI reconfigures (the symptom in
        # issue #704). Publish it as a cache entry so every reconfigure, and the
        # H5hut subproject, observe the same parallel HDF5 capability.
        set(HDF5_ENABLE_PARALLEL "${_opalx_hdf5_parallel}" CACHE BOOL
            "Parallel HDF5 capability observed by OPALX for the bundled H5hut" FORCE)
        if(NOT HDF5_ENABLE_PARALLEL)
            message(WARNING
                "The system HDF5 appears to be serial (or its parallel capability could not "
                "be determined). The bundled H5hut will build without parallel I/O and "
                "parallel checkpointing will not work. Install a parallel HDF5, or point "
                "OPALX at one via HDF5_ROOT / CMAKE_PREFIX_PATH.")
        endif()
        # H5hut falls back to this target name when hdf5-shared is absent.
        if(NOT TARGET hdf5-shared AND NOT TARGET hdf5-static)
            add_library(hdf5-static ALIAS HDF5::HDF5)
        endif()
    endif()
    # Pin the exact revision rather than a moving branch: OPALX owns the install
    # rules for this bundled dependency, so unannounced upstream changes to the
    # target or its file sets would break the release install. This pin matches
    # the revision used by IPPL's openPMD branch.
    FetchContent_Declare(H5hut
        GIT_REPOSITORY https://github.com/H5hut/H5hut.git
        GIT_TAG b5c74f760bc9919d409f46b5472e9eedf9a764d5
    )
    # Bundled HDF5 does not generate the install export required by H5hut's
    # package. Install the library and headers directly with OPALX instead.
    set(_opalx_previous_skip_install_rules "${CMAKE_SKIP_INSTALL_RULES}")
    set(CMAKE_SKIP_INSTALL_RULES TRUE)
    FetchContent_MakeAvailable(H5hut)
    set(CMAKE_SKIP_INSTALL_RULES "${_opalx_previous_skip_install_rules}")
    unset(_opalx_previous_skip_install_rules)
    # The parent must not include the install script suppressed above.
    set_property(DIRECTORY "${h5hut_SOURCE_DIR}" PROPERTY EXCLUDE_FROM_ALL TRUE)
    # OPALX owns the bundled H5hut's install rules because upstream's own rules
    # were suppressed above. The library and headers are installed directly, and
    # a generated config package makes the result consumable through
    # find_package(H5hut), which the installed-dependency mode relies on.
    # H5hut links the plain hdf5-static name, so it cannot join an
    # install(EXPORT) set without pulling the whole HDF5 closure with it; a
    # hand-written imported target avoids that coupling.
    install(TARGETS H5hut FILE_SET public_headers
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})

    set(_opalx_h5hut_package "${CMAKE_CURRENT_BINARY_DIR}/h5hut-package")
    file(MAKE_DIRECTORY "${_opalx_h5hut_package}")
    set(_opalx_h5hut_libdir "${CMAKE_INSTALL_LIBDIR}")
    set(_opalx_h5hut_incdir "${CMAKE_INSTALL_INCLUDEDIR}")
    file(CONFIGURE OUTPUT "${_opalx_h5hut_package}/H5hutConfig.cmake" CONTENT [=[
# Generated by OPALX for the bundled H5hut. A find_package(H5hut CONFIG) call
# resolves MPI, then defines an imported H5hut::H5hut target against the
# artifacts installed alongside this file. The HDF5 that H5hut was built
# against is installed into the same prefix, so the dependency is resolved by
# path rather than through find_package's heuristics, which do not reliably
# locate a prefix's own HDF5 installation.
get_filename_component(_H5HUT_PREFIX "${CMAKE_CURRENT_LIST_DIR}/../../.." ABSOLUTE)
include(CMakeFindDependencyMacro)
find_dependency(MPI COMPONENTS C CXX)
find_dependency(ZLIB)
# HDF5 builds with sz compression reference libaec; resolve the package when
# present, environments without sz simply do not need it.
find_package(libaec QUIET)
if(NOT TARGET H5hut::H5hut)
    add_library(H5hut::H5hut UNKNOWN IMPORTED)
    set(_H5HUT_LIB NOTFOUND)
    foreach(_libdir @_opalx_h5hut_libdir@ lib lib64)
        foreach(_candidate libH5hut.so libH5hut.dylib libH5hut.a)
            if(NOT _H5HUT_LIB AND EXISTS "${_H5HUT_PREFIX}/${_libdir}/${_candidate}")
                set(_H5HUT_LIB "${_H5HUT_PREFIX}/${_libdir}/${_candidate}")
            endif()
        endforeach()
    endforeach()
    if(NOT _H5HUT_LIB)
        message(FATAL_ERROR "H5hut: installed library not found under ${_H5HUT_PREFIX}")
    endif()
    # The bundled HDF5 installs its library alongside this package. Locate it
    # by path; a static H5hut exposes those symbols to every consumer, so the
    # dependency must propagate through the target either way.
    set(_H5HUT_HDF5_LIB NOTFOUND)
    foreach(_libdir @_opalx_h5hut_libdir@ lib lib64)
        foreach(_candidate libhdf5.so libhdf5.a)
            if(NOT _H5HUT_HDF5_LIB AND EXISTS "${_H5HUT_PREFIX}/${_libdir}/${_candidate}")
                set(_H5HUT_HDF5_LIB "${_H5HUT_PREFIX}/${_libdir}/${_candidate}")
            endif()
        endforeach()
    endforeach()
    if(NOT _H5HUT_HDF5_LIB)
        message(FATAL_ERROR "H5hut: installed HDF5 library not found under ${_H5HUT_PREFIX}")
    endif()
    set(_H5HUT_HDF5_LINK "${_H5HUT_HDF5_LIB}")
    if(TARGET ZLIB::ZLIB)
        string(APPEND _H5HUT_HDF5_LINK ";ZLIB::ZLIB")
    endif()
    set_target_properties(H5hut::H5hut PROPERTIES
        IMPORTED_LOCATION "${_H5HUT_LIB}"
        INTERFACE_INCLUDE_DIRECTORIES "${_H5HUT_PREFIX}/@_opalx_h5hut_incdir@;${_H5HUT_PREFIX}/include"
        INTERFACE_LINK_LIBRARIES "${_H5HUT_HDF5_LINK}")
endif()
unset(_H5HUT_PREFIX)
]=] @ONLY)
    get_directory_property(_opalx_h5hut_version DIRECTORY "${h5hut_SOURCE_DIR}"
        DEFINITION PROJECT_VERSION)
    write_basic_package_version_file(
        "${_opalx_h5hut_package}/H5hutConfigVersion.cmake"
        VERSION "${_opalx_h5hut_version}" COMPATIBILITY SameMajorVersion)
    install(FILES "${_opalx_h5hut_package}/H5hutConfig.cmake"
                  "${_opalx_h5hut_package}/H5hutConfigVersion.cmake"
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/H5hut)

    install(FILES "${h5hut_SOURCE_DIR}/license.txt"
        DESTINATION ${CMAKE_INSTALL_DATADIR}/h5hut COMPONENT license)

    # Keep warnings enabled for OPALX while suppressing diagnostics from the fetched
    # third-party H5hut sources. Installed H5hut libraries are not compiled here.
    if(TARGET H5hut)
        target_compile_options(H5hut PRIVATE
            $<$<COMPILE_LANG_AND_ID:C,GNU,Clang,AppleClang,NVHPC>:-w>
            $<$<COMPILE_LANG_AND_ID:C,MSVC>:/w>)
    endif()
endif()

if(NOT TARGET H5hut::H5hut)
    add_library(H5hut::H5hut ALIAS H5hut)
endif()

# ------------------------------------------------------------------------------
# GoogleTest
# ------------------------------------------------------------------------------
if(OPALX_ENABLE_UNIT_TESTS)
    if(OPALX_USE_INSTALLED_GTEST)
        message(STATUS "⚙ Using system-installed GoogleTest")

        # 1. Try to find the package (modern CMake creates GTest::gtest_main automatically)
        find_package(GTest REQUIRED)

        # 2. Fallback: If the package was found but targets weren't created (older CMake)
        if(NOT TARGET GTest::gtest_main)
            message(STATUS "⚙ Creating GTest targets manually from variables...")
            
            # fallback if GTest_FOUND not set, but dirs exist
            if(NOT GTest_FOUND AND DEFINED GTEST_LIBRARIES AND DEFINED GTEST_INCLUDE_DIRS)
                set(GTest_FOUND TRUE)
            endif()

            if(NOT GTest_FOUND)
                message(FATAL_ERROR "OPALX_USE_INSTALLED_GTEST=ON but system GTest not found.")
            endif()

            # Normalize variables - handle both single path and list
            if(DEFINED GTEST_INCLUDE_DIRS)
                set(GTest_INCLUDE_DIRS ${GTEST_INCLUDE_DIRS})
            elseif(DEFINED GTEST_INCLUDE_DIR)
                set(GTest_INCLUDE_DIRS ${GTEST_INCLUDE_DIR})
            endif()

            # Extract gtest library (might be a list, take first)
            if(DEFINED GTEST_LIBRARIES)
                list(GET GTEST_LIBRARIES 0 GTEST_LIB_SINGLE)
                set(GTest_LIBRARIES ${GTEST_LIBRARIES})
            elseif(DEFINED GTEST_LIBRARY)
                set(GTEST_LIB_SINGLE ${GTEST_LIBRARY})
                set(GTest_LIBRARIES ${GTEST_LIBRARY})
            else()
                message(FATAL_ERROR "GTest libraries not found in GTEST_LIBRARIES or GTEST_LIBRARY")
            endif()

            message(STATUS "✔ Found system GTest: ${GTest_LIBRARIES}")

            # Create imported target for gtest framework
            if(NOT TARGET GTest::gtest)
                add_library(GTest::gtest UNKNOWN IMPORTED GLOBAL)
                set_target_properties(GTest::gtest PROPERTIES
                    IMPORTED_LOCATION "${GTEST_LIB_SINGLE}"
                    INTERFACE_INCLUDE_DIRECTORIES "${GTest_INCLUDE_DIRS}"
                )
            endif()

            # Find gtest_main library - try multiple approaches
            set(GTEST_MAIN_LIB "")
            
            # Approach 1: Check if GTEST_MAIN_LIBRARIES is set
            if(DEFINED GTEST_MAIN_LIBRARIES)
                list(GET GTEST_MAIN_LIBRARIES 0 GTEST_MAIN_LIB)
            elseif(DEFINED GTEST_MAIN_LIBRARY)
                set(GTEST_MAIN_LIB ${GTEST_MAIN_LIBRARY})
            endif()
            
            # Approach 2: Try to find it in the same directory as gtest
            if(NOT GTEST_MAIN_LIB)
                get_filename_component(GTEST_LIB_DIR "${GTEST_LIB_SINGLE}" DIRECTORY)
                get_filename_component(GTEST_LIB_EXT "${GTEST_LIB_SINGLE}" EXT)
                
                # Only search if we have a valid directory
                if(GTEST_LIB_DIR AND EXISTS "${GTEST_LIB_DIR}")
                    # Try common naming patterns
                    set(_possible_names
                        "${GTEST_LIB_DIR}/libgtest_main${GTEST_LIB_EXT}"
                        "${GTEST_LIB_DIR}/libgtest_main.a"
                        "${GTEST_LIB_DIR}/libgtest_main.so"
                        "${GTEST_LIB_DIR}/gtest_main${GTEST_LIB_EXT}"
                        "${GTEST_LIB_DIR}/gtest_main.a"
                        "${GTEST_LIB_DIR}/gtest_main.so"
                    )
                    
                    foreach(_name IN LISTS _possible_names)
                        if(EXISTS "${_name}")
                            set(GTEST_MAIN_LIB "${_name}")
                            break()
                        endif()
                    endforeach()
                endif()
            endif()
            
            # Approach 3: Use find_library as last resort (in same directory)
            if(NOT GTEST_MAIN_LIB AND GTEST_LIB_DIR AND EXISTS "${GTEST_LIB_DIR}")
                find_library(GTEST_MAIN_LIB_FOUND
                    NAMES gtest_main libgtest_main
                    PATHS ${GTEST_LIB_DIR}
                    NO_DEFAULT_PATH
                )
                if(GTEST_MAIN_LIB_FOUND)
                    set(GTEST_MAIN_LIB ${GTEST_MAIN_LIB_FOUND})
                endif()
            endif()

            # Create gtest_main target if found
            if(GTEST_MAIN_LIB AND EXISTS "${GTEST_MAIN_LIB}")
                if(NOT TARGET GTest::gtest_main)
                    add_library(GTest::gtest_main UNKNOWN IMPORTED GLOBAL)
                    set_target_properties(GTest::gtest_main PROPERTIES
                        IMPORTED_LOCATION "${GTEST_MAIN_LIB}"
                        INTERFACE_LINK_LIBRARIES "GTest::gtest"   # crucial!
                        INTERFACE_INCLUDE_DIRECTORIES "${GTest_INCLUDE_DIRS}"
                    )
                endif()
                message(STATUS "✔ Found gtest_main library: ${GTEST_MAIN_LIB}")
            else()
                message(FATAL_ERROR 
                    "GTest::gtest_main target not found and could not locate gtest_main library.\n"
                    "Searched in: ${GTEST_LIB_DIR}\n"
                    "Please ensure gtest_main is installed or set GTEST_MAIN_LIBRARIES manually.")
            endif()

        endif()

        message(STATUS "✅ System GTest targets ready.")

    else()
        message(STATUS "⚙ Building GoogleTest from source (FetchContent)")

        FetchContent_Declare(GTest GIT_REPOSITORY "https://github.com/google/googletest"
                            GIT_TAG "v1.16.0" GIT_SHALLOW ON)

        # For Windows: force shared crt, ignored on linux
        set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)

        # Turn off GTest install/tests in the subproject
        set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
        set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
        set(BUILD_GTEST ON CACHE BOOL "" FORCE)

        FetchContent_MakeAvailable(GTest)

        # GoogleTest 1.16.0 triggers this Clang diagnostic in
        # gtest-printers.h. Do not weaken warnings on OPALX targets.
        if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
            foreach(_opalx_gtest_target gtest gtest_main)
                if(TARGET ${_opalx_gtest_target})
                    target_compile_options(
                        ${_opalx_gtest_target}
                        PRIVATE -Wno-character-conversion)
                endif()
            endforeach()
        endif()

        message(STATUS "✅ GoogleTest built from source (${GTest_VERSION})")
    endif()
endif()
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# ZLIB
# ------------------------------------------------------------------------------
find_package(ZLIB REQUIRED)

if(TARGET ZLIB::ZLIB)
    # Get the actual library path from the target
    get_target_property(ZLIB_PATH ZLIB::ZLIB IMPORTED_LOCATION)
    
    # If IMPORTED_LOCATION is empty (common for shared system libs), 
    # fall back to the variable find_package usually sets
    if(NOT ZLIB_PATH)
        set(ZLIB_PATH ${ZLIB_LIBRARIES})
    endif()

    message(STATUS "✅ ZLIB linked via target ZLIB::ZLIB (${ZLIB_PATH})")
else()
    message(WARNING "⚠️ ZLIB::ZLIB target was not created!")
endif()
