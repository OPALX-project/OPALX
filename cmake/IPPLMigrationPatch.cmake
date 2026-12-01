# PR #700 needs the count-exchange API and completed migration metadata copies
# from this patch until they are available upstream. Run on every configure,
# including when FetchContent reuses a populated or user-supplied source tree.
include_guard(GLOBAL)

function(opalx_prepare_ippl_migration source_dir)
  set(_patch "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/patches/ippl-migration.patch")
  foreach(_required_file
      "${_patch}"
      "${source_dir}/src/Particle/ParticleSpatialLayout.h"
      "${source_dir}/src/Particle/ParticleSpatialLayout.hpp")
    if(NOT EXISTS "${_required_file}")
      message(FATAL_ERROR "Cannot prepare the required IPPL migration patch: ${_required_file} is missing")
    endif()
  endforeach()

  find_package(Git REQUIRED QUIET)
  file(REAL_PATH "${source_dir}" _source_dir)
  get_filename_component(_source_parent "${_source_dir}" DIRECTORY)
  # An exported source tree may have no .git of its own. Do not let git discover
  # OPALX's parent worktree and silently skip patch paths outside that subtree.
  set(_git_apply "${CMAKE_COMMAND}" -E env
      "GIT_CEILING_DIRECTORIES=${_source_parent}"
      "${GIT_EXECUTABLE}" -C "${_source_dir}" apply)

  execute_process(
    COMMAND ${_git_apply} --reverse --check "${_patch}"
    RESULT_VARIABLE _already_patched OUTPUT_QUIET ERROR_QUIET)
  if(_already_patched STREQUAL "0")
    message(STATUS "Required IPPL migration patch is already present")
    return()
  endif()

  # FETCHCONTENT_SOURCE_DIR_IPPL belongs to the caller, not this build. Accept a
  # fully patched override, but never change an unpatched or modified checkout.
  if(FETCHCONTENT_SOURCE_DIR_IPPL)
    message(FATAL_ERROR
      "The IPPL source selected by FETCHCONTENT_SOURCE_DIR_IPPL does not contain "
      "the complete required count-exchange and migration synchronization patch.\n"
      "The supplied checkout was left unchanged: ${_source_dir}\n"
      "Apply ${_patch} to a separate compatible IPPL checkout and select it, "
      "or unset FETCHCONTENT_SOURCE_DIR_IPPL to use the automatically patched dependency.")
  endif()

  execute_process(
    COMMAND ${_git_apply} --check "${_patch}"
    RESULT_VARIABLE _check_result OUTPUT_QUIET ERROR_VARIABLE _check_error)
  if(NOT _check_result STREQUAL "0")
    message(FATAL_ERROR
      "The selected IPPL source is incompatible with the required migration patch "
      "or is only partially patched. No files were changed.\n"
      "Source: ${_source_dir}\nPatch: ${_patch}\n${_check_error}")
  endif()

  execute_process(
    COMMAND ${_git_apply} "${_patch}"
    RESULT_VARIABLE _apply_result OUTPUT_QUIET ERROR_VARIABLE _apply_error)
  if(NOT _apply_result STREQUAL "0")
    message(FATAL_ERROR "Could not apply the required IPPL migration patch: ${_apply_error}")
  endif()
  message(STATUS "Applied IPPL count-exchange and migration synchronization patch")
endfunction()
