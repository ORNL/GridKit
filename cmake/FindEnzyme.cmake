#
#[[

Finds Enzyme Clang plugin

User may set:
- ENZYME_DIR

Author(s):
- Asher Mancinelli <ashermancinelli@gmail.com>
- Nicholson Koukpaizan <koukpaizannk@ornl.gov>

]]

# Error if CMAKE_BUILD_TYPE is not Release or RelWithDebInfo due to an Enzyme bug
if(NOT ((CMAKE_BUILD_TYPE STREQUAL "Release") OR (CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")))
  message(STATUS "CMAKE_BUILD_TYPE: ${CMAKE_BUILD_TYPE}")
  message(FATAL_ERROR "Enzyme builds currently only support Release and RelWithDebInfo as \
                       CMAKE_BUILD_TYPE due to a bug within the Enzyme library.")
endif()

# Find Enzyme and necessary programs
find_package(
  Enzyme
  REQUIRED
  CONFIG
  PATHS
  ${ENZYME_DIR}
  ${ENZYME_DIR}/lib/cmake/Enzyme)
message(STATUS "Enzyme configuration found: ${Enzyme_CONFIG}")

# Prefer plugin locations from the imported targets exported by Enzyme.
# find_library cannot locate them on Windows, where plugins are .dll files
# rather than link libraries. The find_library calls below are skipped when
# these variables are already set.
foreach(_plugin LLVM Clang)
  string(TOUPPER ${_plugin} _plugin_upper)
  set(_plugin_var ENZYME_${_plugin_upper}_PLUGIN_LIBRARY)
  set(_plugin_target ${_plugin}Enzyme-${Enzyme_LLVM_VERSION_MAJOR})
  if(TARGET ${_plugin_target} AND NOT ${_plugin_var})
    get_target_property(_plugin_location ${_plugin_target} LOCATION)
    if(_plugin_location AND EXISTS "${_plugin_location}")
      set(${_plugin_var}
          "${_plugin_location}"
          CACHE FILEPATH "Enzyme ${_plugin} plugin library")
    endif()
  endif()
endforeach()

find_library(
  ENZYME_LLVM_PLUGIN_LIBRARY
  NAMES LLVMEnzyme-${Enzyme_LLVM_VERSION_MAJOR}.so LLVMEnzyme-${Enzyme_LLVM_VERSION_MAJOR}.dylib
        LLVMEnzyme-${Enzyme_LLVM_VERSION_MAJOR}.dll
  PATHS ${ENZYME_DIR}
        ENV
        LD_LIBRARY_PATH
        ENV
        DYLD_LIBRARY_PATH
  PATH_SUFFIXES lib64 lib REQUIRED)
message(STATUS "Enzyme LLVM plugin library: ${ENZYME_LLVM_PLUGIN_LIBRARY}")

find_library(
  ENZYME_CLANG_PLUGIN_LIBRARY
  NAMES ClangEnzyme-${Enzyme_LLVM_VERSION_MAJOR}.so ClangEnzyme-${Enzyme_LLVM_VERSION_MAJOR}.dylib
        ClangEnzyme-${Enzyme_LLVM_VERSION_MAJOR}.dll
  PATHS ${ENZYME_DIR}
        ENV
        LD_LIBRARY_PATH
        ENV
        DYLD_LIBRARY_PATH
  PATH_SUFFIXES lib64 lib REQUIRED)
message(STATUS "Enzyme Clang plugin library: ${ENZYME_CLANG_PLUGIN_LIBRARY}")

find_program(
  GRIDKIT_LLVM_LINK llvm-link
  PATHS ${Enzyme_LLVM_BINARY_DIR}
  PATH_SUFFIXES bin REQUIRED)
message(STATUS "llvm-link: ${GRIDKIT_LLVM_LINK}")

find_program(
  GRIDKIT_OPT opt
  PATHS ${Enzyme_LLVM_BINARY_DIR}
  PATH_SUFFIXES bin REQUIRED)
message(STATUS "opt: ${GRIDKIT_OPT}")
