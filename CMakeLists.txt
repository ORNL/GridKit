#
#
# [[
#  Author(s):
#    - Cameron Rutherford <cameron.rutherford@pnnl.gov>
#    - Slaven Peles <peless@ornl.gov>
# ]]

cmake_minimum_required(VERSION 3.19)

project(
  GridKit
  VERSION 0.2.0
  LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(MSVC)
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /Wall")
else()
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra -Wconversion -Wpedantic")
endif()

set(GRIDKIT_THIRD_PARTY_DIR ${PROJECT_SOURCE_DIR}/third-party)

# Ipopt support is disabled by default
option(GridKit_ENABLE_IPOPT "Enable Ipopt support" OFF)

# SUNDIALS support is disabled by default
option(GridKit_ENABLE_SUNDIALS "Enable SUNDIALS support" OFF)

# Enzyme support is disabled by default
option(GridKit_ENABLE_ENZYME "Enable automatic differentiation with Enzyme" OFF)

# ReSolve support is disabled by default
option(GridKit_ENABLE_RESOLVE "Enable ReSolve support" OFF)

# Enable the address sanitizer
option(GridKit_ENABLE_ASAN "Enable the address sanitizer" OFF)

# Enable the undefined behavior sanitizer
option(GridKit_ENABLE_UBSAN "Enable the undefined behavior sanitizer" OFF)

# Enable OpenMP
option(GridKit_ENABLE_OPENMP "Enable OpenMP" OFF)
option(GridKit_ENABLE_MPI "Enable distributed EMT with SUNDIALS MPI+X" OFF)

# Enable Threads
option(GridKit_ENABLE_THREADS "Enable Threads" OFF)

# ZeroMQ support is disabled by default
option(GridKit_ENABLE_ZMQ "Enable ZeroMQ support" OFF)

# Developer mode (including more verbose outputs) disabled by default
option(GridKit_ENABLE_DEVELOPER_MODE "Enable developer mode" OFF)

# This allows use of "GRIDKIT_*" versions of the above options
list(
  APPEND
  _gridkit_enable_options
  IPOPT
  SUNDIALS
  ENZYME
  RESOLVE
  ASAN
  UBSAN
  OPENMP
  MPI
  THREADS
  ZMQ
  DEVELOPER_MODE)
foreach(_opt IN LISTS _gridkit_enable_options)
  if(NOT DEFINED GRIDKIT_ENABLE_${_opt})
    set(GRIDKIT_ENABLE_${_opt} ${GridKit_ENABLE_${_opt}})
  endif()
endforeach()

# Sanitizers
if(GRIDKIT_ENABLE_ASAN)
  set(GRIDKIT_COMPILE_OPTIONS
      ${GRIDKIT_COMPILE_OPTIONS} -fsanitize=address -fno-omit-frame-pointer
      CACHE INTERNAL STRING)
  set(GRIDKIT_LINK_OPTIONS
      ${GRIDKIT_LINK_OPTIONS} -fsanitize=address
      CACHE INTERNAL STRING)
endif()

if(GRIDKIT_ENABLE_UBSAN)
  set(GRIDKIT_COMPILE_OPTIONS
      ${GRIDKIT_COMPILE_OPTIONS} -fsanitize=undefined -fno-omit-frame-pointer
      CACHE INTERNAL STRING)
  set(GRIDKIT_LINK_OPTIONS
      ${GRIDKIT_LINK_OPTIONS} -fsanitize=undefined
      CACHE INTERNAL STRING)
endif()

set(CMAKE_MACOSX_RPATH 1)
set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS 1)

list(
  APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

# https://gitlab.kitware.com/cmake/community/-/wikis/doc/cmake/RPATH-handling#always-full-rpath
# use, i.e. don't skip the full RPATH for the build tree
set(CMAKE_SKIP_BUILD_RPATH FALSE)

# when building, don't use the install RPATH already
# (but later on when installing)
set(CMAKE_BUILD_WITH_INSTALL_RPATH FALSE)

set(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")

# add the automatically determined parts of the RPATH
# which point to directories outside the build tree to the install RPATH
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

# the RPATH to be used when installing, but only if it's not a system directory
list(
  FIND
  CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES
  "${CMAKE_INSTALL_PREFIX}/lib"
  isSystemDir)
if("${isSystemDir}" STREQUAL "-1")
  set(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
endif("${isSystemDir}" STREQUAL "-1")

option(BUILD_SHARED_LIBS "Build shared libraries" ON)

if(GRIDKIT_ENABLE_IPOPT)
  include(FindIpopt)
  enable_language(Fortran) # Needed for linking to HSL
endif()

if(GRIDKIT_ENABLE_MPI)
  if(NOT GRIDKIT_ENABLE_SUNDIALS)
    message(FATAL_ERROR "GridKit_ENABLE_MPI requires GridKit_ENABLE_SUNDIALS")
  endif()
  enable_language(C)
  find_package(MPI REQUIRED COMPONENTS C CXX)
endif()

if(GRIDKIT_ENABLE_SUNDIALS)
  enable_language(C)
  find_package(
    SUNDIALS
    7.8.0
    REQUIRED
    CONFIG
    PATHS
    ${SUNDIALS_DIR}
    ${SUNDIALS_DIR}/lib/cmake/sundials)
  message(STATUS "SUNDIALS configuration found: ${SUNDIALS_CONFIG}")
  if(GRIDKIT_ENABLE_MPI AND NOT TARGET SUNDIALS::nvecmpiplusx)
    message(FATAL_ERROR "Distributed EMT requires SUNDIALS built with MPI+X")
  endif()
  if(TARGET SUNDIALS::sunlinsolklu)
    set(GRIDKIT_ENABLE_SUNDIALS_SPARSE
        ON
        CACHE INTERNAL BOOL "Sparse solver enabled in SUNDIALS.")
    message(STATUS "KLU support enabled in SUNDIALS.")
  endif()
  # SUNDIALS::arkode is an alias without include directories. Revisit once SUNDIALS reports partitioned DAE
  # support itself.
  if(TARGET SUNDIALS::arkode_shared)
    get_target_property(_sundials_arkode_includes SUNDIALS::arkode_shared
                        INTERFACE_INCLUDE_DIRECTORIES)
  else()
    get_target_property(_sundials_arkode_includes SUNDIALS::arkode_static
                        INTERFACE_INCLUDE_DIRECTORIES)
  endif()
  find_file(
    GRIDKIT_SUNDIALS_PDAESTEP_HEADER arkode/arkode_pdaestep.h
    PATHS ${_sundials_arkode_includes}
    NO_DEFAULT_PATH)
  if(GRIDKIT_SUNDIALS_PDAESTEP_HEADER)
    set(GRIDKIT_ENABLE_SUNDIALS_PARTITIONED_DAE ON)
    message(STATUS "Partitioned DAE support enabled in SUNDIALS.")
  endif()
endif()

if(GRIDKIT_ENABLE_ZMQ)
  find_package(cppzmq REQUIRED)
endif()

if(GRIDKIT_ENABLE_ENZYME)
  # Enzyme builds only support Release and RelWithDebInfo due to an Enzyme bug
  if(NOT
     CMAKE_BUILD_TYPE
     MATCHES
     "^(Release|RelWithDebInfo)$")
    message(FATAL_ERROR "Enzyme builds currently only support Release and RelWithDebInfo as "
                        "CMAKE_BUILD_TYPE due to a bug within the Enzyme library.")
  endif()

  # Enzyme provides the imported target ClangEnzymeFlags, which loads the
  # Clang plugin (-fplugin=...).
  find_package(
    Enzyme
    REQUIRED
    CONFIG
    HINTS
    ${ENZYME_DIR}
    ${ENZYME_DIR}/lib/cmake/Enzyme)
  message(STATUS "Enzyme configuration found: ${Enzyme_CONFIG}")

  # Interface target carrying all compile options needed to differentiate code
  # with Enzyme. Link it privately to targets that use Enzyme. It is declared
  # IMPORTED (like ClangEnzymeFlags) so that static libraries linking it do
  # not require it to be part of the install export set.
  add_library(
    gridkit_enzyme
    INTERFACE
    IMPORTED
    GLOBAL)
  add_library(GridKit::enzyme ALIAS gridkit_enzyme)
  target_link_libraries(gridkit_enzyme INTERFACE ClangEnzymeFlags)
  target_compile_options(gridkit_enzyme INTERFACE -mllvm -enzyme-auto-sparsity=1 -fno-math-errno)
endif()

if(GRIDKIT_ENABLE_OPENMP)
  find_package(OpenMP REQUIRED)
endif()

if(GRIDKIT_ENABLE_THREADS)
  find_package(Threads REQUIRED)
endif()

if(GRIDKIT_ENABLE_RESOLVE)
  find_package(
    ReSolve
    CONFIG
    PATHS
    ${ReSolve_DIR}
    ${ReSolve_DIR}/share/resolve/cmake
    ENV
    LD_LIBRARY_PATH
    ENV
    DYLD_LIBRARY_PATH
    REQUIRED)
endif()

# Macro that adds libraries
include(GridkitAddLibrary)

set(CMAKE_POSITION_INDEPENDENT_CODE ON)

add_subdirectory(GridKit)

# Create applications
add_subdirectory(application)

# Create examples and tests
include(CTest)
add_subdirectory(examples)
add_subdirectory(tests)

# Documentation
add_subdirectory(docs)

export(EXPORT gridkit-targets FILE ${CMAKE_CURRENT_BINARY_DIR}/GridKitTargets.cmake)

# Configuring exporting cmake config
install(
  EXPORT gridkit-targets
  FILE GridKitTargets.cmake
  NAMESPACE GridKit::
  DESTINATION share/cmake/gridkit)

include(CMakePackageConfigHelpers)

# Basic version file
write_basic_package_version_file(GridKitConfigVersion.cmake COMPATIBILITY SameMajorVersion)

# Generate config file that includes exports
configure_package_config_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/cmake/Config.cmake.in ${CMAKE_CURRENT_BINARY_DIR}/GridKitConfig.cmake
  INSTALL_DESTINATION share/cmake/gridkit
  NO_SET_AND_CHECK_MACRO NO_CHECK_REQUIRED_COMPONENTS_MACRO)

# Install configuration file
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/GridKitConfig.cmake
              ${CMAKE_CURRENT_BINARY_DIR}/GridKitConfigVersion.cmake
        DESTINATION share/cmake/gridkit)
