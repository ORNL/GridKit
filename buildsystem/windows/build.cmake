# Run with cmake -P buildsystem/windows/build.cmake from a GridKit checkout.
cmake_minimum_required(VERSION 3.24)
if(NOT CMAKE_HOST_WIN32)
  message(FATAL_ERROR "This build uses native Windows x64 binaries.")
endif()

get_filename_component(root "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
set(build "${root}/build/windows")
set(deps "${build}/_deps")
set(clang "${deps}/clang64")
set(patches "${root}/buildsystem/patches")
file(MAKE_DIRECTORY "${deps}/downloads")

find_package(Git REQUIRED)
execute_process(
  COMMAND "${GIT_EXECUTABLE}" --exec-path
  OUTPUT_VARIABLE git_exec
  OUTPUT_STRIP_TRAILING_WHITESPACE COMMAND_ERROR_IS_FATAL ANY)
get_filename_component(git_bin "${git_exec}/../../../bin" ABSOLUTE)
if(NOT EXISTS "${git_bin}/bash.exe")
  message(FATAL_ERROR "Install Git for Windows with Git Bash to build Enzyme.")
endif()
set(ENV{PATH} "${clang}/bin;${git_bin};$ENV{PATH}")
set(ENV{CC} "${clang}/bin/clang.exe")
set(ENV{CXX} "${clang}/bin/clang++.exe")
if(NOT DEFINED ENV{CMAKE_BUILD_PARALLEL_LEVEL})
  set(ENV{CMAKE_BUILD_PARALLEL_LEVEL} 4)
endif()

function(run)
  execute_process(COMMAND ${ARGV} WORKING_DIRECTORY "${root}" COMMAND_ERROR_IS_FATAL ANY)
endfunction()

run("${GIT_EXECUTABLE}"
    submodule
    update
    --init
    --depth
    1
    --
    third-party/magic-enum
    third-party/nlohmann-json)

# Use Windows curl and its system certificate store, including any enterprise CAs.
function(
  download
  url
  hash
  archive)
  get_filename_component(name "${url}" NAME)
  set(path "${deps}/downloads/${name}")
  if(EXISTS "${path}")
    file(SHA256 "${path}" cached)
  endif()
  if(NOT
     cached
     STREQUAL
     hash)
    message(STATUS "Fetching ${name}")
    execute_process(
      COMMAND
        "$ENV{SystemRoot}/System32/curl.exe" -fsSL --retry 3 -o "${path}" "${url}"
        COMMAND_ERROR_IS_FATAL ANY)
    file(SHA256 "${path}" actual)
    if(NOT
       actual
       STREQUAL
       hash)
      message(FATAL_ERROR "SHA-256 mismatch for ${name}")
    endif()
  endif()
  set(${archive}
      "${path}"
      PARENT_SCOPE)
endfunction()

# Pin the MSYS2 CLANG64 packages together so the plugin matches the compiler.
set(manifest "${CMAKE_CURRENT_LIST_DIR}/clang64.sha256")
file(STRINGS "${manifest}" packages)
string(SHA256 toolchain "${packages}")
if(NOT EXISTS "${clang}/.${toolchain}")
  foreach(package IN LISTS packages)
    if(NOT
       package
       MATCHES
       "^([0-9a-f]+)  ([^/]+[.]pkg[.]tar[.]zst)$")
      message(FATAL_ERROR "Invalid package entry in ${manifest}")
    endif()
    download("https://repo.msys2.org/mingw/clang64/${CMAKE_MATCH_2}" "${CMAKE_MATCH_1}" archive)
    file(
      ARCHIVE_EXTRACT
      INPUT
      "${archive}"
      DESTINATION
      "${deps}"
      PATTERNS
      "clang64")
  endforeach()
  file(TOUCH "${clang}/.${toolchain}")
endif()

set(enzyme 8019205947898f85c44338094e8c80dec7c3392c) # v0.0.320
download("https://github.com/EnzymeAD/Enzyme/archive/${enzyme}.tar.gz"
         db04ae2212dd685f0b6d3a8c6ca1ec5c93368f428109b787b43829b163ec2e96 enzyme_archive)
download("https://github.com/LLNL/sundials/releases/download/v7.8.0/sundials-7.8.0.tar.gz"
         69ec92653e998e4841b59d363b3abf21299251991390f52917402737164ca574 sundials_archive)

# Re-extract pristine sources whenever the local Enzyme fixes change.
set(fixes loopinfo sparse-phi bash)
set(inputs "${enzyme}${toolchain}")
foreach(fix IN LISTS fixes)
  # Match the archive's LF line endings even with core.autocrlf enabled.
  configure_file("${patches}/enzyme-0.0.320-${fix}.patch" "${deps}/${fix}.patch" @ONLY
                 NEWLINE_STYLE LF)
  file(SHA256 "${deps}/${fix}.patch" hash)
  string(APPEND inputs "${hash}")
endforeach()
# A new plugin path makes Ninja recompile differentiated models after a patch change.
string(SHA256 patch_id "${inputs}")
string(
  SUBSTRING "${patch_id}"
            0
            12
            id)
set(enzyme_build "${deps}/eb-${id}")
set(enzyme_src "${deps}/src-${id}/Enzyme-${enzyme}")
if(NOT EXISTS "${enzyme_src}/.patched")
  file(
    ARCHIVE_EXTRACT
    INPUT
    "${enzyme_archive}"
    DESTINATION
    "${deps}/src-${id}"
    PATTERNS
    "Enzyme-${enzyme}/enzyme")
  file(
    RELATIVE_PATH
    patch_dir
    "${root}"
    "${enzyme_src}")
  foreach(fix IN LISTS fixes)
    run("${GIT_EXECUTABLE}"
        -c
        core.autocrlf=false
        apply
        "--directory=${patch_dir}"
        "${deps}/${fix}.patch")
  endforeach()
  file(TOUCH "${enzyme_src}/.patched")
endif()

run("${CMAKE_COMMAND}"
    -S
    "${enzyme_src}/enzyme"
    -B
    "${enzyme_build}"
    -G
    Ninja
    -DCMAKE_BUILD_TYPE=Release
    "-DCMAKE_PREFIX_PATH=${clang}"
    "-DLLVM_DIR=${clang}/lib/cmake/llvm"
    "-DClang_DIR=${clang}/lib/cmake/clang"
    -DENZYME_BC_LOADER=OFF
    -DCMAKE_EXPORT_NO_PACKAGE_REGISTRY=ON)
run("${CMAKE_COMMAND}"
    --build
    "${enzyme_build}"
    --target
    ClangEnzyme-23)

set(sundials_src "${deps}/sundials-7.8.0")
set(sundials_build "${deps}/sundials-build")
set(sundials "${deps}/sundials")
if(NOT EXISTS "${sundials_src}/.extracted")
  file(
    ARCHIVE_EXTRACT
    INPUT
    "${sundials_archive}"
    DESTINATION
    "${deps}")
  file(TOUCH "${sundials_src}/.extracted")
endif()
# Reconfiguring SUNDIALS rewrites its public config header on every run.
set(configured "${sundials_build}/.configured-${toolchain}")
if(NOT EXISTS "${sundials_build}/build.ninja"
   OR "${CMAKE_CURRENT_LIST_FILE}" IS_NEWER_THAN "${configured}"
   OR "${sundials_src}/.extracted" IS_NEWER_THAN "${configured}")
  run("${CMAKE_COMMAND}"
      -S
      "${sundials_src}"
      -B
      "${sundials_build}"
      -G
      Ninja
      -DCMAKE_BUILD_TYPE=Release
      "-DCMAKE_INSTALL_PREFIX=${sundials}"
      -DBUILD_SHARED_LIBS=OFF
      -DBUILD_STATIC_LIBS=ON
      -DSUNDIALS_ENABLE_KLU=ON
      "-DKLU_INCLUDE_DIR=${clang}/include/suitesparse"
      "-DKLU_LIBRARY=${clang}/lib/libklu.a"
      "-DAMD_LIBRARY=${clang}/lib/libamd.a"
      "-DCOLAMD_LIBRARY=${clang}/lib/libcolamd.a"
      "-DBTF_LIBRARY=${clang}/lib/libbtf.a"
      "-DSUITESPARSECONFIG_LIBRARY=${clang}/lib/libsuitesparseconfig.a"
      -DSUNDIALS_ENABLE_C_EXAMPLES=OFF
      -DSUNDIALS_ENABLE_CXX_EXAMPLES=OFF
      -DSUNDIALS_ENABLE_EXAMPLES_INSTALL=OFF)
  file(TOUCH "${configured}")
endif()
run("${CMAKE_COMMAND}"
    --build
    "${sundials_build}"
    --target
    install)

# Static SuiteSparse uses omp_get_wtime even in targets that don't use OpenMP.
run("${CMAKE_COMMAND}"
    -S
    "${root}"
    -B
    "${build}"
    -G
    Ninja
    -DCMAKE_BUILD_TYPE=RelWithDebInfo
    -DBUILD_SHARED_LIBS=OFF
    -DBUILD_TESTING=ON
    "-DCMAKE_INSTALL_PREFIX=${build}/install"
    "-DCMAKE_RUNTIME_OUTPUT_DIRECTORY=${build}/bin"
    -DGridKit_ENABLE_OPENMP=ON
    -DCMAKE_EXE_LINKER_FLAGS=-lomp
    -DGridKit_ENABLE_SUNDIALS=ON
    "-DSUNDIALS_DIR=${sundials}/lib/cmake/sundials"
    -DGridKit_ENABLE_ENZYME=ON
    "-DEnzyme_DIR=${enzyme_build}")
run("${CMAKE_COMMAND}" --build "${build}")
file(COPY "${clang}/bin/libc++.dll" "${clang}/bin/libomp.dll" DESTINATION "${build}/bin")
