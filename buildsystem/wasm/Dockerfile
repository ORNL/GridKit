# syntax=docker/dockerfile:1

FROM ubuntu:24.04 AS build

ARG LLVM_VERSION=16
ARG ENZYME_VERSION=v0.0.206
ARG EMSCRIPTEN_VERSION=3.1.30
ARG SUITESPARSE_VERSION=v7.6.1
ARG SUNDIALS_VERSION=v7.9.0

RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
      build-essential ca-certificates cmake git ninja-build python3 xz-utils libzstd-dev \
      clang-${LLVM_VERSION} lld-${LLVM_VERSION} llvm-${LLVM_VERSION}-dev libclang-${LLVM_VERSION}-dev \
    && rm -rf /var/lib/apt/lists/*

ENV PATH=/usr/lib/llvm-${LLVM_VERSION}/bin:${PATH} CC=clang CXX=clang++

# Enzyme
RUN git clone --depth 1 --branch ${ENZYME_VERSION} https://github.com/EnzymeAD/Enzyme.git /tmp/enzyme \
    && cmake -S /tmp/enzyme/enzyme -B /tmp/enzyme-build -G Ninja \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/enzyme -DCMAKE_INSTALL_LIBDIR=lib \
      -DLLVM_DIR=/usr/lib/llvm-${LLVM_VERSION}/lib/cmake/llvm \
      -DClang_DIR=/usr/lib/llvm-${LLVM_VERSION}/lib/cmake/clang \
    && cmake --build /tmp/enzyme-build --target install \
    && rm -rf /tmp/enzyme /tmp/enzyme-build

# Emscripten must use the same LLVM installation as Enzyme.
RUN git clone --depth 1 --branch ${EMSCRIPTEN_VERSION} https://github.com/emscripten-core/emsdk.git /opt/emsdk \
    && /opt/emsdk/emsdk install ${EMSCRIPTEN_VERSION} \
    && /opt/emsdk/emsdk activate ${EMSCRIPTEN_VERSION}

ENV EM_CONFIG=/opt/emsdk/.emscripten EM_LLVM_ROOT=/usr/lib/llvm-${LLVM_VERSION}/bin \
    PATH=/opt/emsdk/upstream/emscripten:${PATH}

# KLU
RUN git clone --depth 1 --branch ${SUITESPARSE_VERSION} https://github.com/DrTimothyAldenDavis/SuiteSparse.git /tmp/suitesparse \
    && emcmake cmake -S /tmp/suitesparse -B /tmp/suitesparse-build -G Ninja \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/wasm -DCMAKE_C_FLAGS=-fwasm-exceptions \
      -DSUITESPARSE_ENABLE_PROJECTS="suitesparse_config;amd;colamd;btf;klu" \
      -DBUILD_SHARED_LIBS=OFF -DBUILD_STATIC_LIBS=ON -DBLAS_LIBRARIES="" -DSUITESPARSE_USE_FORTRAN=OFF \
      -DSUITESPARSE_USE_OPENMP=OFF -DSUITESPARSE_USE_CUDA=OFF -DKLU_USE_CHOLMOD=OFF \
      -DSUITESPARSE_DEMOS=OFF -DBUILD_TESTING=OFF \
    && cmake --build /tmp/suitesparse-build --target install \
    && rm -rf /tmp/suitesparse /tmp/suitesparse-build

# SUNDIALS
RUN git clone --depth 1 --branch ${SUNDIALS_VERSION} https://github.com/LLNL/sundials.git /tmp/sundials \
    && lib=/opt/wasm/lib \
    && emcmake cmake -S /tmp/sundials -B /tmp/sundials-build -G Ninja \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/wasm -DCMAKE_INSTALL_LIBDIR=lib \
      -DCMAKE_C_FLAGS=-fwasm-exceptions -DBUILD_SHARED_LIBS=OFF -DBUILD_STATIC_LIBS=ON \
      -DSUNDIALS_ENABLE_KLU=ON -DKLU_INCLUDE_DIR=/opt/wasm/include/suitesparse \
      -DKLU_LIBRARY=$lib/libklu.a -DAMD_LIBRARY=$lib/libamd.a -DCOLAMD_LIBRARY=$lib/libcolamd.a \
      -DBTF_LIBRARY=$lib/libbtf.a -DSUITESPARSECONFIG_LIBRARY=$lib/libsuitesparseconfig.a \
      -DSUNDIALS_ENABLE_C_EXAMPLES=OFF -DSUNDIALS_ENABLE_CXX_EXAMPLES=OFF -DSUNDIALS_ENABLE_EXAMPLES_INSTALL=OFF \
    && cmake --build /tmp/sundials-build --target install \
    && rm -rf /tmp/sundials /tmp/sundials-build

COPY --from=node:24-slim /usr/local/bin/node /usr/local/bin/node

# Enzyme requires -O2 for sparse Jacobians. Emscripten 3.1.30's libc++
# requires -fexperimental-library for <format>.
RUN --mount=type=bind,target=/src \
    emcmake cmake -S /src -B /build -G Ninja \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG" \
      -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=ON \
      -DGridKit_ENABLE_SUNDIALS=ON -DGridKit_ENABLE_ENZYME=ON \
      -DCMAKE_CROSSCOMPILING_EMULATOR=/usr/local/bin/node \
      -DCMAKE_CXX_FLAGS="-fwasm-exceptions -fexperimental-library" \
      -DCMAKE_EXE_LINKER_FLAGS="-fwasm-exceptions -sENVIRONMENT=node -sNODERAWFS -sEXIT_RUNTIME \
        -sALLOW_MEMORY_GROWTH -sSTACK_SIZE=8MB" \
      -DSUNDIALS_DIR=/opt/wasm/lib/cmake/sundials -DEnzyme_DIR=/opt/enzyme/lib/cmake/Enzyme \
      -DENZYME_LLVM_PLUGIN_LIBRARY=/opt/enzyme/lib/LLVMEnzyme-${LLVM_VERSION}.so \
      -DENZYME_CLANG_PLUGIN_LIBRARY=/opt/enzyme/lib/ClangEnzyme-${LLVM_VERSION}.so \
    && cmake --build /build --target DynamicSimulation

FROM build AS test
RUN ctest --test-dir /build/examples/PhasorDynamics/Validation \
    --no-tests=error --output-on-failure

FROM scratch
COPY --from=test /build/application/PhasorDynamics/DynamicSimulation.js /
COPY --from=test /build/application/PhasorDynamics/DynamicSimulation.wasm /
COPY LICENSE /
