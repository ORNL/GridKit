# syntax=docker/dockerfile:1

# Builds DynamicSimulation as the gridkit-wasm npm package. See README.md.

FROM ubuntu:24.04 AS build

# Emscripten 3.1.30 is the last
# release on LLVM 16, so these three change together.
ARG LLVM_VERSION=16
ARG ENZYME_VERSION=v0.0.206
ARG EMSCRIPTEN_VERSION=3.1.30
ARG SUITESPARSE_VERSION=v7.6.1
ARG SUNDIALS_VERSION=v7.8.0

RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
      build-essential ca-certificates cmake git ninja-build python3 xz-utils libzstd-dev \
      clang-${LLVM_VERSION} lld-${LLVM_VERSION} llvm-${LLVM_VERSION}-dev libclang-${LLVM_VERSION}-dev \
    && rm -rf /var/lib/apt/lists/*
ENV PATH=/usr/lib/llvm-${LLVM_VERSION}/bin:${PATH} CC=clang CXX=clang++

RUN git clone --depth 1 --branch ${ENZYME_VERSION} https://github.com/EnzymeAD/Enzyme.git /tmp/enzyme \
    && cmake -S /tmp/enzyme/enzyme -B /tmp/enzyme-build -G Ninja -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_INSTALL_PREFIX=/opt/enzyme -DCMAKE_INSTALL_LIBDIR=lib \
      -DLLVM_DIR=/usr/lib/llvm-${LLVM_VERSION}/lib/cmake/llvm \
      -DClang_DIR=/usr/lib/llvm-${LLVM_VERSION}/lib/cmake/clang \
    && cmake --build /tmp/enzyme-build --target install \
    && rm -rf /tmp/enzyme /tmp/enzyme-build

# Emscripten uses the system LLVM instead of its own, so it can load Enzyme.
RUN git clone --depth 1 --branch ${EMSCRIPTEN_VERSION} https://github.com/emscripten-core/emsdk.git /opt/emsdk \
    && /opt/emsdk/emsdk install ${EMSCRIPTEN_VERSION} && /opt/emsdk/emsdk activate ${EMSCRIPTEN_VERSION}
ENV EM_CONFIG=/opt/emsdk/.emscripten EM_LLVM_ROOT=/usr/lib/llvm-${LLVM_VERSION}/bin \
    PATH=/opt/emsdk/upstream/emscripten:${PATH}

# KLU does not call BLAS, so none is needed.
RUN git clone --depth 1 --branch ${SUITESPARSE_VERSION} https://github.com/DrTimothyAldenDavis/SuiteSparse.git /tmp/suitesparse \
    && emcmake cmake -S /tmp/suitesparse -B /tmp/suitesparse-build -G Ninja \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/wasm -DCMAKE_C_FLAGS=-fwasm-exceptions \
      -DSUITESPARSE_ENABLE_PROJECTS="suitesparse_config;amd;colamd;btf;klu" \
      -DBUILD_SHARED_LIBS=OFF -DBUILD_STATIC_LIBS=ON -DBLAS_LIBRARIES="" -DSUITESPARSE_USE_FORTRAN=OFF \
      -DSUITESPARSE_USE_OPENMP=OFF -DSUITESPARSE_USE_CUDA=OFF -DKLU_USE_CHOLMOD=OFF \
      -DSUITESPARSE_DEMOS=OFF -DBUILD_TESTING=OFF \
    && cmake --build /tmp/suitesparse-build --target install \
    && rm -rf /tmp/suitesparse /tmp/suitesparse-build

# Emscripten only searches its own sysroot, so the KLU libraries are given by path.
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

# Enzyme cannot lower the sparse Jacobians at -O3, so Release uses -O2. The libc++ in
# Emscripten 3.1.30 still marks <format> experimental.
RUN --mount=type=bind,target=/src \
    emcmake cmake -S /src -B /build -G Ninja \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG" \
      -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF \
      -DGridKit_ENABLE_SUNDIALS=ON -DGridKit_ENABLE_ENZYME=ON \
      -DCMAKE_CXX_FLAGS="-fwasm-exceptions -fexperimental-library" \
      -DCMAKE_EXE_LINKER_FLAGS="-fwasm-exceptions -sMODULARIZE -sEXPORT_ES6 -sEXPORT_NAME=DynamicSimulation -sINVOKE_RUN=0 -sEXIT_RUNTIME \
        -sEXPORTED_RUNTIME_METHODS=FS,callMain -sALLOW_MEMORY_GROWTH -sMAXIMUM_MEMORY=4GB -sSTACK_SIZE=8MB" \
      -DSUNDIALS_DIR=/opt/wasm/lib/cmake/sundials -DEnzyme_DIR=/opt/enzyme/lib/cmake/Enzyme \
      -DENZYME_LLVM_PLUGIN_LIBRARY=/opt/enzyme/lib/LLVMEnzyme-${LLVM_VERSION}.so \
      -DENZYME_CLANG_PLUGIN_LIBRARY=/opt/enzyme/lib/ClangEnzyme-${LLVM_VERSION}.so \
    && cmake --build /build --target DynamicSimulation \
    && mkdir /out && cd /build/application/PhasorDynamics \
    && cp DynamicSimulation.wasm /out/ && cp DynamicSimulation.js /out/DynamicSimulation.mjs
COPY LICENSE buildsystem/wasm/package.json /out/

# Installs the package with npm and checks ThreeBusClassical against its reference.
# emsdk's Node is too old for wasm exceptions, so this uses Node 24.
FROM node:24-slim AS test
WORKDIR /example
COPY --from=build /out/ /opt/gridkit-wasm/
COPY examples/PhasorDynamics/Validation/Toy/ThreeBusClassical/ buildsystem/wasm/example.mjs ./
COPY cases/PhasorDynamics/Toy/ThreeBusClassical.case.json cases/PhasorDynamics/Toy/ThreeBusClassical.state.json ./
RUN npm install /opt/gridkit-wasm && node example.mjs

FROM scratch
COPY --from=build /out/ /
