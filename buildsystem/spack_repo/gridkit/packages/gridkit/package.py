# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

from spack_repo.builtin.build_systems.cmake import CMakePackage
from spack_repo.builtin.build_systems.cuda import CudaPackage
from spack_repo.builtin.build_systems.rocm import ROCmPackage
from spack.package import *

class Gridkit(CMakePackage, CudaPackage, ROCmPackage):
    """Experimental code for prototyping interfaces betwen numerical libraries and network models."""

    homepage = "https://github.com/ORNL/GridKit"
    git = "https://github.com/ORNL/GridKit.git"

    maintainers("nkoukpaizan", "pelesh")

    version("develop", submodules=True, branch="develop")
    version("0.2.0", tag="v0.2.0", commit="d443aeb19748bf17c264d1013c37bb466f6d0136", submodules=True)

    variant("asan", default=False, description="Enable/Disable address sanitizer")
    variant("enzyme", default=False, description="Enable/Disable Enzyme")
    variant("ipopt", default=False, description="Enable/Disable Ipopt")
    variant("klu", default=False, description="Enable/Disable KLU")
    variant("resolve", default=False, description="Enable/Disable Re::Solve")
    variant("sundials", default=False, description="Enable/Disable SUNDIALS")
    variant("ubsan", default=False, description="Enable/Disable undefined behavior sanitizer")

    conflicts("+klu", when="~sundials")
    conflicts("+cuda", when="+rocm")

    depends_on("cmake@3.21:", type="build", when="+rocm")

    depends_on("c", type="build")
    depends_on("cxx", type="build")
    depends_on("fortran", type="build")

    depends_on("enzyme", when="+enzyme")
    depends_on("ipopt", when="+ipopt")
    depends_on("resolve@gridkit-pinned+klu", when="+resolve+klu")
    depends_on("resolve@gridkit-pinned~klu", when="+resolve~klu")
    depends_on("sundials@7.8.0+klu~mpi", when="@0.2.0+sundials+klu")
    depends_on("sundials@7.8.0~klu~mpi", when="@0.2.0+sundials~klu")
    depends_on("sundials@7.8.0,partitioned-dae+klu~mpi", when="@develop+sundials+klu")
    depends_on("sundials@7.8.0,partitioned-dae~klu~mpi", when="@develop+sundials~klu")

    def cmake_args(self):
        args = []
        spec = self.spec

        args.extend(
            [
                self.define_from_variant("GRIDKIT_ENABLE_ASAN", "asan"),
                self.define_from_variant("GRIDKIT_ENABLE_ENZYME", "enzyme"),
                self.define_from_variant("GRIDKIT_ENABLE_IPOPT", "ipopt"),
                self.define_from_variant("GRIDKIT_ENABLE_RESOLVE", "resolve"),
                self.define_from_variant("GRIDKIT_ENABLE_SUNDIALS", "sundials"),
                self.define_from_variant("GRIDKIT_ENABLE_UBSAN", "ubsan"),
                self.define_from_variant("GRIDKIT_ENABLE_CUDA", "cuda"),
                self.define_from_variant("GRIDKIT_ENABLE_HIP", "rocm"),
            ]
        )

        if self.spec.satisfies("+cuda"):
            args.append(self.define("CMAKE_CUDA_ARCHITECTURES", spec.variants["cuda_arch"].value))

        if self.spec.satisfies("+rocm"):
            args.append(self.define("CMAKE_HIP_ARCHITECTURES", spec.variants["amdgpu_target"].value))

        if self.spec.satisfies("+enzyme"):
            args.extend(
                [
                    self.define("CMAKE_C_COMPILER", f"{self.spec['llvm'].prefix}/bin/clang"),
                    self.define("CMAKE_CXX_COMPILER", f"{self.spec['llvm'].prefix}/bin/clang++"),
                ]
            )

        # Enzyme differentiates GPU code only when clang compiles it
        if self.spec.satisfies("+enzyme+cuda"):
            args.extend(
                [
                    self.define("CMAKE_CUDA_COMPILER", f"{self.spec['llvm'].prefix}/bin/clang++"),
                    self.define("CUDAToolkit_ROOT", self.spec["cuda"].prefix),
                ]
            )

        if self.spec.satisfies("+enzyme+rocm"):
            args.append(self.define("CMAKE_HIP_COMPILER", f"{self.spec['llvm'].prefix}/bin/clang++"))

        return args
