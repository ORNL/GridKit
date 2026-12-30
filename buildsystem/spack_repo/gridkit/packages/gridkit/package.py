# Copyright Spack Project Developers. See COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

from spack_repo.builtin.build_systems.cmake import CMakePackage
from spack.package import *

class Gridkit(CMakePackage):
    """Experimental code for prototyping interfaces betwen numerical libraries and network models."""

    homepage = "https://github.com/ORNL/GridKit"
    git = "https://github.com/ORNL/GridKit.git"

    maintainers("nkoukpaizan", "pelesh")

    version("develop", submodules=True, branch="develop")
    version("0.2.0", tag="v0.2.0", commit="d443aeb19748bf17c264d1013c37bb466f6d0136", submodules=True)

    variant("asan", default=False, description="Enable/Disable address sanitizer")
    variant("enzyme", default=False, description="Enable/Disable Enzyme")
    variant("mpi", default=False, description="Distributed EMT with MPI+X")
    variant("openmp", default=False, description="OpenMP loops and vector kernels")
    variant("ipopt", default=False, description="Enable/Disable Ipopt")
    variant("klu", default=False, description="Enable/Disable KLU")
    variant("resolve", default=False, description="Enable/Disable Re::Solve")
    variant("sundials", default=False, description="Enable/Disable SUNDIALS")
    variant("ubsan", default=False, description="Enable/Disable undefined behavior sanitizer")

    conflicts("+mpi", when="~sundials")
    depends_on("mpi", when="+mpi")
    depends_on("sundials+mpi", when="+mpi")
    depends_on("sundials~mpi", when="+sundials~mpi")
    conflicts("+klu", when="~sundials")

    depends_on("c", type="build")
    depends_on("cxx", type="build")
    depends_on("fortran", type="build")

    depends_on("enzyme", when="+enzyme")
    depends_on("ipopt", when="+ipopt")
    depends_on("resolve@gridkit-pinned+klu", when="+resolve+klu")
    depends_on("resolve@gridkit-pinned~klu", when="+resolve~klu")
    depends_on("sundials@7.8.0+klu", when="@0.2.0+sundials+klu")
    depends_on("sundials@7.8.0~klu", when="@0.2.0+sundials~klu")
    depends_on("sundials@7.8.0,partitioned-dae+klu", when="@develop+sundials+klu")
    depends_on("sundials@7.8.0,partitioned-dae~klu", when="@develop+sundials~klu")

    def cmake_args(self):
        args = []
        spec = self.spec

        args.extend(
            [
                self.define_from_variant("GRIDKIT_ENABLE_ASAN", "asan"),
                self.define_from_variant("GRIDKIT_ENABLE_ENZYME", "enzyme"),
                self.define_from_variant("GRIDKIT_ENABLE_MPI", "mpi"),
                self.define_from_variant("GRIDKIT_ENABLE_OPENMP", "openmp"),
                self.define_from_variant("GRIDKIT_ENABLE_IPOPT", "ipopt"),
                self.define_from_variant("GRIDKIT_ENABLE_RESOLVE", "resolve"),
                self.define_from_variant("GRIDKIT_ENABLE_SUNDIALS", "sundials"),
                self.define_from_variant("GRIDKIT_ENABLE_UBSAN", "ubsan"),
            ]
        )

        if self.spec.satisfies("+enzyme"):
            args.extend(
                [
                    self.define("CMAKE_C_COMPILER", f"{self.spec['llvm'].prefix}/bin/clang"),
                    self.define("CMAKE_CXX_COMPILER", f"{self.spec['llvm'].prefix}/bin/clang++"),
                ]
            )

        return args
