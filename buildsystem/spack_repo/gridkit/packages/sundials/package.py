from spack_repo.builtin.packages.sundials.package import Sundials as BuiltinSundials

from spack.package import *

class Sundials(BuiltinSundials):
    version("7.9.0", tag="v7.9.0", commit="312fc0f3684f27209ca9dc9249d194436eb41a7a")
    version("7.8.0", tag="v7.8.0", commit="aedc088437064dd55b35c000145f7f5db6ee49e3")
    version("partitioned-dae", branch="feature/partitioned-dae-stepper")

    # Keep each partition's IDA history across outer steps instead of reinitializing it.
    # Remove once the branch stops calling IDAReInit after every outer step.
    patch("pdaestep-keep-partition-history.patch", when="@partitioned-dae")

    # Reuse the coupled Jacobian for up to 20 outer steps, as ARKStep does, instead of every step.
    # Remove once the branch adds an lsetup frequency to PDAEStep.
    patch("pdaestep-lsetup-frequency.patch", when="@partitioned-dae")

    # Let the user advance the partitions, for example in parallel, instead of one after another.
    # Remove once the branch can advance partitions concurrently.
    patch("pdaestep-advance-partitions.patch", when="@partitioned-dae")

    # Extrapolate the coupling variables over the outer step instead of holding them.
    # Remove once the branch generalizes w to a polynomial.
    patch("pdaestep-coupling-extrapolation.patch", when="@partitioned-dae")

    # Adapt the outer step with the coupled correction as its error estimate.
    # Remove once the branch supports adaptive outer steps.
    patch("pdaestep-adaptive-outer-step.patch", when="@partitioned-dae")

    # The branch registers ark_partitioned_dae.c without its .out file, which breaks install.
    # Remove once the branch includes examples/arkode/C_serial/ark_partitioned_dae.out.
    @when("@partitioned-dae")
    def patch(self):
        filter_file(
            r'^\s*"ark_partitioned_dae\.c\\;\\;develop"\s*$',
            "",
            join_path("examples", "arkode", "C_serial", "CMakeLists.txt"),
        )
