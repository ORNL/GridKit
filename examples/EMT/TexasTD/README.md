# TexasTD

Simulate 10 ms on the 20-million-bus Texas grid. The phase A fault starts at
0.25 ms. At 1 ms the switch receives the command to open at the next current zero.

## Build

Start in the GridKit root. CMake needs Clang, matching Enzyme, OpenMP and
SUNDIALS 7.8+ with IDAS, ARKODE, MPI+X and KLU built with the cluster's MPI.
For nonstandard installs, add the installation prefixes to `CMAKE_PREFIX_PATH`.

```bash
git submodule update --init third-party/nlohmann-json third-party/magic-enum
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
  -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++ \
  -DGridKit_ENABLE_ENZYME=ON -DGridKit_ENABLE_SUNDIALS=ON \
  -DGridKit_ENABLE_MPI=ON -DGridKit_ENABLE_OPENMP=ON
cmake --build build -j 4 --target PartitionTexasTD TransientSimulation
export PATH="$PWD/build/application/EMT:$PATH"
```

## Prepare once

Skip this command if you already have `parts.json`. It splits the original
exports into a new case directory.

```bash
PartitionTexasTD ../TexasTD.case.json ../TexasTD.state.json ../TexasTD
```

Set `CASE` to the directory containing `parts.json`. All nodes must be able
to read this directory and the executables at the same paths.

```bash
CASE=../TexasTD
cp examples/EMT/TexasTD/TexasTD.solver.json "$CASE/"
cd "$CASE"
PartitionTexasTD --verify parts.json
```

## Run with Slurm

Run from the case directory with 2 to 5,643 MPI ranks. Rank zero owns
transmission. The solver assigns whole distribution networks at launch.

```bash
NODES=4
RANKS_PER_NODE=16
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

srun -N "$NODES" -n "$((NODES * RANKS_PER_NODE))" \
  --ntasks-per-node="$RANKS_PER_NODE" --cpus-per-task="$OMP_NUM_THREADS" \
  --cpu-bind=cores --kill-on-bad-exit=1 \
  TransientSimulation TexasTD.solver.json
```
