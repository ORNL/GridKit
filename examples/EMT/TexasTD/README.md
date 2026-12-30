# TexasTD

## Build

From the GridKit root, use matching Clang and Enzyme, OpenMP, and SUNDIALS
7.8+ with IDAS, ARKODE, MPI+X and KLU. Use the same MPI for the build and run.

```bash
ENZYME_DIR=/path/to/enzyme
SUNDIALS_DIR=/path/to/sundials
git submodule update --init third-party/nlohmann-json third-party/magic-enum
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
  -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++ \
  -DGridKit_ENABLE_ENZYME=ON -DENZYME_DIR="$ENZYME_DIR" \
  -DGridKit_ENABLE_SUNDIALS=ON -DSUNDIALS_DIR="$SUNDIALS_DIR" \
  -DGridKit_ENABLE_MPI=ON -DGridKit_ENABLE_OPENMP=ON
cmake --build build -j 4 --target PartitionTexasTD TransientSimulation
```

## Prepare once

Use the original one-record-per-line exports and a new shared run directory.
Run these commands on one compute node.

```bash
DATA=/path/to/exports
RUN=/path/to/shared/run
BIN=$PWD/build/application/EMT
mkdir -p "$RUN"
cp examples/EMT/TexasTD/TexasTD.solver.json "$RUN/"
cd "$RUN"
"$BIN/PartitionTexasTD" "$DATA/TexasTD.case.json" "$DATA/TexasTD.state.json" texas
"$BIN/PartitionTexasTD" --verify texas/parts.json
```

## Run

In a Slurm allocation, choose 2 to 5,643 total ranks. The solver assigns
whole networks at launch. One rank per node on 5,643 nodes gives rank zero
the transmission system and each other rank one distribution network.

```bash
NODES=4
RANKS_PER_NODE=16
THREADS=1
export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=1
srun -N "$NODES" -n "$((NODES * RANKS_PER_NODE))" --ntasks-per-node="$RANKS_PER_NODE" \
  -c "$THREADS" --cpu-bind=cores --kill-on-bad-exit=1 \
  "$BIN/TransientSimulation" "$RUN/TexasTD.solver.json"
```

The fault closes on phase A at 0.25 ms. The 1 ms opening command waits for
current zero. Success requires one opening between 1 and 9 ms, no pending
openings and completion at 10 ms.
