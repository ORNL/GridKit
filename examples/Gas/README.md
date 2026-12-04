# Texas7k gas and electric dynamics

These studies share the [coupled Texas7k case and state](../../cases/PhasorDynamics/Texas7k).
Both apply the event at 6 s. The withdrawal study also includes a 300 s run.

- [Bus fault](BusFault/README.md) at Cedar Park electrical bus 140241.
- [Gas withdrawal](GasWithdrawal/README.md) at gas load 119.

## Run and plot

From the repository root, with an Enzyme build, NumPy and Matplotlib:

```sh
cmake --build build --target DynamicSimulation
ctest --test-dir build -R '^(BusFault|GasWithdrawal)_Texas7k$' -j 2 --output-on-failure
for scenario in BusFault GasWithdrawal; do
    python3 examples/Gas/plot.py \
        "build/examples/Gas/$scenario/Texas7k.$scenario.solver.json" \
        "examples/Gas/$scenario/figures"
done
```
