# Texas7k coupled gas and electric studies

All three studies start from the same [Texas7k coupled operating point](../../../../cases/Gas/Texas7kCoupled/README.md).

| Study | Disturbance |
|---|---|
| [Bus fault](BusFault/README.md) | Electric fault at Cedar Park and the resulting change in turbine fuel demand |
| [Withdrawal](Withdrawal/README.md) | Sustained gas withdrawal and pressure-limited generation at junction 1 |
| [Replenishment](Replenishment/README.md) | Reversal of the withdrawal and recovery of turbine power |

From the repository root, run and plot any study with a configured Enzyme build.
Set `study` to `BusFault`, `Withdrawal`, or `Replenishment`.

```sh
study=Withdrawal
repo=$PWD
example=examples/Gas/DynamicSimulation/Texas7kCoupled
cmake --build build --target DynamicSimulation -j 10
(cd "build/$example/$study" && "$repo/build/application/PhasorDynamics/DynamicSimulation" "$study.solver.json")
python3 "$example/plot.py" "$study" "build/$example/$study/$study.csv" cases/Gas/Texas7kCoupled/Texas7kCoupled.case.json
```
