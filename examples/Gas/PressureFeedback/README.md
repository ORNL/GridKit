# Texas7k gas pressure feedback

[Plot viewer](index.html) · [Figure book](Texas7k-pressure.pdf) · [Signal extrema](extrema.csv) · [Post-event recovery](recovery.csv) · [Solver comparison](solver_comparison.csv)

- At bus 1, the 30 s withdrawal pulse lowered pressure by 55.37 kPa. Its two turbines lost 11.88 MW combined.
- Two seconds into the sustained withdrawal, the bus 1 turbines lost 11.88 MW at the close regulator setting, 0.0012 MW at the wider setting, and 2.6e-11 MW with pressure feedback disconnected.
- At 600 s after the 30 s demand-pulse scenario began, bus 1 pressure was -1.62 kPa from its starting value and combined shaft power was +0.30 MW from dispatch.
- For the equal-sized supply pulse, the two bus 1 turbines gained at most 2.48 MW. The pressure rebound after supply was restored took them 8.80 MW below dispatch.
- After the withdrawal and replenishment, the peak excursion was 26.92 MW. Across the last 10 s of the 600 s run, the maximum remaining departure was 0.852 MW (bus 1 combined shaft power).
- For the line opening and reclosing, the peak excursion was 2.60 mHz. Across the last 10 s of the 75 s run, the maximum remaining departure was 0.006 mHz (grid max absolute frequency deviation).

## Scenarios

| Scenario | Duration | Sampling | Solver settings | All signal families |
|---|---:|---:|---|---|
| Undisturbed operating point | 900 s | 2 s | [quiet.solver.json](quiet/quiet.solver.json) | [Figure](quiet/figures/overview.png) |
| Cedar Park electrical fault | 15 s | 0.025 s | [fault.solver.json](fault/fault.solver.json) | [Figure](fault/figures/overview.png) |
| Electrical fault · pressure feedback off | 15 s | 0.025 s | [fault_open.solver.json](fault_open/fault_open.solver.json) | [Figure](fault_open/figures/overview.png) |
| 30-second gas demand pulse | 90 s | 0.25 s | [pulse.solver.json](pulse/pulse.solver.json) | [Figure](pulse/figures/overview.png) |
| Gas pulse with a cleared electrical fault | 60 s | 0.05 s | [compound.solver.json](compound/compound.solver.json) | [Figure](compound/figures/overview.png) |
| Sustained gas demand | 300 s | 1 s | [hold.solver.json](hold/hold.solver.json) | [Figure](hold/figures/overview.png) |
| Sustained demand · pressure feedback off | 300 s | 1 s | [hold_open.solver.json](hold_open/hold_open.solver.json) | [Figure](hold_open/figures/overview.png) |
| Sustained demand · wider regulator margin | 300 s | 1 s | [hold_wide.solver.json](hold_wide/hold_wide.solver.json) | [Figure](hold_wide/figures/overview.png) |
| Two gas demand steps and recovery | 900 s | 2 s | [staggered.solver.json](staggered/staggered.solver.json) | [Figure](staggered/figures/overview.png) |
| Two delivery buses · successive pulses | 150 s | 0.5 s | [two_pulses.solver.json](two_pulses/two_pulses.solver.json) | [Figure](two_pulses/figures/overview.png) |
| Withdrawal followed by gas replenishment | 150 s | 0.25 s | [balanced.solver.json](balanced/balanced.solver.json) | [Figure](balanced/figures/overview.png) |
| Gas supply pulse at the turbine header | 90 s | 0.25 s | [surplus.solver.json](surplus/surplus.solver.json) | [Figure](surplus/figures/overview.png) |
| Temporary gas transfer between two turbine hubs | 120 s | 0.25 s | [transfer.solver.json](transfer/transfer.solver.json) | [Figure](transfer/figures/overview.png) |
| Round Rock–Cedar Park circuit opening and reclosing | 75 s | 0.1 s | [reclose.solver.json](reclose/reclose.solver.json) | [Figure](reclose/figures/overview.png) |
| Cedar Park fault and one-minute recovery | 60 s | 0.05 s | [fault_recovery.solver.json](fault_recovery/fault_recovery.solver.json) | [Figure](fault_recovery/figures/overview.png) |
| Gas demand pulse · ten-minute recovery | 600 s | 0.5 s | [pulse_long.solver.json](pulse_long/pulse_long.solver.json) | [Figure](pulse_long/figures/overview.png) |
| Withdrawal and replenishment · ten-minute recovery | 600 s | 1 s | [balanced_long.solver.json](balanced_long/balanced_long.solver.json) | [Figure](balanced_long/figures/overview.png) |
| Cedar Park fault · five-minute recovery | 300 s | 0.25 s | [fault_long.solver.json](fault_long/fault_long.solver.json) | [Figure](fault_long/figures/overview.png) |

## Comparisons and time windows

- [Withdrawal and replenishment · ten-minute recovery · late response](balanced_long/recovery/figures/overview.png)
- [Gas demand pulse · ten-minute recovery · late response](pulse_long/recovery/figures/overview.png)
- [Cedar Park fault · five-minute recovery · late response](fault_long/recovery/figures/overview.png)
- [Effect of pressure feedback · sustained demand](comparisons/hold_effect/figures/overview.png)
- [Effect of regulator margin · sustained demand](comparisons/margin_effect/figures/overview.png)
- [Two gas demand steps and recovery · late response](staggered/recovery/figures/overview.png)
- [Cedar Park electrical fault · clearing detail](fault/clearing/figures/overview.png)
- [Effect of pressure feedback · electrical fault](comparisons/fault_effect/figures/overview.png)

## Late voltage and pressure oscillations

[Diagnosis and proposed fixes](diagnosis.md) · [Controller signals](reactive_controls/figures/overview.png) · [Single-loop test](mobeetie_loop_test/figures/overview.png) · [Direct canonical-case check](canonical_check/canonical_check.solver.json).

## Model and measurement

The nominal [study input](models/coupled.case.json) adds the all-channel monitors to the [combined Texas7k case](../../../cases/PhasorDynamics/Texas7k/Texas7k.case.json). All scenarios use the [Texas7k state](../../../cases/PhasorDynamics/Texas7k/Texas7k.state.json). Each of 418 turbine withdrawals was matched to the native initial dispatch with $Q_{base}=q_0/(W_{fnl}+P_{m0}/(T_{rate}K_{turb}))$, using MW for power and turbine rating. One pressure signal per delivery bus supplies the linked governors. The shared inputs can be regenerated with `python3 examples/Gas/PressureFeedback/models/prepare.py`. [Calibration table](models/coupled.calibration.csv) · [Source hashes](models/source.json).

The regulator setpoints are synthetic. The close and wide settings use 99.5% and 95% of initial absolute gas pressure. The smooth minimum gives initial delivery factors of 0.998909 and approximately 1, respectively. Each governor’s initial valve stroke is trimmed to deliver the same initial shaft power and fuel. The open control uses actual fuel with pressure disconnected.

Each family figure overlays all its channels. Pressure factors are reconstructed at the 418 fuel ports. The other 13,380 signals are native monitors. Changes use each run’s initial value. Pressure is in kPa, fuel use in kg/s, shaft power in MW, rotor frequency in mHz and linepack in kg. Matched difference plots subtract changes on identical sample grids. Peaks and the last-ten-second recovery statistics use the recorded samples.

The paired 15 s Cedar Park fault cases use identical solver settings at the example’s relative tolerance of 1e-3. Tighter feedback-off trials encountered very small steps after clearing.

The ten-minute gas replays use a 0.1 s BDF2 step. A 0.05 s step check through 200 s changed the recorded pressures by at most 1.00 kPa for the demand pulse and 2.12 kPa for withdrawal/replenishment. The 900 s two-site case uses 0.05 s BDF2. Its 0.1 s repeat ended within 0.10 kPa at both perturbed delivery buses. The 300 s fault uses adaptive IDA (rtol 1e-3, atol 1e-8, BDF order at most two). The fine event windows preserve peaks between the coarser long-run samples.

## Reproduce

Run a solver in its scenario folder so the native CSV lands beside it. From the repository root:

```sh
python3 examples/Gas/PressureFeedback/models/prepare.py
(cd examples/Gas/PressureFeedback/balanced && ../../../../build/application/PhasorDynamics/DynamicSimulation balanced.solver.json)
python3 examples/Gas/PressureFeedback/plot.py balanced
```

After running all scenarios, use `plot.py` without arguments, followed by `recovery.py`, `compare_solver.py` and `report.py` to regenerate the tables and figure book.
