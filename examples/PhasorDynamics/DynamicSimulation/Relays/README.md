# Overcurrent relays

Only the first outage in the two-area study is scheduled. Each subsequent
opening comes from a relay measuring one branch current. Each relay sends
its latched `trip` signal to both breakers on that branch.

Run these commands from the repository root after building `DynamicSimulation`
with the examples enabled. CMake copies the case, state and solver files
into the example directory. The simulator writes each CSV there.

```powershell
Push-Location build/examples/PhasorDynamics/DynamicSimulation/Relays
$sim = "../../../../application/PhasorDynamics/DynamicSimulation.exe"
& $sim TwoAreaNoRelays.solver.json
& $sim TwoAreaRelays.solver.json
& $sim ThreeBusClassicalRelay.solver.json
Pop-Location
```

## Two-area cascade

[TwoAreaRelays](../../../../cases/PhasorDynamics/TwoArea/TwoAreaRelays.case.json)
uses the original two-area network and operating point. The relay settings
intentionally produce a cascade in this synthetic example. Currents are
in per unit on the 100 MVA system base.

| Time (s) | Circuit opened | Cause | Pickup (p.u.) | Peak current before opening (p.u.) |
| ---: | --- | --- | ---: | ---: |
| 0.500 | `BR_6_7_1` | Scheduled outage | | |
| 0.710 | `BR_6_7_2` | Definite time, 0.20 s | 10.0 | 13.83 |
| 1.021 | `BR_8_9_1` | Definite time, 0.30 s | 8.5 | 9.12 |
| 1.365 | `BR_8_9_2` | Inverse time, time dial 0.30 | 11.0 | 16.17 |

The first outage shifts current to the other 6-7 circuit. Its trip leaves
both loads supplied through 8-9. The first 8-9 relay trips, pushing the
last circuit above pickup. The final trip isolates the two loads together.
The generators remain energized in separate islands.

![Two-area current, voltage and active load with and without relays](figures/TwoAreaRelays.png)

Both studies start at 2,734 MW of active load. At 2 s the original case
still serves 2,590 MW. With relays, both load voltages and active powers
fall to zero by 1.366 s. While the loads remain connected their demand
falls with squared voltage because both are constant impedances.

### Reading the output

- The CSV samples are 1 ms apart. The scheduled event has a pre-event
  and a post-event sample. Relay times use the first `trip` crossing of 0.5.
- Circuit 6-7 uses `ir1` and `ii1` at bus 6. Both 8-9 circuits use `ir2`
  and `ii2` at bus 9. The branch magnitude columns are `im1` and `im2`.
- Bus numbers 7 and 8 have names `3` and `13`, so their voltage columns
  are `Bus_3_Vm` and `Bus_13_Vm`.
- The relay case reports signed load injections. Total consumption in MW
  is `-100 * (LoadZ_load_7_2_p + LoadZ_load_8_1_p)`. The original case
  reports rectangular voltages. For each load, use
  `100 * (Vr² + Vi²) * R / (R² + X²)` to recover its consumption in MW.
- The relay model uses smooth travel limits. The inverse-time travel
  reaches about -0.025 before pickup, which affects its operating time.

## Three-bus reset

[ThreeBusClassicalRelay](../../../../cases/PhasorDynamics/Toy/ThreeBusClassicalRelay.case.json)
uses a definite-time relay on `BR_1_3` with pickup at 1.25 p.u. and a
0.20 s delay. Opening `BR_2_3` for 80 ms raises the measured current
above pickup. Travel peaks at 0.40 and decays after the circuit returns.
A later swing also clears before the relay trips.

![Current, relay travel and trip command for the short outage](figures/ThreeBusClassicalRelay.png)
