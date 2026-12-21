# EMT reproduction results

GridKit times are single-run CPU seconds from `TransientSimulation`
(`Complete in`) with adaptive IDA, `rel_tol = 1e-3` and monitor output.
The timer starts after initialization. Some studies ran concurrently.
Published times are transcribed or converted to seconds. A dash means
the paper gives no matched runtime. Differences in hardware, starting
conditions, control schedules and model size preclude a solver speedup
claim. No new PSCAD runs were made.

## RE-INTEGRATE

[Marthi et al., Figs. 3–5](https://doi.org/10.1109/PESGM52009.2025.11225390)
report waveform comparisons. The RLC case uses the analytical solution
as an independent check. Each run includes 10 ms before closing.

| Study | Baseline | Authors | GridKit (s) | Check |
| --- | --- | --- | ---: | --- |
| [PV, 3 s](ReintegratePV/README.md) | Earlier PV study, — | ImEx, — | 8.68 | Fig. 3 RMSE of 13.4 A for boost current and 23.0 V for link voltage |
| [RLC, 0.5 s](ReintegrateRLC/README.md) | Simulink, — | Implicit Euler, — | 0.00692 / 0.000801 / 0.000319 | Analytical relative L2 error of 1.29% / 1.07% / 1.07% |

The RLC intervals of 0.1, 1 and 10 ms control GridKit output. The
published comparison fixes the integration step at those values. The
PV panel curve and gains are estimates.

## Extreme fast charging

[Debnath and Choi, Table I](https://doi.org/10.1109/TPWRS.2022.3212639)
use a 1 µs step. The first three rows match their stated durations.
All rows use switched PWM. Each group represents identical parameters,
states, carriers and commands at one load bus.

| Study | PSCAD (s) | Authors (s) | Reported ratio | GridKit (s) | Check |
| --- | ---: | ---: | ---: | ---: | --- |
| [15 chargers, 0.2 s](XFC15/README.md) | 900 | 51.84 | 17.88× | 9.53 | 15 individual chargers. Fig. 8 RMSE of 13.5 A and 12.3 V |
| [300 chargers, 0.25 s](XFC300/README.md) | 208,533.6 | 766.8 | 271.95× | 9.18 | Three groups, six Bergeron lines. Fig. 11 RMSE of 48.1 A and 86.3 V |
| [150 chargers, 0.2 s](XFC150/README.md) | 47,160 | 576 | 81.875× | 50.59 | Ten groups, two local Bergeron lines. Final cycle 11.40 MW versus 9.81 MW in Fig. 15 |
| [15, power / voltage step, 0.4 s](XFC15/README.md) | — | — | — | 23.92 / 26.65 | Link voltage RMSE of 92.3 / 32.4 V |
| [300, power step, 0.4 s](XFC300/README.md) | — | — | — | 23.54 | Fig. 12 link voltage RMSE of 170 V |
| [300, A–B fault, 0.24 s](XFC300/README.md#transmission-fault) | — | — | — | 16.51 | Five Bergeron lines. Fig. 14 voltage magnitude RMSE of 10.2 kV |

The first row's printed hours divide to 17.36×. The report
does not explain the 17.88× entry. The authors give no hardware-matched
comparison with GridKit. The [full 300-charger check](XFC300/README.md#one-cycle-check)
took 28.0 s for one cycle with π lines. Its grouped equivalent took
0.216 s. This illustrates the effect of repeated equipment on runtime.
The 150-charger switched π case took 22.68 s. The individual continuous-duty
case took 1.53 s. The paper leaves the 118-bus placement and orders unclear.

## MARS

[ORNL/TM-2022/2572, §3.3.4](https://info.ornl.gov/sites/publications/Files/Pub188750.pdf)
reports up to 17,000× speedup and greater than 98% accuracy for its
high-fidelity model. The report gives no matched elapsed-time pair.
Fault rows list results without and with VSG support, in that order.

| Study | PSCAD (s) | Authors (s) | GridKit (s) | Check |
| --- | ---: | ---: | ---: | --- |
| [Fixed cells, 3 s](MARSReduced/README.md) | — | — | 0.109 / 0.113 | Lossless / with losses. 100 MW export, 10.33 MW DC power RMSE against Fig. 6 |
| [Individual cells, 0.5 s](MARSPittsburg/README.md) | — | — | 5.81 | 1,500 capacitors, 888 continuous-duty supplies. 1,356–1,734 V, 0.66% energy imbalance |
| [Grouped supplies, 35 ms](MARSPittsburg/figures/MARSPittsburg.Switched.png) | — | — | 3.30 | 10 kHz PWM. Different dispatch and initial current from Fig. 8 |
| [Three-phase fault, 5 s](MARSPittsburg/README.md#reference-comparisons) | — | — | 1.20 / 1.05 | Without VSG, 100.0 MW versus 77.2 MW in Fig. 16 |
| [A–B fault, 10 s](MARSPittsburg/README.md#reference-comparisons) | — | — | 1.75 / 1.58 | With VSG, 63.8 Mvar versus 129.0 Mvar in Fig. 17 |

Both fault voltages without VSG pass independent phasor checks on
the reduced grid. The original Pittsburg network and control gains
remain unavailable. The paper overlays use digitized traces or caption
values as documented in each example. Differences cannot establish their cause.
