# Distributed line response

[GridKit waveforms (PDF)](LineDistributed.pdf) · [73 PSCAD comparisons (PDF)](LineDistributed.comparison.pdf) · [Results (CSV)](errors.csv) · [LineDistributed model](../../../../GridKit/Model/EMT/Component/Line/LineDistributed/README.md)

A 1 kV, 120 µs pulse drives each 80 km line through its high-frequency
surge impedance. The load has the same resistance. The overhead cases
show the aerial mode.

Line | Resistance at each end (Ω) | Flight time (µs) | Peak receiving voltage (V)
--- | ---: | ---: | ---:
138 kV, single Hawk | 369.0 | 267.6 | 491.9
345 kV, twin Drake | 282.4 | 268.0 | 494.8
765 kV, quad Drake | 257.5 | 268.0 | 496.7
Screened cable | 37.5 | 404.7 | 425.9

![Receiving voltages, currents and pulse fronts](Pulse/figures/pulse.png)

## PSCAD validation

The table gives the largest error in each study over the full recordings at
the GridKit monitor times. Voltage and current maxima use the corresponding
PSCAD peak across all channels. Relative L2 uses all samples and channels.
The largest discrepancies occur on steep wavefronts.

Study | Cases | Max V (%) | Relative L2 V (%) | Max I (%) | Relative L2 I (%)
--- | ---: | ---: | ---: | ---: | ---:
[Lossless reflections](Bergeron) | 4 | <1e-10 | <1e-10 | <1e-10 | <1e-10
[Distributed and lumped lines](Lumped) | 5 | 0.413 | 0.488 | 0.270 | 0.487
[Pulse response](Pulse) | 4 | 0.383 | 0.021 | 0.387 | 0.021
[Distance and soil](Propagation) | 10 | 0.603 | 0.022 | 0.578 | 0.021
[Phase coupling](Coupling) | 2 | 0.155 | 0.014 | 0.177 | 0.015
[Fast and slow surges](Surge) | 6 | 0.011 | 0.012 | 0.011 | 0.012
[Overhead line and cable](Junction) | 2 | 0.148 | 0.020 | 0.507 | 0.035
[Closing angle](Energization) | 37 | 0.888 | 0.015 | 0.901 | 0.041
[Faults](Fault) | 3 | 0.403 | 0.009 | 0.888 | 0.016

![GridKit and PSCAD fault comparison](Fault/figures/Fault.comparison.png)

[Reference construction, sampling and reproduction](reference/README.md)

## Waveforms

Study | What to look for
--- | ---
[Frequency response](Pulse/figures/frequency.png) | Series resistance, characteristic impedance, attenuation and phase delay from 1 Hz to 1 MHz.
[Distance](Propagation/figures/distance.png) | At 25, 80 and 200 km, the earth-return pulse broadens and its peak falls from 443 to 314 V.
[Soil](Propagation/figures/soil.png) | The leading and trailing edges shift with soil resistivity from 10 to 1,000 Ω·m.
[Fast and slow surges](Surge/figures/surges.png) | Compare double-exponential sources with 2.09 µs and 250 µs times to crest.
[Phase coupling](Coupling/figures/coupling.png) | A pulse on A induces −155 V and then +127 V on both B and C.
[Reflections](Bergeron/figures/reflections.png) | A 750 V wave reaches an open circuit or a 900, 300 or 75 Ω load.
[Overhead and cable junction](Junction/figures/junction.png) | Swapping the order of the two 80 km sections reverses the reflected voltage polarity.
[Distributed and lumped models](Lumped/figures/lumped.png) | Compare a pure delay with 1, 5, 20 and 80 lossless π sections.
[Energization](Energization/figures/energization.png) | Closing at phase A's rising zero reduces its peak from 508 to 303 kV. Phase B still reaches 508 kV in magnitude.
[Closing angle](Energization/figures/closing-angle.png) | The largest of the three phase peaks ranges from 1.718 to 1.824 p.u. over 37 simultaneous closures.
[Faults](Fault/figures/faults.png) | Compare phase A and three-phase faults to ground at the receiving terminal.
[Clearing](Fault/figures/clearing.png) | Following the 15 ms opening command, B, A and C clear at 16.396, 19.587 and 21.656 ms.
[Fast-surge check](Surge/figures/validation.png) | Compare the fitted time-domain model with a Fourier calculation using the original line parameters.

![Three-phase voltages and fault currents](Fault/figures/faults.png)

## Line models

These are illustrative geometries. The overhead cases use OpenLine's
138 kV wood H-frame and horizontal 345 and 765 kV lattice towers, two
grounded EHS 3/8 shield wires and 0.457 m bundle spacing. Mean heights
allow for insulators and 4 m of sag on phases, 3 m on shields. Wires
are nonmagnetic solid equivalents using catalog diameters and 20 °C DC
resistances. Soil resistivity defaults to 100 Ω·m.

GridWorkbench computes the series impedance and shunt admittance with
skin effect and complex-depth earth return. After bundle and shield
reduction, ideal transposition gives two equal aerial modes and one
earth-return mode. Each distinct delay has one matrix propagation fit.
The cable uses a 12 mm radius solid copper core, a thick concentric
copper return at 31 mm and a lossless dielectric with relative
permittivity 2.3.

## Numerical checks

The fits use alternating samples on a 0.1 Hz to 4 MHz grid. Propagation
includes a 5 ppm attenuation margin. The remaining 600 frequencies
pass the modal two-port passivity checks. Maximum relative error in
characteristic admittance is 0.045%. Maximum absolute propagation error
is 0.000153. These checks cover the sampled frequencies.

GridKit uses adaptive IDA steps and includes algebraic variables in the
error test. Tightening the relative tolerance from `1e-6` to `1e-7`
changed the receiving voltages by at most 0.016 V for the phase pulse
and 7.8 V for the phase A fault. The script also checks the lossless
reflection sequence and reconstructs the phase voltages from separate
modal simulations.

[IDA steps during pulse and 60 Hz excitation](Propagation#adaptive-steps) · [Wave arrivals and current zero](Fault#adaptive-steps)

## Run

From a configured Enzyme build, run the 73 voltage checks and compare
voltages and currents with the saved PSCAD samples.

```sh
cmake --build build -j 10 --target TransientSimulation
ctest --test-dir build -R '^EMT_LineDistributed_.*_validation$' -j 6 --output-on-failure
python3 examples/EMT/Validation/plot.py
```

The last command uses NumPy and Matplotlib. It writes the sampled comparisons
to `build/examples/EMT/Validation/LineDistributed/`. The linked report uses
the full recordings.
