# EMT system response

[All six plots (PDF)](SystemResponse.pdf) · Select a case for its plot.

Case | Event | Bus | Pre-event RMS (kV) | RMS range (kV) | Final RMS (kV) | Peak RMS (kA) | Files
--- | --- | ---: | ---: | ---: | ---: | ---: | ---
[ThreeBusBasic](ThreeBusBasic/figures/ThreeBusBasic.png) | Line energization | 3 | 0.000 | 0.000–347.072 | 0.000 | 0.228 | [Solver](ThreeBusBasic/ThreeBusBasic.solver.json) · [Waveforms](ThreeBusBasic/ThreeBusBasic.waveforms.csv) · [RMS](ThreeBusBasic/ThreeBusBasic.rms.csv)
[ACTIVSg200](ACTIVSg200/figures/ACTIVSg200.png) | Three-phase fault | 149 | 237.409 | 10.530–247.433 | 242.277 | 8.341 | [Solver](ACTIVSg200/ACTIVSg200.solver.json) · [Waveforms](ACTIVSg200/ACTIVSg200.waveforms.csv) · [RMS](ACTIVSg200/ACTIVSg200.rms.csv)
[Hawaii](Hawaii/figures/Hawaii.png) | Three-phase fault | 1 | 137.106 | 30.067–141.283 | 137.113 | 15.011 | [Solver](Hawaii/Hawaii.solver.json) · [Waveforms](Hawaii/Hawaii.waveforms.csv) · [RMS](Hawaii/Hawaii.rms.csv)
[HawaiiComplete](HawaiiComplete/figures/HawaiiComplete.png) | Three-phase fault | 1 | 137.106 | 34.322–154.982 | 137.123 | 15.007 | [Solver](HawaiiComplete/HawaiiComplete.solver.json) · [Waveforms](HawaiiComplete/HawaiiComplete.waveforms.csv) · [RMS](HawaiiComplete/HawaiiComplete.rms.csv)
[WECC240](WECC240/figures/WECC240.png) | Three-phase fault | 4005 | 540.000 | 451.068–544.752 | 540.313 | 15.182 | [Solver](WECC240/WECC240.solver.json) · [Waveforms](WECC240/WECC240.waveforms.csv) · [RMS](WECC240/WECC240.rms.csv)
[WECC240Trip](WECC240Trip/figures/WECC240Trip.png) | Palo Verde generator trip | 1431 | 20.791 | 20.450–20.972 | 20.790 | 63.269 | [Solver](WECC240Trip/WECC240Trip.solver.json) · [Waveforms](WECC240Trip/WECC240Trip.waveforms.csv) · [RMS](WECC240Trip/WECC240Trip.rms.csv)

Waveforms show phase-to-ground voltages and switch currents around the event.
Dashed lines mark commands. Each phase opens at its next current zero.
The generator-trip speed range excludes the tripped unit.

RMS values use the preceding 60 Hz cycle, weighted by elapsed time and
reported at 1,200 Hz. The table combines the three line-to-line voltages
and three phase currents separately by taking the root mean square across
phases. The pre-event window ends at the first command.

## Reproduce

From the repository root, with an Enzyme build, NumPy and Matplotlib installed, run

```sh
cmake --build build -j 10 --target TransientSimulation
python3 examples/EMT/SystemResponse/plot.py --run
```

Omit `--run` to reuse the full monitor files in
`build/examples/EMT/SystemResponse/<case>/`. The WECC240 fault uses a
relative tolerance of `1e-4`. Only Hawaii uses the PSCAD speed reference.
