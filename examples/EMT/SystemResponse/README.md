# EMT system response

The plots show the response to each event in the EMT examples.

Case | Event | Bus | Pre-event RMS (kV) | RMS range (kV) | Final RMS (kV) | Peak RMS (kA)
--- | --- | ---: | ---: | ---: | ---: | ---:
ThreeBusBasic | Line energization | 3 | 0.000 | 0.000–347.074 | 0.000 | 0.228
ACTIVSg200 | Three-phase fault | 149 | 237.409 | 10.520–247.507 | 242.384 | 8.346
Hawaii | Three-phase fault | 1 | 137.106 | 30.067–141.283 | 137.113 | 15.011
HawaiiComplete | Three-phase fault | 1 | 137.106 | 34.322–154.983 | 137.123 | 15.007
WECC240 | Three-phase fault | 4005 | 540.003 | 451.085–544.752 | 540.314 | 15.182
WECC240Trip | Palo Verde generator trip | 1431 | 20.786 | 20.450–20.968 | 20.792 | 63.279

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

The script reads the example solver files from `build/examples/EMT/`.
It writes `SystemResponse.pdf` under `build/examples/EMT/SystemResponse/`
and each plot, waveform CSV, RMS CSV and monitor file in a case subfolder.
Omit `--run` to reuse the monitor files.

Both WECC240 runs sample at 3,600 Hz. The WECC240 fault uses a relative
tolerance of `1e-4`. Only Hawaii uses the PSCAD speed reference.
