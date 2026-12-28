# EMT system response

The plots cover line energization, three-phase faults and the Palo Verde
generator trip.

Case | Event | Bus | Pre-event RMS (kV) | RMS range (kV) | Final RMS (kV) | Peak RMS (kA)
--- | --- | ---: | ---: | ---: | ---: | ---:
ThreeBusBasic | Line energization | 3 | 0.000 | 0.000–347.074 | 0.000 | 0.228
ACTIVSg200 | Three-phase fault | 149 | 237.603 | 10.606–247.793 | 242.332 | 8.379
Hawaii | Three-phase fault | 1 | 137.106 | 30.066–141.283 | 137.113 | 15.011
HawaiiComplete | Three-phase fault | 1 | 137.106 | 34.330–154.981 | 137.123 | 15.007
WECC240 | Three-phase fault | 4005 | 539.993 | 451.070–544.761 | 540.314 | 15.185
WECC240Trip | Palo Verde generator trip | 1431 | 20.790 | 20.449–20.964 | 20.796 | 63.304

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
It writes `SystemResponse.pdf` under `build/examples/EMT/SystemResponse/`.
Each case subfolder contains the solver settings, plot, waveforms, RMS
values and monitor output for that study.
Omit `--run` to reuse the monitor files.

Both WECC240 runs sample at 3,600 Hz. The WECC240 fault uses a relative
tolerance of `1e-4`. Only Hawaii uses the PSCAD speed reference.
