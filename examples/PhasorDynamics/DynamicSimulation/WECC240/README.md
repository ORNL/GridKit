# WECC240 inverse-time relays

The [WECC240 case](../../../../cases/PhasorDynamics/WECC240/WECC240.case.json)
has two feeds to CA230 (bus 5004). Each relay measures `ir2` and `ii2` and drives
`trip2` at the CA230 end of its line. Both use an illustrative pickup of 1.5 p.u.
on system base. The time dials are 0.04 for BELL and 0.05 for CA230TO.

Run from the repository root on Linux with NumPy and Matplotlib installed.

```bash
cmake --build build --target DynamicSimulation -j 10
python3 examples/PhasorDynamics/DynamicSimulation/WECC240/plot.py
```

The script selects study monitors in memory and passes the case to
`DynamicSimulation` on standard input. Each run writes a CSV here. The plots use
1 ms samples and measure trip delay at the first crossing of 0.5.

## Sustained fault

The fault stays applied. After BELL opens, the other feed carries about
10.4 p.u. until CA230TO opens. By 206 ms both CA230 terminal currents and
the fault current (bus voltage divided by fault impedance) remain below
10⁻⁶ p.u. The remote ends stay energized and draw line charging current.

![CA230 terminal currents, trip commands and bus voltages](figures/WECC240.isolation.png)

## Inverse time

Six times the fault impedance reduces each initial current from about 9.5 to
5.1 p.u. Isolation takes 297 ms with the same settings.

![Relay travel and trip delay for two fault impedances](figures/WECC240.inverse_time.png)

## Reset and repeated fault

An 80 ms fault clears before either relay trips. After a 40 ms gap, BELL and
CA230TO retain 27% and 21% travel. If the fault returns then, both feeds stop
supplying it within 160 ms of its return.

![Temporary and repeated faults compared at both terminals](figures/WECC240.reset.png)
