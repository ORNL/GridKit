# ParaEMT WECC240

Three-phase EMT case from the public ParaEMT WECC240 data
(`ParaEMT_public` revision `d79d735a`, `pfd_240_1_1.json` and `240bus.xls`).
The [case](WECC240ParaEMT.case.json) has 243 grid buses, 111 synchronous
machines and 91 plants of `Repca`, `Reecb` and `Regca`, each with its own `Pmu`.

The [state](WECC240ParaEMT.state.json) has the Palo Verde breaker closed
between buses 8217 and 1431 at the same voltage, carrying 2251 MW.
At bus 3933, shifting 9.612 kW from NG to ND brings ND to its lower limit
of zero active power. The 25 `Hygov` gates use the same
[steady-state droop relation](../WECC240/README.md#development) as WECC240.

The [GeneratorTrip example](../../../examples/EMT/TransientSimulation/GeneratorTrip/README.md)
opens the breaker to trip the nuclear unit.
