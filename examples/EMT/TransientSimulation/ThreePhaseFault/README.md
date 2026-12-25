# Three-Phase Fault

A switch applies a three-phase fault and clears it, each phase at its next
current zero.

## ACTIVSg200

This example uses the
[ACTIVSg200 case](../../../../cases/EMT/ACTIVSg200/README.md).
Switch `fault_switch` closes at 50 ms to apply a three-phase fault at bus 149.
From 150 ms each phase opens at its next current zero, at 152.3, 155.1 and
157.8 ms.

![Fault waveforms](figures/ACTIVSg200.waveforms.png)
![Fault clearing](figures/ACTIVSg200.clearing.png)
![Synchronous machines](figures/ACTIVSg200.machines.png)
![Governors and exciters](figures/ACTIVSg200.controllers.png)

## Hawaii

This example uses the [Hawaii case](../../../../cases/EMT/Hawaii/README.md)
and compares it with a PSCAD 5.1 simulation of the same system, whose
[project](reference/HawaiiEMT.pscx) is included. Switch `fault_switch` closes
at 1 s to apply a three-phase reactor fault at bus 1, and opens from 1.15 s.
The test compares the generator speeds with the PSCAD
[reference](reference/Hawaii.omega.ref.csv) using a relative error limit of
3e-4. IDA uses a relative tolerance of 1e-7.

Each file in [reference](reference) has PSCAD outputs under the names of the
GridKit monitors. Generator speed, measured voltage, mechanical power, field
voltage and plant commands are sampled at 240 Hz. Torque, bus voltages,
converter currents and fault currents are sampled at 3600 Hz from 0.95 s
to 1.35 s. The torque reference scales each PSCAD machine-base value by its
rating divided by the 100 MVA system base.

![Fault waveforms](figures/Hawaii.waveforms.png)
![Fault clearing](figures/Hawaii.clearing.png)
![Synchronous machines](figures/Hawaii.machines.png)
![Governors and exciters](figures/Hawaii.controllers.png)
![Plant controls](figures/Hawaii.plants.png)

## HawaiiComplete

The [HawaiiComplete case](../../../../cases/EMT/HawaiiComplete/README.md)
uses the same fault and switching commands with the full set of controls.
The PSCAD speed comparison applies only to Hawaii.

## WECC240

This example uses the [WECC240 case](../../../../cases/EMT/WECC240/README.md).
Switch `fault_switch` closes at 1 s to apply a three-phase reactor fault at
bus 4005. From 1.15 s each phase opens at its next current zero, at 1152.6,
1157.4 and 1162.2 ms.

![Fault waveforms](figures/WECC240.waveforms.png)
![Fault clearing](figures/WECC240.clearing.png)
![Synchronous machines](figures/WECC240.machines.png)
![Governors and exciters](figures/WECC240.controllers.png)
![Plant controls](figures/WECC240.plants.png)
