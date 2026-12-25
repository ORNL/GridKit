# State Input Format

A state file separates the model definition from its initial state.

This also separates the case from the dispatch. One canonical `texas.case.json` can have multiple operating points:

- `texas-summer2025.state.json`
- `texas-winter2025.state.json`
- `texas-summer2026.state.json`

For example `texas-summer2025.state.json` might be structured as:

```json
"header":{
    "format_version": 0.2,
    "format_revision": 0,
    ...
},
"buses":{
    ...
},
"devices":{
    ...
}
```

Bus entries are keyed by the case bus `number`. Device entries are keyed by the case device `id`.

Each entry gives initial port values and operating settings.

Buses own their voltage outputs. Devices own their terminal current outputs. These values support initialization across PowerFlow, OPF, PhasorDynamics, and EMT.

## Bus

### RMS State (PowerFlow & PhasorDynamics)

RMS voltages use real and imaginary parts:

```json
"2533":{
    "Vr": 0.9289638822595822,
    "Vi": -0.39534548980249884
}
```

### ABC State (EMT)

EMT bus entries give instantaneous phase voltages. Device entries give currents. Each model defines any other initial states or history it needs.

```json
"2533":{
    "va": 0.9289638822595822,
    "vb": -0.39534548980249884,
    "vc": -0.39534548980249884
}
```

## Devices

PhasorDynamics device entries accept signal inputs and outputs by port name.
For example, `pmech` is an output of `Tgov1` and an input of `Genrou`.

Controller entries are optional. PhasorDynamics derives their initial values
from the operating point and connected signals. The
[`Initialization` example](../../../examples/OptimalPowerFlow/Initialization/README.md)
can solve for these signals and include them in the state file.

A device limit does not block initialization. If the supplied operating
point exceeds a limit, the initial dynamic residual can be nonzero.

`in_service` is an optional Boolean operating setting for branches and
injection devices. It defaults to `true`. An out-of-service device
contributes no terminal current to its connected buses.

Use `ir`/`ii` for one terminal and `ir1`/`ii1`, `ir2`/`ii2` for multiple terminals. Numbers follow the model's terminal numbering. Currents are positive into each connected bus. Phasor currents use the system base. EMT uses the model's phase output names and units.

> At nonzero voltage, convert terminal power to initial current with `I = conj((P + jQ) / V)`.

```json
"2_1_genrou":{
    "in_service": false,
    "ir": 0.0,
    "ii": 0.0
},
"branch_1_2_1":{
    "tap": 1,
    "phase": 0
}
```

Each model's `<Model>InitialValues` enum lists the state entries it accepts. A model initializes from these values and its terminal voltage, derives anything missing, and checks its initialization equations.
