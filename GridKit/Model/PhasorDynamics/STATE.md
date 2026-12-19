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

For PhasorDynamics, supply terminal currents and all signal inputs and outputs, including unconnected ports. Both ends of each connected signal must agree. Power and current signals use the system base.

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

Each model's `<Model>InitialValues` enum lists its fields. The settings `in_service`, `tap`, and `phase` are optional.

`in_service` is an optional Boolean operating setting for branches and
injection devices. It defaults to `true`. An out-of-service device
contributes no terminal current to its connected buses.

Use `ir`/`ii` for one terminal and `ir1`/`ii1`, `ir2`/`ii2` for multiple terminals. Numbers follow the model's terminal numbering. Currents are positive into each connected bus. Phasor currents use the system base. EMT uses the model's phase output names and units.

> At nonzero voltage, convert terminal power to initial current with `I = conj((P + jQ) / V)`.

```json
"DV1": {
    "ir": 1.0,
    "ii": 0.05012562893380035,
    "speed": 0.0,
    "pmech": 1.0,
    "efd": 1.9140319990757353
},
"BR1": {
    "ir1": -1.0,
    "ii1": -0.05012562893380035,
    "ir2": 1.0,
    "ii2": 0.05012562893380035,
    "tap": 1.0,
    "phase": 0.0
}
```

Each device solves its internal equations at zero derivatives using its own boundary values and the initial bus voltages. Initialization rejects inconsistent operating points and leaves configured limits unchanged. During simulation, connected inputs follow their sources and unconnected inputs retain their supplied values.
