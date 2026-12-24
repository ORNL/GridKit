# State Input Format

A `*.state.json` file specifies one operating point for a `*.case.json` model.
A case can have multiple operating points.

```json
{
    "header": {
        "format_version": 0.2,
        "format_revision": 0
    },
    "buses": {
        "1": {"Vr": 1.0, "Vi": 0.0}
    },
    "devices": {
        "LD1": {"ir": -0.5, "ii": 0.0, "in_service": true}
    }
}
```

## Bus

Key each bus by its `number` and give all voltage components.

Domain                    | Voltage components
--------------------------|-------------------
PowerFlow, PhasorDynamics | `Vr`, `Vi`
EMT                       | `va`, `vb`, `vc`

## Devices

Key each device by its `id`. Each model's **Initial Values** table defines
its state fields.

- Terminal currents are positive into the connected bus.
- Number terminal currents on multi-terminal devices (`ir1`, `ii1`, `ir2`, `ii2`).
- Phasor currents and powers use the system base.
- Use port names for signals. Connected ports have equal values.
- Out-of-service devices have zero terminal current.

A complete state specifies every field, even for unconnected ports and
values that match the default. A blank **Default** means the operating
point determines the value.

Each device initializes from its own state and bus voltages. The system
reports the largest absolute residual for each device or bus above
`1e-6` at zero derivatives. Out-of-service injectors keep their allocated
rows, with zero current and their internal variables fixed at zero.
