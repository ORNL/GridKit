# State Input Format

A `*.state.json` file specifies one operating point for a `*.case.json` model.
A case can have multiple operating points. In PhasorDynamics, apply an
operating point to the assembled system before allocation. Applying another
one replaces the previous values, including those in subsystems.

```cpp
SystemModel<double, std::size_t> system(parseSystemModelData("grid.case.json"));
system.applyState(parseState("grid.state.json"));
system.allocate();
system.initialize();
```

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

PhasorDynamics requires a voltage for every bus. An omitted device uses
its model defaults. Only branches support starting out of service.
