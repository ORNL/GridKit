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

Device fields with a **Default** can be omitted. The resulting operating
point must satisfy the model equations with zero derivatives.

PhasorDynamics initializes the buses first. Devices read terminal voltages
from their buses and use their own initial values for signals. Connected
inputs follow their sources during simulation. Unconnected control inputs
retain their supplied values.

Supply `gate` for HYGOV, `xpiq` and `xpiv` for REECB, and `xqpi` and `xppi`
for REPCA in the model's internal units. These values select the operating
point at limits and on flat portions of a characteristic.
