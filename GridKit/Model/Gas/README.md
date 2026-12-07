# Gas

The Gas family models isothermal flow in natural gas transmission networks.
Absolute pressures and mass flows are per unit on the system bases
$p^\mathrm{sys}$ and $q^\mathrm{sys}$, the case parameters `pressure_base` in Pa
and `mass_flow_base` in kg/s. Positive flow enters the junction.

## Models

- [Compressor](Compressor/README.md): Gas compressor holding a pressure ratio
- [Injection](Injection/README.md): Signed gas mass-flow injection
- [Junction](Junction/README.md): Gas junction with mass-flow balance
- [Pipe](Pipe/README.md): Isothermal gas pipe
- [Reservoir](Reservoir/README.md): Ideal gas reservoir holding constant pressure
