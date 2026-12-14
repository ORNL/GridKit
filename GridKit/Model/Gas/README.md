# Gas

The Gas family models isothermal flow in natural gas transmission networks.
Absolute pressures and mass flows are per unit on the system bases
$p^\mathrm{sys}$ and $m^\mathrm{sys}$, the case parameters `pressure_base` in Pa
and `mass_flow_base` in kg/s.

Terminals connected to a gas node share its pressure $p$. Each terminal
contributes a signed mass flow $\Delta m$, positive into the node.
Junction, trading hub and reservoir pressures are differential variables.
Compressor discharge pressure is algebraic.

The diagrams use PT for pressure transmitter, FT for flow transmitter, and PC for pressure controller.

## Models

- [Compressor](Compressor/README.md): Gas compressor holding a pressure ratio
- [Injection](Injection/README.md): Signed gas mass-flow injection
- [Junction](Junction/README.md): Three-way tee operating as a splitter or mixer
- [Pipe](Pipe/README.md): Isothermal gas pipe
- [Reservoir](Reservoir/README.md): Ideal gas reservoir holding constant pressure
- [TradingHub](TradingHub/README.md): Gas exchange between pipelines, suppliers and consumers
