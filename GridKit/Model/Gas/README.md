# Gas

The Gas family models isothermal flow in natural gas transmission networks.
Absolute pressures and mass flows are per unit on the system bases
$p^\mathrm{sys}$ and $m^\mathrm{sys}$, the case parameters `pressure_base` in Pa
and `mass_flow_base` in kg/s.

In a case file, `node`, `node1` and `node2` reference a reservoir, junction,
trading hub or compressor discharge by `id`. The state file sets each
node's pressure `p` or the compressor ratio `alpha`. In a coupled case,
gas and electrical devices share the same signals.

The diagrams use PT for pressure transmitter, FT for flow transmitter, and PC for pressure controller.

## Pressure Nodes

Terminals at a node share its pressure $p$. Terminal $i$ contributes a
mass flow $\Delta m_i$, positive into the node, and a storage coefficient
$C_i(p)$ in seconds.

At a pipe end, between two pipes, at a tee or at a trading hub, GridKit
uses the continuous-time form of the mass balance in
Gyrya and Zlotnik, [Eq. (30)](https://arxiv.org/pdf/1803.00418#page=10) and
[§4.3](https://arxiv.org/pdf/1803.00418#page=13).

```math
0 = -C(p)\,\dot p + \sum_i \Delta m_i,
\qquad C(p) = \sum_i C_i(p), \qquad C(0)>0.
```

A reservoir holds $p$ constant. A compressor sets its discharge pressure
to a fixed multiple of its suction pressure.

## Models

- [Compressor](Compressor/README.md): Gas compressor holding a pressure ratio
- [Injection](Injection/README.md): Signed gas mass-flow injection
- [Junction](Junction/README.md): Three-way tee operating as a splitter or mixer
- [Pipe](Pipe/README.md): Isothermal gas pipe
- [Reservoir](Reservoir/README.md): Ideal gas reservoir holding constant pressure
- [TradingHub](TradingHub/README.md): Gas exchange between pipelines, suppliers and consumers
