# Gas Network Models

Gas network models represent isothermal pipeline flow. Pressure plays the role
of bus voltage, and mass flow plays the role of current.

## Conventions

- Quantities are in SI units. Pressures in case files, state files, and monitors are in Pa.
- The solver advances pressure deviations from the initial operating point in MPa.
  A scalar `abs_tol` gives a pressure floor of `1e6 * abs_tol` Pa.
  With model-supplied tolerances, the pressure floor is 0.001 Pa.
- Mass flow entering a bus is positive.

## Types

- [GasBranch](GasBranch/README.md): Pipe
- [GasBus](GasBus/README.md): Junction mass balance
- [GasBusInfinite](GasBusInfinite/README.md): Fixed-pressure supply
- [GasCompressor](GasCompressor/README.md): Ratio-controlled compressor
- [GasLoad](GasLoad/README.md): Turbine fuel withdrawal

## Gas Laws

A [GasBranch](GasBranch/README.md) takes a gas law as $a$, $b_1$, and $b_2$.
[GasTranSim](https://github.com/kaarthiksundar/GasTranSim.jl) derives them from
the gas temperature $T$ [K] and specific gravity $G$ [-]:

```math
\begin{aligned}
  a &= \sqrt{\dfrac{R_u T}{M_\mathrm{air} G}} \\
  c &= \dfrac{344400 \cdot 10^{1.785G}}{6894.75729\,(1.8T)^{3.825}}
\end{aligned}
```

with $R_u = 8.314$ J/(mol K), $M_\mathrm{air} = 0.02896$ kg/mol, and
$p_\mathrm{atm} = 101350$ Pa.

Gas law     | $b_1$                   | $b_2$ [1/Pa]
------------|-------------------------|--------------
Ideal       | 1                       | 0
Simple CNGA | 1.00300865              | 2.96848838e-8
Full CNGA   | $1 + c\,p_\mathrm{atm}$ | $c$

## Interface with Electrical Generation

Let $q$ be the gas flow (sometimes $\dot{m}$), which is analogous to a current injection into a node. Then let $P_e$ be the electrical load a gas turbine generator. And let $h_L\approx 47.1 \text{[MJ/kg]}$ be the specific lower heating value 

$$
\begin{aligned}
  \dot{Q}_{fuel} &= q \cdot h_L\quad \text{[MJ/s]} \\ 
  \dot{Q}_{fuel} &= P_e \cdot H \quad \text{[MMBtu/h]}
\end{aligned}
$$

This gives the relation between electrical power and gas flow (be careful with units)

$$
\boxed{
\begin{aligned}
  P_e &= \dfrac{h_L}{H} \, q \\
  P_e\,[\mathrm{MW}] &= \dfrac{160.712}{H\,[\mathrm{MMBtu/MWh}]}\,q\,[\mathrm{kg/s}]
\end{aligned}
}
$$

Where $H$ is the heat-rate, and varies by generator.

Similarly we may relate the cost of gas to the cost of electricity by the heatrate

$$
c_e=Hc_g
$$

And so the cost of the fuel as a differential equation can be tracked by

$$
\boxed{
0=-\dot{C}_{fuel} + c_g H P_e 
}
$$
