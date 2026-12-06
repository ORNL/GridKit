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

[GasLoad](GasLoad/README.md) can withdraw turbine fuel mass flow directly from
[GGOV1](../Governor/GGOV1/README.md) and return absolute bus pressure to the governor.
With the mechanical-power input, the withdrawal magnitude is

```math
q\,[\mathrm{kg/s}] = \dfrac{H\,[\mathrm{MMBtu/MWh}]}{160.712} P_\mathrm{m}\,[\mathrm{MW}]
```

For gas price $c_g$ and heat rate $H$ per MWh of electrical energy, the fuel cost per MWh is

$$
c_e=Hc_g
$$

At electrical output $P_e$, the accumulated fuel cost satisfies

$$
\boxed{
0=-\dot{C}_{fuel} + c_g H P_e 
}
$$
