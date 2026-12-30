# Synchronous Machine Models

## Conventions

![](../../../../docs/Figures/SM1.JPG)

Figure 1: Synchronous Machine. Figure courtesy of
[PowerWorld](https://www.powerworld.com/files/Synchronous-Machines.pdf)

For the d–q reference frame:
- The q-axis leads the d-axis
- The rotor angle is measured from the q-axis

## Types

- Classical Generator (See [GenClassical](GenClassical/README.md))
- Round Rotor (See [GENROU](GENROU/README.md))
- Salient Rotor/Pole (See [GENSAL](GENSAL/README.md))
- One-Axis (See [GENPWFluxDecay](GENPWFluxDecay/README.md))
- Two-Axis (See [GENPWTwoAxis](GENPWTwoAxis/README.md))
- Cross-Compound Unit, Saturated Inductances (See [GENCC](GENCC/README.md))
- Saturated Inductances, Field Current Compensation (See [GENQEC](GENQEC/README.md))
- Saturated Inductances, Current-Dependent Saturation Flux (See [GENQEJ](GENQEJ/README.md))
- Round Rotor, Exponential Saturation (See [GENROE](GENROE/README.md))
- Salient Rotor/Pole, Exponential Saturation (See [GENSAE](GENSAE/README.md))
- Saturated Inductances (See [GENTPF](GENTPF/README.md))
- Saturated Inductances, Current-Dependent Saturation (See [GENTPJ](GENTPJ/README.md))
- Salient Rotor/Pole, No Amortisseurs (See [GENTRA](GENTRA/README.md))
- GENPWS

## Per-Unit Basis

Terminal impedances use the machine base. With a common voltage base,

```math
Z^\mathrm{sys}=Z^\mathrm{mach}\dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
```

$S^\mathrm{sys}$ and $S^\mathrm{base}$ are the system and machine power
bases in megavolt-amperes.

## Saturation

GENROU and GENSAL use the smooth [quadratic ramp](../../../CommonMath.md#quadratic-ramp):

```math
k_\mathrm{sat}=S_Bq(\psi-S_A)
```

Here $\psi=\psi''$ for GENROU and $\psi=E'_q$ for GENSAL. Each model defines
its saturation fit.
