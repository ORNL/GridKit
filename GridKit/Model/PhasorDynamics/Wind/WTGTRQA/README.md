# WTGTRQA

WTGTRQA regulates generator torque and supplies the Type 3 active-power and
speed references.

## Block Diagram

[PowerWorld WTGTRQ_A](https://www.powerworld.com/WebHelp/Content/TransientModels_PDF/Generator/Others/Pref%20Controller%20WTGTRQ_A.pdf)

## Model Parameters

Symbol                                    | Units     | JSON                           | Description                           | Typical Value         | Note
------------------------------------------|-----------|--------------------------------|---------------------------------------|-----------------------|--------------------------------
$S^\mathrm{base}$                         | [MVA]     | `mva`                          | Turbine power base                    | Required              |
$s_T$                                     | [boolean] | `Tflag`                        | Torque-control error selector         | `false`               | `false` = speed, `true` = power
$K_\mathrm{pp}$                           | [p.u.]    | `Kpp`                          | Proportional gain                     | Required              |
$K_\mathrm{ip}$                           | [p.u./s]  | `Kip`                          | Integral gain                         | Required              |
$T_\mathrm{p}$                            | [s]       | `Tp`                           | Electrical-power filter time constant | 0.05                  |
$T_\mathrm{ref}$                          | [s]       | `Twref`                        | Speed-reference filter time constant  | 30.0                  |
$T_\mathrm{e}^{\min},T_\mathrm{e}^{\max}$ | [p.u.]    | `Temin`, `Temax`               | Torque limits                         | 0.0, 1.1              | Component base
$P_1,P_2,P_3,P_4$                         | [p.u.]    | `P1`, `P2`, `P3`, `P4`         | Electrical-power breakpoints          | 0.2, 0.4, 0.6, 0.8    | Component base
$W_1,W_2,W_3,W_4$                         | [p.u.]    | `Spd1`, `Spd2`, `Spd3`, `Spd4` | Speed at each breakpoint              | 0.58, 0.72, 0.86, 1.0 | Absolute speed

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base},T_\mathrm{p},T_\mathrm{ref},K_\mathrm{ip} &> 0 \\
  K_\mathrm{pp} &\ge 0 \\
  T_\mathrm{e}^{\min} &< T_\mathrm{e}^{\max} \\
  P_1 &< P_2 < P_3 < P_4 \\
  0 &< W_1 \le W_2 \le W_3 \le W_4
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
\end{aligned}
```

## Model Ports

Name       | Port   | Init  | Description
-----------|--------|-------|------------------------------------------
`pe`       | Input  | Known | Electrical power on system base
`speed`    | Input  | Known | Generator speed deviation
`pext`     | Input  | Known | Plant active-power command on system base
`dip`      | Input  | Known | Voltage-dip indication from REECE
`pref`     | Output | Known | Active-power reference on system base
`speedref` | Output | Known | Speed reference deviation

## Model Variables

### Internal Variables

#### Differential

Symbol                | Units  | Description               | Note
----------------------|--------|---------------------------|---------------
$\omega^\mathrm{ref}$ | [p.u.] | Speed reference deviation |
$P^\mathrm{meas}$     | [p.u.] | Filtered electrical power | Component base
$x_T^\mathrm{PI}$     | [p.u.] | Torque controller state   | Component base

#### Algebraic

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|---------------
$e_T$            | [p.u.] | Torque controller error   |
$T_\mathrm{e}$   | [p.u.] | Electrical torque command | Component base
$P^\mathrm{ref}$ | [p.u.] | Active-power reference    | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                | Note
-----------------|--------|----------------------------|---------------------------------
$P_\mathrm{e}$   | [p.u.] | Electrical power           | Signal port `pe` (system base)
$\omega$         | [p.u.] | Generator speed deviation  | Signal port `speed`
$P^\mathrm{ext}$ | [p.u.] | Plant active-power command | Signal port `pext` (system base)
$s_\mathrm{dip}$ | [-]    | Voltage-dip indication     | Signal port `dip`

## Model Equations

Functions: [`linseg`](../../../../CommonMath.md#linear-segment), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  W(P) &= W_1+\sum_{j=1}^{3}\text{linseg}(P;P_j,P_{j+1},W_{j+1}-W_j)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega}^\mathrm{ref}+\dfrac{W(P^\mathrm{meas})-1-\omega^\mathrm{ref}}{T_\mathrm{ref}} \\
  0 &= -\dot{P}^\mathrm{meas}+\dfrac{k_\mathrm{base}P_\mathrm{e}-P^\mathrm{meas}}{T_\mathrm{p}} \\
  0 &= -\dot{x}_T^\mathrm{PI}+(1-s_\mathrm{dip})\,
    \text{antiwindup}(x_T^\mathrm{PI},K_\mathrm{ip}e_T;T_\mathrm{e}^{\min},T_\mathrm{e}^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_T+(1-s_T)(\omega-\omega^\mathrm{ref})
       +s_T\dfrac{k_\mathrm{base}P^\mathrm{ext}-P^\mathrm{meas}}{1+\omega} \\
  0 &= -T_\mathrm{e}+\text{clamp}(K_\mathrm{pp}e_T+x_T^\mathrm{PI};T_\mathrm{e}^{\min},T_\mathrm{e}^{\max}) \\
  0 &= -k_\mathrm{base}P^\mathrm{ref}+(1+\omega)T_\mathrm{e}
\end{aligned}
```

### External Equations

None.

## Initialization

Require $s_\mathrm{dip}=0$ and $\omega>-1$. Check the supplied speed
reference and evaluate $e_T$ with the selected control mode.

```math
\begin{aligned}
  P^\mathrm{meas} &\leftarrow k_\mathrm{base}P_\mathrm{e} \\
  \omega^\mathrm{ref} &= W(P^\mathrm{meas})-1 \\
  T_\mathrm{e} &\leftarrow \dfrac{k_\mathrm{base}P^\mathrm{ref}}{1+\omega} \\
  x_T^\mathrm{PI} &\leftarrow \text{iclamp}(T_\mathrm{e};T_\mathrm{e}^{\min},T_\mathrm{e}^{\max})-K_\mathrm{pp}e_T
\end{aligned}
```

Reject an infeasible [inverse clamp](../../../../CommonMath.md#inverse-clamp)
or a nonzero integrator rate.

## Monitors

Monitor    | Units  | Description               | Note
-----------|--------|---------------------------|-----------------------------------
`pref`     | [p.u.] | Active-power reference    | $P^\mathrm{ref}$ (system base)
`speedref` | [p.u.] | Speed reference deviation | $\omega^\mathrm{ref}$
`te`       | [p.u.] | Electrical torque command | $T_\mathrm{e}$ (component base)
`pmeas`    | [p.u.] | Filtered electrical power | $P^\mathrm{meas}$ (component base)
