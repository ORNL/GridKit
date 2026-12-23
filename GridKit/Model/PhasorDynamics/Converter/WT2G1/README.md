# WT2G1

WT2G1 is the generator model of a type 2 wind turbine, a wound-rotor induction
generator with rotor flux dynamics, saturation, and an external rotor
resistance.

## Notes

- Source: [PowerWorld WT2G1 model
  reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20WT2G1.htm).
- The mechanical equation belongs to the drive-train model WT12T1, which
  supplies `speed` from its `speedg` output.
- The external rotor resistance `rext` is supplied by WT2E1.
- The power-slip curve only sets the initial slip and external resistance.
  WT2E1 needs the same curve.
- Slip is the generator speed deviation, positive when generating.
- The shunt susceptance $B_\mathrm{sh}$ supplies the difference between the
  initial and machine reactive power.
- `R_Rot_Max` bounds only the initial rotor resistance; WT2E1 limits
  $R_\mathrm{ext}$ afterwards.

## Model Parameters

Symbol              | Units  | JSON          | Description                                           | Typical Value | Note
--------------------|--------|---------------|-------------------------------------------------------|---------------|---------------
$S^\mathrm{base}$   | [MVA]  | `mva`         | Component power base                                  | 100.0         |
$X_\mathrm{a}$      | [p.u.] | `Xa`          | Stator leakage reactance                              | 0.1           |
$X_\mathrm{m}$      | [p.u.] | `Xm`          | Magnetizing reactance                                 | 3.8           |
$X_1$               | [p.u.] | `X1`          | Rotor leakage reactance                               | 0.08          |
$R_\mathrm{mach}$   | [p.u.] | `R_Rot_Mach`  | Rotor resistance                                      | 0.01          |
$R^{\max}$          | [p.u.] | `R_Rot_Max`   | Sum of rotor resistance and total external resistance | 0.11          |
$E_1$               | [p.u.] | `E1`          | First saturation voltage                              | 1.0           |
$S_E(E_1)$          | [p.u.] | `SE1`         | Saturation factor at the first voltage                | 0.03          |
$E_2$               | [p.u.] | `E2`          | Second saturation voltage                             | 1.2           |
$S_E(E_2)$          | [p.u.] | `SE2`         | Saturation factor at the second voltage               | 0.18          |
$P_{\mathrm{ref}1}$ | [p.u.] | `Power_Ref_1` | Power at curve point 1                                | 0.0           | Component base
$P_{\mathrm{ref}2}$ | [p.u.] | `Power_Ref_2` | Power at curve point 2                                | 0.25          | Component base
$P_{\mathrm{ref}3}$ | [p.u.] | `Power_Ref_3` | Power at curve point 3                                | 0.5           | Component base
$P_{\mathrm{ref}4}$ | [p.u.] | `Power_Ref_4` | Power at curve point 4                                | 0.75          | Component base
$P_{\mathrm{ref}5}$ | [p.u.] | `Power_Ref_5` | Power at curve point 5                                | 1.0           | Component base
$s_1$               | [p.u.] | `Slip_1`      | Slip at curve point 1                                 | 0.0           |
$s_2$               | [p.u.] | `Slip_2`      | Slip at curve point 2                                 | 0.005         |
$s_3$               | [p.u.] | `Slip_3`      | Slip at curve point 3                                 | 0.012         |
$s_4$               | [p.u.] | `Slip_4`      | Slip at curve point 4                                 | 0.025         |
$s_5$               | [p.u.] | `Slip_5`      | Slip at curve point 5                                 | 0.045         |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  S_E(E_1), S_E(E_2) &\ge 0 \\
  X_\mathrm{a}, X_\mathrm{m}, X_1 &> 0 \\
  0 < R_\mathrm{mach} &\le R^{\max} \\
  P_{\mathrm{ref}1} \le P_{\mathrm{ref}2} \le P_{\mathrm{ref}3} &\le P_{\mathrm{ref}4} \le P_{\mathrm{ref}5} \\
  s_1 < s_2 < s_3 &< s_4 < s_5
\end{aligned}
```

The saturation points are disabled with $S_E(E_1) = S_E(E_2) = 0$ or satisfy

```math
\begin{aligned}
  E_1, E_2 &> 0 \\
  S_E(E_1), S_E(E_2) &\ge 0 \\
  (E_2 - E_1)(S_E(E_2) - S_E(E_1)) &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  X_\mathrm{r} &= X_1 + X_\mathrm{m} \\
  X' &= X_\mathrm{a} + \dfrac{X_1 X_\mathrm{m}}{X_\mathrm{r}} \\
  \Delta X &= \dfrac{X_\mathrm{m}^2}{X_\mathrm{r}} \\
  C &= \sqrt{\dfrac{E_2 S_E(E_2)}{E_1 S_E(E_1)}} \\
  S_A &= \dfrac{C E_1 - E_2}{C - 1} \\
  S_B &= \dfrac{E_1 S_E(E_1)}{(E_1 - S_A)^2}
\end{aligned}
```

A zero saturation value at one point places $S_A$ at that point.

## Model Ports

Name      | Port   | Init    | Description
----------|--------|---------|--------------------------------------
`bus`     | Bus    | Known   | Terminal bus voltage
`speed`   | Input  | Unknown | Generator speed deviation
`rext`    | Input  | Unknown | External rotor resistance
`ir`      | Output | Known   | Terminal current, real component
`ii`      | Output | Known   | Terminal current, imaginary component
`pbranch` | Output | Known   | Active power into the bus
`qbranch` | Output | Known   | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol | Units  | Description                            | Note
-------|--------|----------------------------------------|-----
$E'_r$ | [p.u.] | Transient voltage, real component      |
$E'_i$ | [p.u.] | Transient voltage, imaginary component |

#### Algebraic

Symbol          | Units  | Description                           | Note
----------------|--------|---------------------------------------|-----------------------------------------
$I_r$           | [p.u.] | Terminal current, real component      | System base; published through `ir`
$I_i$           | [p.u.] | Terminal current, imaginary component | System base; published through `ii`
$P^\mathrm{br}$ | [p.u.] | Active power into the bus             | System base; published through `pbranch`
$Q^\mathrm{br}$ | [p.u.] | Reactive power into the bus           | System base; published through `qbranch`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                           | Note
-----------------|--------|---------------------------------------|-----------------------------------
$V_r$            | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$            | [p.u.] | Terminal voltage, imaginary component | Bus input
$\omega$         | [p.u.] | Generator speed deviation             | Signal port `speed`
$R_\mathrm{ext}$ | [p.u.] | External rotor resistance             | Signal port `rext`; component base

## Model Equations

Functions: [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  \omega_0 &= 2\pi f_\mathrm{base} \\
  I_{\mathrm{g},r} &= \dfrac{1}{X'}(E'_i - V_i) \\
  I_{\mathrm{g},i} &= \dfrac{1}{X'}(V_r - E'_r) \\
  E' &= \sqrt{(E'_r)^2 + (E'_i)^2} \\
  k_\mathrm{sat} &= 1 + \dfrac{S_B}{E'}\,\text{qramp}(E' - S_A) \\
  \rho &= \dfrac{1}{X_\mathrm{r}}(R_\mathrm{mach} + R_\mathrm{ext})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}'_r - \omega_0\rho(k_\mathrm{sat}E'_r - \Delta X I_{\mathrm{g},i}) - \omega_0\omega E'_i \\
  0 &= -\dot{E}'_i - \omega_0\rho(k_\mathrm{sat}E'_i + \Delta X I_{\mathrm{g},r}) + \omega_0\omega E'_r
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} I_r + I_{\mathrm{g},r} + B_\mathrm{sh}V_i \\
  0 &= -k_\mathrm{base} I_i + I_{\mathrm{g},i} - B_\mathrm{sh}V_r \\
  0 &= -P^\mathrm{br} + V_r I_r + V_i I_i \\
  0 &= -Q^\mathrm{br} + V_i I_r - V_r I_i
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  \Delta I_r^\mathrm{bus} &+= I_r \\
  \Delta I_i^\mathrm{bus} &+= I_i
\end{aligned}
```

## Initialization

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage} \\
  I_r, I_i &\leftarrow \text{terminal current of the state file}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P^\mathrm{br} &\leftarrow V_r I_r + V_i I_i \\
  Q^\mathrm{br} &\leftarrow V_i I_r - V_r I_i \\
  P &\leftarrow k_\mathrm{base}P^\mathrm{br} \\
  \kappa &\leftarrow \dfrac{X'}{\Delta X} \\
  E' &\leftarrow \text{largest root of } \left[(1 + \kappa k_\mathrm{sat})E'\right]^2 + \left(\dfrac{X'P}{E'}\right)^2 = E_C^2 \\
  a &\leftarrow \dfrac{\Delta X P}{(E')^2} \\
  E'_r &\leftarrow \text{Re}\,\dfrac{V_r + \mathrm{j}V_i}{1 + \kappa k_\mathrm{sat} - \mathrm{j}\kappa a} \\
  E'_i &\leftarrow \text{Im}\,\dfrac{V_r + \mathrm{j}V_i}{1 + \kappa k_\mathrm{sat} - \mathrm{j}\kappa a} \\
  B_\mathrm{sh} &\leftarrow \dfrac{1}{E_C^2}\left[k_\mathrm{base}Q^\mathrm{br} - (V_i I_{\mathrm{g},r} - V_r I_{\mathrm{g},i})\right] \\
  s &\leftarrow \text{root of } P = P_{\mathrm{ref}1} + \sum_{k=1}^{4}\text{linseg}\left(\dfrac{s - s_k}{s_{k+1} - s_k};\, 0, 1, P_{\mathrm{ref}\,k+1} - P_{\mathrm{ref}\,k}\right) \\
  R_\mathrm{rot} &\leftarrow \dfrac{s X_\mathrm{r}}{a}
\end{aligned}
```

The ratio of rotor resistance to slip follows from the terminal power; the
curve then sets the slip.

Initialization rejects $P \le 0$, $P$ at or above the pull-out power or outside
the power-slip curve, and $R_\mathrm{rot}$ outside $[R_\mathrm{mach},
R^{\max}]$.

### Output Initialization

```math
\begin{aligned}
  \omega &\leftarrow s \\
  R_\mathrm{ext} &\leftarrow R_\mathrm{rot} - R_\mathrm{mach}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
