# WT3G1

WT3G1 is the generator and converter model of a doubly fed (type 3) wind
turbine: a current source behind a reactance, oriented by a phase-locked loop.

## Notes

- `eqcmd` above the terminal voltage gives reactive power into the bus.
- `Prated` is not a parameter here because no equation of the model uses it.
  Set it in WT3E1.

## Block Diagram

![WT3G1 converter block diagram](../../../../../docs/Figures/PhasorDynamics/WT3G1/diagram.png)

Figure 1: WT3G1 converter model. Figure courtesy of the
[PowerWorld WT3G1 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Machine%20Model%20WT3G1.htm).

## Model Parameters

Symbol                 | Units        | JSON     | Description                   | Typical Value | Note
-----------------------|--------------|----------|-------------------------------|---------------|-------------------------------------
$S^\mathrm{base}$      | [MVA]        | `mva`    | Component power base          | 100.0         |
$X''$                  | [p.u.]       | `Lpp`    | Generator effective reactance | 0.8           | Also $X_\mathrm{eq}$ in Fig. 1
$K_\mathrm{pll}$       | [rad/s/p.u.] | `Kpll`   | PLL first gain                | 30.0          |
$K_\mathrm{ipll}$      | [1/s]        | `Kipll`  | PLL integrator gain           | 0.0           | Acts on the output of the first gain
$P_\mathrm{ll}^{\max}$ | [p.u.]       | `Pllmax` | PLL frequency deviation limit | 0.1           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base} &> 0 \\
  K_\mathrm{pll}, K_\mathrm{ipll} &\ge 0 \\
  X'' &> 0 \\
  P_\mathrm{ll}^{\max} &> 0
\end{aligned}
```

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  T_\mathrm{cmd} &= 0.02
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`eqcmd`   | Input  | Known | Internal voltage command
`ipcmd`   | Input  | Known | Active-current command
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus

## Model Variables

### Internal Variables

#### Differential

Symbol           | Units  | Description          | Note
-----------------|--------|----------------------|-----------------------------------------------------
$E_q$            | [p.u.] | Internal voltage     | State 1 in Fig. 1
$I_p$            | [p.u.] | Active-current state | State 2 in Fig. 1; component base
$x_\mathrm{PLL}$ | [p.u.] | PLL integrator       | State 4 in Fig. 1
$\delta$         | [rad]  | PLL angle            | State 5 in Fig. 1; relative to the synchronous frame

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

Symbol             | Units  | Description                           | Note
-------------------|--------|---------------------------------------|---------------------------------
$V_r$              | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$              | [p.u.] | Terminal voltage, imaginary component | Bus input
$E_q^\mathrm{cmd}$ | [p.u.] | Internal voltage command              | Signal port `eqcmd`
$I_p^\mathrm{cmd}$ | [p.u.] | Active-current command                | Signal port `ipcmd`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp).

```math
\begin{aligned}
  \omega_\mathrm{base} &= 2\pi f_\mathrm{sys} \\
  V_Y &= V_i\cos\delta - V_r\sin\delta \\
  e_\mathrm{PLL} &= \dfrac{K_\mathrm{pll}}{\omega_\mathrm{base}}V_Y \\
  I_Y &= -\dfrac{E_q}{X''}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{E}_q + \dfrac{1}{T_\mathrm{cmd}}(E_q^\mathrm{cmd} - E_q) \\
  0 &= -\dot{I}_p + \dfrac{1}{T_\mathrm{cmd}}(k_\mathrm{base} I_p^\mathrm{cmd} - I_p) \\
  0 &= -\dot{x}_\mathrm{PLL} + \text{antiwindup}(x_\mathrm{PLL}, K_\mathrm{ipll} e_\mathrm{PLL};\, -P_\mathrm{ll}^{\max}, P_\mathrm{ll}^{\max}) \\
  0 &= -\dot{\delta} + \omega_\mathrm{base}\,\text{clamp}(e_\mathrm{PLL} + x_\mathrm{PLL};\, -P_\mathrm{ll}^{\max}, P_\mathrm{ll}^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} I_r + I_p\cos\delta - I_Y\sin\delta - \dfrac{V_i}{X''} \\
  0 &= -k_\mathrm{base} I_i + I_p\sin\delta + I_Y\cos\delta + \dfrac{V_r}{X''} \\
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

### Initial Values

Symbol             | Units  | JSON         | Description                                                    | Default
-------------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$              | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$              | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                   | -      | `in_service` | Initial service status                                         | `true`
$P^\mathrm{br}$    | [p.u.] | `pbranch`    | Active power into the bus                                      |
$Q^\mathrm{br}$    | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$E_q^\mathrm{cmd}$ | [p.u.] | `eqcmd`      | Internal voltage command                                       | 0.0
$I_p^\mathrm{cmd}$ | [p.u.] | `ipcmd`      | Active-current command                                         | 0.0

### Input Initialization

```math
\begin{aligned}
  V_r, V_i &\leftarrow \text{terminal bus voltage}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  I_p &\leftarrow k_\mathrm{base} I_p^\mathrm{cmd} \\
  E_q &\leftarrow E_q^\mathrm{cmd} \\
  \delta &\leftarrow \text{atan2}(V_i, V_r) \\
  x_\mathrm{PLL} &\leftarrow 0
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`eq`    | [p.u.] | Internal voltage                      | $E_q$
`delta` | [rad]  | PLL angle                             | $\delta$
