# SCMOV

SCMOV is a series capacitor with a metal-oxide varistor and a bypass switch.
The equivalent impedance of the conducting varistor follows the Goldsworthy
linearized model.

## Notes

- $I_r$ and $I_i$ are the current from bus 1 to bus 2. The published currents
  are positive into the buses.
- `X` is the capacitor reactance and is negative.
- A bypass by the energy limit is permanent. A bypass by a current limit ends
  when the current stays below `Iinsert` for `Tinsert`.
- An initial bypass is permanent.
- `Daccel` and `Operdly` have no effect, as in PowerWorld.
- An energy or current limit of 0 disables the bypass by that limit.

## Block Diagram

![SCMOV branch block diagram](../../../../../docs/Figures/PhasorDynamics/SCMOV/diagram.png)

Figure 1: SCMOV branch model. Figure courtesy of the
[PowerWorld SCMOV model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Line%20Relays%20SCMOV.htm).

## Model Parameters

Symbol             | Units  | JSON      | Description                                 | Typical Value | Note
-------------------|--------|-----------|---------------------------------------------|---------------|-----------------------------------------------------------
$R$                | [p.u.] | `R`       | Series resistance                           | 0.0           | System base
$X$                | [p.u.] | `X`       | Series reactance                            | -0.05         | System base; negative
$V_\mathrm{base}$  | [kV]   | `kv`      | Nominal bus voltage                         | 230.0         |
$I_\mathrm{rated}$ | [A]    | `Icrated` | Rated capacitor current                     | 1000.0        |
$k_\mathrm{pro}$   | [-]    | `Icappro` | Capacitor protective level current          | 1.0           | Multiple of `Icrated`
$k_\mathrm{th}$    | [-]    | `Ithresh` | Conduction threshold of the varistor        | 0.98          | Multiple of the protective level current; at least 0.94879
$D_\mathrm{accel}$ | [-]    | `Daccel`  | Acceleration factor                         | 0.1           | No effect
$E^{\max}$         | [MJ]   | `Enerlim` | Varistor energy limit                       | 135.7         |
$T_\mathrm{DE}$    | [s]    | `Enerdly` | Bypass delay of the energy limit            | 1.0           |
$k_M$              | [-]    | `Imovlim` | Varistor current limit                      | 2.0           | Multiple of `Icrated`
$T_\mathrm{DM}$    | [s]    | `Imovdly` | Bypass delay of the varistor current limit  | 1.0           |
$k_C$              | [-]    | `Icaplim` | Capacitor current limit                     | 1.1           | Multiple of `Icrated`
$T_\mathrm{DC}$    | [s]    | `Icapdly` | Bypass delay of the capacitor current limit | 0.8           |
$T_\mathrm{oper}$  | [s]    | `Operdly` | Operating delay                             | 0.0           | No effect
$k_\mathrm{ins}$   | [-]    | `Iinsert` | Reinsertion current                         | 0.3           | Multiple of `Icrated`
$T_\mathrm{ins}$   | [s]    | `Tinsert` | Reinsertion time                            | 2.0           |
$T_M$              | [s]    | `ImovTup` | Pickup time of the varistor current limit   | 0.1           |
$T_C$              | [s]    | `IcapTup` | Pickup time of the capacitor current limit  | 0.2           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{DE}, T_\mathrm{DM}, T_\mathrm{DC}, T_\mathrm{ins}, T_M, T_C\} \\
  k_\mathrm{th} &\leftarrow \max(k_\mathrm{th}, 0.94879) \\
  R &\ge 0 \\
  X &< 0 \\
  V_\mathrm{base}, I_\mathrm{rated}, k_\mathrm{pro} &> 0 \\
  E^{\max}, k_M, k_C &\ge 0 \\
  k_\mathrm{ins} &> 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

The limits of a disabled bypass are replaced by 1.

```math
\begin{aligned}
  m_E &= \begin{cases} 1 & E^{\max} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  m_M &= \begin{cases} 1 & k_M > 0 \\
  0 & \text{otherwise} \end{cases} \\
  m_C &= \begin{cases} 1 & k_C > 0 \\
  0 & \text{otherwise} \end{cases} \\
  E_\mathrm{p} &= m_E E^{\max} + 1 - m_E \\
  i_\mathrm{rated} &= \dfrac{\sqrt{3}\,V_\mathrm{base}}{10^3 S^\mathrm{sys}}I_\mathrm{rated} \\
  i_M &= (m_M k_M + 1 - m_M)i_\mathrm{rated} \\
  i_C &= (m_C k_C + 1 - m_C)i_\mathrm{rated} \\
  G_C &= \dfrac{R}{R^2 + X^2} \\
  B_C &= -\dfrac{X}{R^2 + X^2} \\
  R_\mathrm{byp} &= 10^{-7} \\
  X_\mathrm{byp} &= 10^{-5} \\
  T_V &= 10^{-3} \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|---------------------------------
`bus1` | Bus    | Known | Bus-1 terminal voltage; required
`bus2` | Bus    | Known | Bus-2 terminal voltage; required
`ir1`  | Output | Known | Real current into bus 1
`ii1`  | Output | Known | Imaginary current into bus 1
`ir2`  | Output | Known | Real current into bus 2
`ii2`  | Output | Known | Imaginary current into bus 2

## Model Variables

### Internal Variables

#### Differential

Symbol          | Units | Description                                      | Note
----------------|-------|--------------------------------------------------|-------------------------
$x_V$           | [-]   | Squared multiple of the protective level current | Lag of 1 ms
$E$             | [MJ]  | Varistor energy                                  | Not reset
$x_E$           | [-]   | Normalized timer of the energy limit             |
$s_E$           | [-]   | Permanent bypass command                         |
$x_M$           | [-]   | Normalized timer of the varistor current limit   |
$s_M$           | [-]   | Pickup of the varistor current limit             |
$x_\mathrm{DM}$ | [-]   | Normalized delay of the varistor current limit   |
$x_C$           | [-]   | Normalized timer of the capacitor current limit  |
$s_C$           | [-]   | Pickup of the capacitor current limit            |
$x_\mathrm{DC}$ | [-]   | Normalized delay of the capacitor current limit  |
$x_I$           | [-]   | Normalized timer of the reinsertion              |
$s$             | [-]   | Bypass state                                     | 0: inserted, 1: bypassed

#### Algebraic

Symbol | Units  | Description                                             | Note
-------|--------|---------------------------------------------------------|------------
$I_r$  | [p.u.] | Series current from bus 1 to bus 2, real component      | System base
$I_i$  | [p.u.] | Series current from bus 1 to bus 2, imaginary component | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol   | Units  | Description                                  | Note
---------|--------|----------------------------------------------|-----------------
$V_{r1}$ | [p.u.] | Terminal voltage, real component, bus 1      | Bus input `bus1`
$V_{i1}$ | [p.u.] | Terminal voltage, imaginary component, bus 1 | Bus input `bus1`
$V_{r2}$ | [p.u.] | Terminal voltage, real component, bus 2      | Bus input `bus2`
$V_{i2}$ | [p.u.] | Terminal voltage, imaginary component, bus 2 | Bus input `bus2`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`latch`](../../../../CommonMath.md#latch), [`sigmoid`](../../../../CommonMath.md#logistic-function).

The impedance $R_s + jX_s$ of the series element depends on the mode. The
multipliers $k_R$ and $k_X$ give the impedance with a conducting varistor.

```math
\begin{aligned}
  i &= \sqrt{\text{clamp}(x_V;\, 0.94879^2, 17.5684^2)} \\
  k_R &= 0.0745 + 0.49e^{-0.243i} - 35e^{-5i} - 0.6e^{-1.4i} \\
  k_X &= 0.101 - 0.005749i + 2.088e^{-0.8566i} \\
  p_V &= \sigma\left(\dfrac{x_V}{k_\mathrm{th}^2} - 1\right) \\
  R_s &= (1 - s)\left[(1 - p_V)R - p_V k_R X\right] + s R_\mathrm{byp} \\
  X_s &= (1 - s)\left[(1 - p_V)X + p_V k_X X\right] + s X_\mathrm{byp} \\
  I_m^2 &= I_r^2 + I_i^2 \\
  I_{Cr} &= (1 - s)\left[G_C(V_{r1} - V_{r2}) - B_C(V_{i1} - V_{i2})\right] \\
  I_{Ci} &= (1 - s)\left[B_C(V_{r1} - V_{r2}) + G_C(V_{i1} - V_{i2})\right] \\
  I_{Mr} &= (1 - s)I_r - I_{Cr} \\
  I_{Mi} &= (1 - s)I_i - I_{Ci} \\
  P_M &= (V_{r1} - V_{r2})I_{Mr} + (V_{i1} - V_{i2})I_{Mi} \\
  b_B &= \text{above}(s;\, 0.9) \\
  p_E &= m_E(1 - b_B)\,\sigma\left(\dfrac{E}{E_\mathrm{p}} - 1\right) \\
  p_M &= m_M(1 - b_B)\,\sigma\left(\dfrac{1}{i_M^2}(I_{Mr}^2 + I_{Mi}^2) - 1\right) \\
  p_C &= m_C(1 - b_B)\,\sigma\left(\dfrac{1}{i_C^2}(I_{Cr}^2 + I_{Ci}^2) - 1\right) \\
  p_I &= (1 - s_E)\,\text{above}(s;\, 0.1)\,\sigma\left(1 - \dfrac{I_m^2}{k_\mathrm{ins}^2 i_\mathrm{rated}^2}\right) \\
  f_E &= \dfrac{p_E}{T_\mathrm{DE}} - \dfrac{1}{T_r}(1 - p_E)x_E \\
  f_M &= \dfrac{p_M}{T_M} - \dfrac{1}{T_r}(1 - p_M)x_M \\
  f_\mathrm{DM} &= \dfrac{s_M}{T_\mathrm{DM}} - \dfrac{1}{T_r}(1 - s_M)x_\mathrm{DM} \\
  f_C &= \dfrac{p_C}{T_C} - \dfrac{1}{T_r}(1 - p_C)x_C \\
  f_\mathrm{DC} &= \dfrac{s_C}{T_\mathrm{DC}} - \dfrac{1}{T_r}(1 - s_C)x_\mathrm{DC} \\
  f_I &= \dfrac{p_I}{T_\mathrm{ins}} - \dfrac{1}{T_r}(1 - p_I)x_I \\
  a &= 1 - \left[1 - \sigma(x_E - 1)\right]\left[1 - \sigma(x_\mathrm{DM} - 1)\right]\left[1 - \sigma(x_\mathrm{DC} - 1)\right]
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_V + \dfrac{1}{T_V}\left(\dfrac{I_m^2}{k_\mathrm{pro}^2 i_\mathrm{rated}^2} - x_V\right) \\
  0 &= -\dot{E} + S^\mathrm{sys}P_M \\
  0 &= -\dot{x}_E + \text{antiwindup}(x_E, f_E;\, 0, 1) \\
  0 &= -\dot{s}_E + \dfrac{1}{T_s}\text{latch}(s_E, \sigma(x_E - 1), 0) \\
  0 &= -\dot{x}_M + \text{antiwindup}(x_M, f_M;\, 0, 1) \\
  0 &= -\dot{s}_M + \dfrac{1}{T_s}\text{latch}(s_M, \sigma(x_M - 1), b_B) \\
  0 &= -\dot{x}_\mathrm{DM} + \text{antiwindup}(x_\mathrm{DM}, f_\mathrm{DM};\, 0, 1) \\
  0 &= -\dot{x}_C + \text{antiwindup}(x_C, f_C;\, 0, 1) \\
  0 &= -\dot{s}_C + \dfrac{1}{T_s}\text{latch}(s_C, \sigma(x_C - 1), b_B) \\
  0 &= -\dot{x}_\mathrm{DC} + \text{antiwindup}(x_\mathrm{DC}, f_\mathrm{DC};\, 0, 1) \\
  0 &= -\dot{x}_I + \text{antiwindup}(x_I, f_I;\, 0, 1) \\
  0 &= -\dot{s} + \dfrac{1}{T_s}\text{latch}(s, a, \sigma(x_I - 1))
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -R_s I_r + X_s I_i + V_{r1} - V_{r2} \\
  0 &= -R_s I_i - X_s I_r + V_{i1} - V_{i2}
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  I_{r1} &= -I_r \\
  I_{i1} &= -I_i \\
  I_{r2} &= I_r \\
  I_{i2} &= I_i \\
  \Delta I_{r1}^\mathrm{bus} &+= I_{r1} \\
  \Delta I_{i1}^\mathrm{bus} &+= I_{i1} \\
  \Delta I_{r2}^\mathrm{bus} &+= I_{r2} \\
  \Delta I_{i2}^\mathrm{bus} &+= I_{i2}
\end{aligned}
```

## Initialization

### Initial Values

Symbol   | Units  | JSON         | Description                                         | Default
---------|--------|--------------|-----------------------------------------------------|--------
$I_{r1}$ | [p.u.] | `ir1`        | Initial real current into bus 1 on system base      |
$I_{i1}$ | [p.u.] | `ii1`        | Initial imaginary current into bus 1 on system base |
$I_{r2}$ | [p.u.] | `ir2`        | Initial real current into bus 2 on system base      |
$I_{i2}$ | [p.u.] | `ii2`        | Initial imaginary current into bus 2 on system base |
         | -      | `in_service` | Initial service status                              | `true`
$E$      | [MJ]   | `energy`     | Varistor energy                                     |
$s$      | [-]    | `bypass`     | Bypass state, 0 or 1                                |

### Input Initialization

```math
\begin{aligned}
  V_{r1}, V_{i1} &\leftarrow \text{voltage of bus 1} \\
  V_{r2}, V_{i2} &\leftarrow \text{voltage of bus 2}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  I_r &\leftarrow I_{r2} \\
  I_i &\leftarrow I_{i2} \\
  x_V &\leftarrow \dfrac{I_r^2 + I_i^2}{k_\mathrm{pro}^2 i_\mathrm{rated}^2} \\
  s_E &\leftarrow s \\
  x_E, x_M, x_\mathrm{DM}, x_C, x_\mathrm{DC}, x_I &\leftarrow 0 \\
  s_M, s_C &\leftarrow 0
\end{aligned}
```

### Initialization Validation

```math
\begin{aligned}
  s &\in \{0, 1\} \\
  I_{r1} &= -I_{r2} \\
  I_{i1} &= -I_{i2} \\
  x_V &< k_\mathrm{th}^2 \quad \text{if } s = 0
\end{aligned}
```

## Monitors

Monitor  | Units  | Description                           | Note
---------|--------|---------------------------------------|-----------------------------
`ir1`    | [p.u.] | Real current into bus 1               | $I_{r1}$
`ii1`    | [p.u.] | Imaginary current into bus 1          | $I_{i1}$
`ir2`    | [p.u.] | Real current into bus 2               | $I_{r2}$
`ii2`    | [p.u.] | Imaginary current into bus 2          | $I_{i2}$
`itot`   | [p.u.] | Series current magnitude              | $\sqrt{I_r^2 + I_i^2}$
`icap`   | [p.u.] | Capacitor current magnitude           | $\sqrt{I_{Cr}^2 + I_{Ci}^2}$
`imov`   | [p.u.] | Varistor current magnitude            | $\sqrt{I_{Mr}^2 + I_{Mi}^2}$
`energy` | [MJ]   | Varistor energy                       | $E$
`r`      | [p.u.] | Series resistance of the present mode | $R_s$
`x`      | [p.u.] | Series reactance of the present mode  | $X_s$
`bypass` | [-]    | Bypass state                          | $s$
