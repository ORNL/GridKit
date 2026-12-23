# TURCZT

TURCZT is a turbine-governor model with a proportional-integral power
controller, a frequency correction, a speed droop, a rate- and position-limited
valve, and a selectable steam or hydro turbine.

## Notes

- The frequency correction acts on the deviation of `freq` from 1.0 p.u.
- `TI` of zero disables the integral path.

## Block Diagram

![TURCZT governor block diagram](../../../../../docs/Figures/PhasorDynamics/TURCZT/diagram.png)

Figure 1: TURCZT governor model. Figure courtesy of the
[PowerWorld TURCZT model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Governor%20TURCZT.htm).

## Model Parameters

Symbol            | Units     | JSON     | Description                               | Typical Value | Note
------------------|-----------|----------|-------------------------------------------|---------------|--------------------------------
$T^\mathrm{rate}$ | [MW]      | `Trate`  | Turbine-rating power base                 | 100.0         | Required
$s_\mathrm{st}$   | [boolean] | `SWITCH` | Turbine type                              | `true`        | `true` = steam, `false` = hydro
$f_\mathrm{dead}$ | [p.u.]    | `fDEAD`  | Frequency deadband half-width             | 0.0           |
$f^{\min}$        | [p.u.]    | `fMin`   | Minimum frequency deviation               | -0.05         |
$f^{\max}$        | [p.u.]    | `fMax`   | Maximum frequency deviation               | 0.05          |
$K_\mathrm{kor}$  | [p.u.]    | `KKOR`   | Frequency correction gain                 | 0.0           |
$K_M$             | [p.u.]    | `KM`     | Power measurement gain                    | 1.0           |
$K_P$             | [p.u.]    | `KP`     | Power controller proportional gain        | 0.5           |
$S_\mathrm{dead}$ | [p.u.]    | `SDEAD`  | Speed deadband half-width                 | 0.0           |
$K_\mathrm{stat}$ | [p.u.]    | `KSTAT`  | Speed droop gain                          | 20.0          |
$K_\mathrm{HP}$   | [p.u.]    | `KHP`    | High-pressure power fraction              | 0.3           |
$T_C$             | [s]       | `TC`     | Power transducer time constant            | 0.1           |
$T_I$             | [s]       | `TI`     | Power controller integral time constant   | 10.0          |
$T_\mathrm{EHP}$  | [s]       | `TEHP`   | Electro-hydraulic converter time constant | 0.1           |
$T_V$             | [s]       | `TV`     | Valve servo time constant                 | 0.2           |
$T_\mathrm{HP}$   | [s]       | `THP`    | High-pressure turbine time constant       | 0.3           |
$T_R$             | [s]       | `TR`     | Reheater time constant                    | 8.0           |
$T_W$             | [s]       | `TW`     | Water inertia time constant               | 1.0           |
$N_T^{\max}$      | [p.u.]    | `NTmax`  | Maximum power controller integral         | 1.0           |
$N_T^{\min}$      | [p.u.]    | `NTmin`  | Minimum power controller integral         | 0.0           |
$G^{\max}$        | [p.u.]    | `Gmax`   | Maximum valve opening                     | 1.0           |
$G^{\min}$        | [p.u.]    | `Gmin`   | Minimum valve opening                     | 0.0           |
$V^{\min}$        | [p.u./s]  | `Vmin`   | Minimum valve velocity                    | -0.3          |
$V^{\max}$        | [p.u./s]  | `Vmax`   | Maximum valve velocity                    | 0.3           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_C, T_\mathrm{EHP}, T_V, T_\mathrm{HP}, T_R, T_W\} \\
  T^\mathrm{rate} &> 0 \\
  f_\mathrm{dead}, K_\mathrm{kor}, K_P, S_\mathrm{dead}, K_\mathrm{stat}, T_I &\ge 0 \\
  s_\mathrm{st} &\in \{0, 1\} \\
  f^{\min} &< f^{\max} \\
  K_M &> 0 \\
  K_P + T_I &> 0 \\
  N_T^{\min} &< N_T^{\max} \\
  G^{\min} &< G^{\max} \\
  V^{\min} &< 0 < V^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{T^\mathrm{rate}} \\
  K_I &= \begin{cases} \dfrac{1}{T_I} & T_I > 0 \\
  0 & T_I = 0 \end{cases}
\end{aligned}
```

## Model Ports

Name    | Port   | Init    | Description
--------|--------|---------|-----------------------------------
`speed` | Input  | Known   | Machine speed deviation
`freq`  | Input  | Known   | Bus frequency, absolute per unit
`pelec` | Input  | Known   | Machine electrical power; required
`pref`  | Input  | Unknown | Active-power reference
`paux`  | Input  | Known   | Auxiliary power input
`pmech` | Output | Known   | Mechanical power output; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units  | Description                        | Note
------------------|--------|------------------------------------|----------------------------------
$P^\mathrm{meas}$ | [p.u.] | Filtered electrical power          | State 1 in Fig. 1; component base
$N_T$             | [p.u.] | Power controller integral          | State 2 in Fig. 1
$x_\mathrm{EHP}$  | [p.u.] | Electro-hydraulic converter output | State 3 in Fig. 1
$G$               | [p.u.] | Valve opening                      | State 4 in Fig. 1
$x_\mathrm{HP}$   | [p.u.] | High-pressure turbine power        | State 5 in Fig. 1
$x_W$             | [p.u.] | Water column state                 | State 6 in Fig. 1
$x_R$             | [p.u.] | Reheater power                     | State 7 in Fig. 1

#### Algebraic

Symbol         | Units  | Description      | Note
---------------|--------|------------------|---------------------------------------
$P_\mathrm{m}$ | [p.u.] | Mechanical power | System base; published through `pmech`

### External Variables

#### Differential

None.

#### Algebraic

Symbol           | Units  | Description                      | Note
-----------------|--------|----------------------------------|---------------------------------
$\omega$         | [p.u.] | Machine speed deviation          | Signal port `speed`
$f$              | [p.u.] | Bus frequency, absolute per unit | Signal port `freq`
$P_\mathrm{e}$   | [p.u.] | Machine electrical power         | Signal port `pelec`; system base
$P^\mathrm{ref}$ | [p.u.] | Active-power reference           | Signal port `pref`; system base
$P^\mathrm{aux}$ | [p.u.] | Auxiliary power input            | Signal port `paux`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband).

```math
\begin{aligned}
  P_f &= \text{clamp}\left(\text{deadband2}\left(K_\mathrm{kor}(f - 1);\, -K_\mathrm{kor}f_\mathrm{dead}, K_\mathrm{kor}f_\mathrm{dead}\right);\, K_\mathrm{kor}f^{\min}, K_\mathrm{kor}f^{\max}\right) \\
  e_P &= k_\mathrm{base}(P^\mathrm{ref} + P^\mathrm{aux}) - P_f - K_M P^\mathrm{meas} \\
  P_\mathrm{stat} &= \text{deadband2}(K_\mathrm{stat}\omega;\, -K_\mathrm{stat}S_\mathrm{dead}, K_\mathrm{stat}S_\mathrm{dead}) \\
  P_\mathrm{st} &= K_\mathrm{HP}x_\mathrm{HP} + (1 - K_\mathrm{HP})x_R \\
  P_\mathrm{hy} &= 3 x_W - 2 G
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{P}^\mathrm{meas} + \dfrac{1}{T_C}(k_\mathrm{base} P_\mathrm{e} - P^\mathrm{meas}) \\
  0 &= -\dot{N}_T + \text{antiwindup}(N_T, K_I e_P;\, N_T^{\min}, N_T^{\max}) \\
  0 &= -\dot{x}_\mathrm{EHP} + \dfrac{1}{T_\mathrm{EHP}}(K_P e_P + N_T - x_\mathrm{EHP}) \\
  0 &= -\dot{G} + \text{antiwindup}\left(G, \text{clamp}\left(\dfrac{1}{T_V}(x_\mathrm{EHP} - P_\mathrm{stat} - G);\, V^{\min}, V^{\max}\right);\, G^{\min}, G^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{HP} + \dfrac{1}{T_\mathrm{HP}}(G - x_\mathrm{HP}) \\
  0 &= -\dot{x}_W + \dfrac{2}{T_W}(G - x_W) \\
  0 &= -\dot{x}_R + \dfrac{1}{T_R}(x_\mathrm{HP} - x_R)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -k_\mathrm{base} P_\mathrm{m} + \dfrac{1}{K_M}\left[s_\mathrm{st}P_\mathrm{st} + (1 - s_\mathrm{st})P_\mathrm{hy}\right]
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  P_\mathrm{m} &\leftarrow \text{mechanical power} \\
  \omega &\leftarrow \text{machine speed deviation or 0} \\
  f &\leftarrow \text{bus frequency, absolute per unit or 1.0} \\
  P_\mathrm{e} &\leftarrow \text{machine electrical power} \\
  P^\mathrm{aux} &\leftarrow \text{auxiliary power input or 0}
\end{aligned}
```

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  G &\leftarrow K_M k_\mathrm{base} P_\mathrm{m} \\
  x_\mathrm{HP} &\leftarrow G \\
  x_W &\leftarrow G \\
  x_R &\leftarrow G \\
  P_\mathrm{stat} &\leftarrow \text{deadband2}(K_\mathrm{stat}\omega;\, -K_\mathrm{stat}S_\mathrm{dead}, K_\mathrm{stat}S_\mathrm{dead}) \\
  x_\mathrm{EHP} &\leftarrow G + P_\mathrm{stat} + T_V\,\text{clamp}^{-1}(0;\, V^{\min}, V^{\max}) \\
  N_T &\leftarrow \begin{cases} x_\mathrm{EHP} & T_I > 0 \\ 0 & T_I = 0 \end{cases} \\
  e_P &\leftarrow \begin{cases} 0 & T_I > 0 \\ \dfrac{x_\mathrm{EHP}}{K_P} & T_I = 0 \end{cases} \\
  P^\mathrm{meas} &\leftarrow k_\mathrm{base} P_\mathrm{e} \\
  P_f &\leftarrow \text{clamp}\left(\text{deadband2}\left(K_\mathrm{kor}(f - 1);\, -K_\mathrm{kor}f_\mathrm{dead}, K_\mathrm{kor}f_\mathrm{dead}\right);\, K_\mathrm{kor}f^{\min}, K_\mathrm{kor}f^{\max}\right)
\end{aligned}
```

Initialization rejects $G$ outside $[G^{\min}, G^{\max}]$ and, with $T_I > 0$,
$N_T$ outside $[N_T^{\min}, N_T^{\max}]$.

### Output Initialization

```math
\begin{aligned}
  P^\mathrm{ref} &\leftarrow \dfrac{1}{k_\mathrm{base}}\left[e_P + P_f + K_M P^\mathrm{meas}\right] - P^\mathrm{aux}
\end{aligned}
```

The resolved values are written to attached signals and stay constant when
unattached.

## Monitors

Monitor    | Units  | Description               | Note
-----------|--------|---------------------------|-----------------------------------
`pmech`    | [p.u.] | Mechanical power output   | $P_\mathrm{m}$ (system base)
`gate`     | [p.u.] | Valve opening             | $G$
`integral` | [p.u.] | Power controller integral | $N_T$
`pmeas`    | [p.u.] | Filtered electrical power | $P^\mathrm{meas}$ (component base)
