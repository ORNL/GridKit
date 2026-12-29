# SCRX

SCRX is a static excitation system with a voltage-error lead–lag block, a
limited exciter lag, and a source selector that scales the exciter output by
either terminal voltage or a constant source.

## Notes

- Signals are on system base.
- Convert ratio-format data with $T_A=(T_A/T_B)T_B$.

## Block Diagram

![](../../../../../docs/Figures/PhasorDynamics/SCRX_diagram.png)

Figure 1: Exciter SCRX model. Figure courtesy of [PowerWorld](https://www.powerworld.com/WebHelp/)

## Model Parameters

Symbol                   | Units    | JSON      | Description                                             | Default Value | Note
-------------------------|----------|-----------|---------------------------------------------------------|---------------|----------------------------------------------------------------------
$T_A$                    | [s]      | `Ta`      | Lead–lag numerator time constant                        | 0.0           | Source label: `TA/TB` in some SCRX source data
$T_B$                    | [s]      | `Tb`      | Lead–lag denominator time constant                      | 0.0           | Source label: `TB`; if zero, the lead–lag block is algebraic
$K$                      | [p.u.]   | `K`       | Exciter gain                                            | 1.0           |
$T_E$                    | [s]      | `Te`      | Exciter lag time constant                               | 0.0           | Source label: `TE`; if zero, $E_{\mathrm{fd}}'$ is algebraic
$E_{\mathrm{fd}}^{\max}$ | [p.u.]   | `Efdmax`  | Maximum limited exciter output before source multiplier | 5.0           | Source label: `EFDMAX`
$E_{\mathrm{fd}}^{\min}$ | [p.u.]   | `Efdmin`  | Minimum limited exciter output before source multiplier | -5.0          | Source label: `EFDMIN`
$C_{\mathrm{sw}}$        | [binary] | `Cswitch` | Source multiplier selector                              | 0             | Source label: `C_SWITCH`; 0 = bus-fed $E_T$, 1 = solid-fed constant 1
$R_c/R_{\mathrm{fd}}$    | [p.u.]   | `Rc_Rfd`  | Source-data compatibility parameter                     | 0.0           | Not active in Fig. 1 equations

### Parameter Validation

A valid SCRX parameter set must satisfy the following conditions:

```math
\begin{aligned}
  &T_A \ge 0,\quad T_B \ge 0,\quad T_E \ge 0 \\
  &T_B > 0\quad\text{or}\quad(T_B = 0\ \text{and}\ T_A = 0) \\
  &K \ne 0,\quad E_{\mathrm{fd}}^{\min} < E_{\mathrm{fd}}^{\max} \\
  &C_{\mathrm{sw}} \in \{0,1\}
\end{aligned}
```

### Model Derived Parameters

None.

## Model Ports

Name   | Port   | Description
-------|--------|------------
`bus`  | Bus    | Terminal bus supplying any missing voltage input
`ec`   | Input  | Compensated terminal voltage magnitude $E_C$
`et`   | Input  | Terminal voltage $E_T$ for the bus-fed source
`vref` | Input  | Optional voltage reference
`vuel` | Input  | Under-excitation limiter input $V_{\mathrm{uel}}$
`vs`   | Input  | Stabilizer input signal $V_S$
`voel` | Input  | Over-excitation limiter input $V_{\mathrm{oel}}$
`efd`  | Output | Required field voltage output

An unconnected $E_C$ or bus-fed $E_T$ uses $\sqrt{V_r^2+V_i^2}$ from `bus`.

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units  | Description                                     | Note
-------------------|--------|-------------------------------------------------|------------------------------------------
$x_{\mathrm{LL}}$  | [p.u.] | Lead–lag block state                            | State 1 in Fig. 1, algebraic when $T_B=0$
$E_{\mathrm{fd}}'$ | [p.u.] | Limited exciter output before source multiplier | State 2 in Fig. 1; algebraic when $T_E=0$

#### Algebraic

Symbol             | Units  | Description                                | Note
-------------------|--------|--------------------------------------------|-----------------------------------------------------------
$e_V$              | [p.u.] | Voltage-error signal before lead–lag block | Summing junction in Fig. 1
$V_{\mathrm{LL}}$  | [p.u.] | Lead–lag output                            | Drives the limited exciter lag
$M_{\mathrm{src}}$ | [p.u.] | Source multiplier                          | $E_T$ when $C_{\mathrm{sw}}=0$, 1 when $C_{\mathrm{sw}}=1$
$E_{\mathrm{fd}}$  | [p.u.] | Field-voltage output                       | Output after source multiplier

### External Variables

#### Differential

None.

#### Algebraic

Symbol                              | Units  | Description                                             | Note
------------------------------------|--------|---------------------------------------------------------|------
$V_r, V_i$                          | [p.u.] | Terminal voltage, real and imaginary components         | Bus input
$E_C$                               | [p.u.] | Compensated terminal voltage magnitude                  | Source label: `EC`
$E_T$                               | [p.u.] | Terminal-voltage source multiplier                      | Source label: `ET`; used only when $C_{\mathrm{sw}}=0$
$V_{\mathrm{ref}}$                  | [p.u.] | Voltage-control reference                               | Source label: `VREF`
$V_{\mathrm{uel}}$                  | [p.u.] | Under-excitation limiter input                          | Source label: `VUEL`; optional, defaults to zero
$V_S$                               | [p.u.] | Stabilizer input signal                                 | Source label: `VS`; optional, defaults to zero
$V_{\mathrm{oel}}$                  | [p.u.] | Over-excitation limiter input                           | Source label: `VOEL`; optional, defaults to zero

## Model Equations

Smooth functions include [`antiwindup`](../../../../CommonMath.md#antiwindup) and [`clamp`](../../../../CommonMath.md#clamp).

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -T_B\dot x_{\mathrm{LL}} - x_{\mathrm{LL}} + e_V \\
  0 &= T_A\dot x_{\mathrm{LL}} - V_{\mathrm{LL}} + x_{\mathrm{LL}} \\
  0 &=
    -T_E\dot E_{\mathrm{fd}}'
    + \begin{cases}
        \text{antiwindup}\!(
          E_{\mathrm{fd}}', K V_{\mathrm{LL}} - E_{\mathrm{fd}}';
          E_{\mathrm{fd}}^{\min}, E_{\mathrm{fd}}^{\max}
        )
          & T_E > 0 \\
        -E_{\mathrm{fd}}' + \text{clamp}\!(
          K V_{\mathrm{LL}}; E_{\mathrm{fd}}^{\min}, E_{\mathrm{fd}}^{\max}
        )
          & T_E = 0
      \end{cases}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_V + V_{\mathrm{ref}} + V_{\mathrm{uel}} + V_S + V_{\mathrm{oel}} - E_C \\
  0 &= -M_{\mathrm{src}} + (1 - C_{\mathrm{sw}})E_T + C_{\mathrm{sw}} \\
  0 &= -E_{\mathrm{fd}} + M_{\mathrm{src}}E_{\mathrm{fd}}'
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol             | Units  | JSON   | Description                             | Default
-------------------|--------|--------|-----------------------------------------|--------
$E_{\mathrm{fd}}$  | [p.u.] | `efd`  | Field voltage (machine base)            |
$E_C$              | [p.u.] | `ec`   | Compensated terminal voltage magnitude  |
$E_T$              | [p.u.] | `et`   | Terminal voltage for the bus-fed source |
$V_S$              | [p.u.] | `vs`   | Stabilizer voltage                      | 0.0
$V_{\mathrm{uel}}$ | [p.u.] | `vuel` | Under-excitation limiter voltage        | 0.0
$V_{\mathrm{oel}}$ | [p.u.] | `voel` | Over-excitation limiter voltage         | 0.0
$V_{\mathrm{ref}}$ | [p.u.] | `vref` | Voltage reference                       |

### Internal Initialization

SCRX computes the reference from the machine field voltage $E_{\mathrm{fd}}$
and sets all internal derivatives to zero.

```math
\begin{aligned}
  M_{\mathrm{src}} &\leftarrow (1 - C_{\mathrm{sw}})E_T + C_{\mathrm{sw}} \\
  E_{\mathrm{fd}}' &\leftarrow \dfrac{E_{\mathrm{fd}}}{M_{\mathrm{src}}} \\
  V_{\mathrm{LL}} &\leftarrow \dfrac{1}{K}
    \begin{cases}
      E_{\mathrm{fd}}'
        & T_E > 0 \\
      \text{iclamp}\!(
        E_{\mathrm{fd}}'; E_{\mathrm{fd}}^{\min}, E_{\mathrm{fd}}^{\max}
      )
        & T_E = 0
    \end{cases} \\
  e_V &\leftarrow V_{\mathrm{LL}} \\
  x_{\mathrm{LL}} &\leftarrow e_V \\
  V_{\mathrm{ref}}
    &\leftarrow e_V + E_C
       - V_{\mathrm{uel}} - V_S - V_{\mathrm{oel}}
\end{aligned}
```

`iclamp` inverts the smooth clamp. At either limit it returns a finite
input that reproduces $E_{\mathrm{fd}}'$ to roundoff.

### Initialization Validation

Initialization requires $M_{\mathrm{src}}\ne 0$ and
$E_{\mathrm{fd}}^{\min}\le E_{\mathrm{fd}}'\le E_{\mathrm{fd}}^{\max}$.

## Monitors

Monitor   | Units  | Description                                     | Note
----------|--------|-------------------------------------------------|-------------------
`efd`     | [p.u.] | Field-voltage output                            | $E_{\mathrm{fd}}$
`efd_pre` | [p.u.] | Limited exciter output before source multiplier | $E_{\mathrm{fd}}'$
`vll`     | [p.u.] | Lead–lag output                                 | $V_{\mathrm{LL}}$
`msrc`    | [p.u.] | Source multiplier                               | $M_{\mathrm{src}}$
