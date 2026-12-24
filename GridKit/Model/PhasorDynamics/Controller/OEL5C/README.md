# OEL5C

OEL5C is the IEEE 421.5-2016 takeover over-excitation limiter. An inverse-time
integrator lowers the field-current reference of a PI controller, whose output
replaces a bias or the output of an exciter field-current regulator when the
limiter is active.

## Notes

- $V_\mathrm{oel}$ suits a low-value gate, not a summing junction.
- The S-R flip-flop of Fig. 1 is a latch and is replaced by its set condition:
  the reference is $I_\mathrm{ref2}$ while the timer $x_T$ is above
  $I_\mathrm{FD}^{\lim}$, instead of until $x_T$ returns to 0. A lasting
  overload then settles where the timer stops, at $I_\mathrm{pu}^{K_1} =
  I_\mathrm{FDpu} + K_\mathrm{IFDT} x_T$, instead of cycling between both
  references. The reference changes while $x_T$ is within 2 % of
  $I_\mathrm{FD}^{\lim}$, so small gains of the PI controller leave a slow
  oscillation around this level.
- The delay `TIFDlev` of the activation logic is a timer and must be 0.
- The PI controller always acts on its error, also while its output is not
  selected.
- The rules $\text{clamp}_\mathrm{n}$ and $\text{antiwindup}_\mathrm{n}$ are
  defined in [Appendix A](#appendix-a-sharp-limits).

## Block Diagram

![OEL5C limiter block diagram](../../../../../docs/Figures/PhasorDynamics/OEL5C/diagram.png)

Figure 1: OEL5C limiter model. Figure courtesy of the
[PowerWorld OEL5C model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Over%20Excitation%20Limiter%20OEL5C.htm).

## Model Parameters

Symbol                     | Units     | JSON       | Description                           | Typical Value | Note
---------------------------|-----------|------------|---------------------------------------|---------------|----------------------------------------------------------------------
$I_\mathrm{in}$            | [integer] | `OELInput` | Limited signal                        | 0             | 0: field current, 1: field voltage, 2: exciter field current
$I_\mathrm{FDpu}$          | [p.u.]    | `IFDpu`    | Pickup level of the timer             | 1.05          | Per unit of the rated value
$I_\mathrm{FD}^{\lim}$     | [p.u.-s]  | `IFDlim`   | Timer level that lowers the reference | 5.0           |
$V_{\mathrm{OEL}1}^{\max}$ | [p.u.-s]  | `VOELmax1` | Maximum timer level                   | 6.0           |
$T_\mathrm{OEL}$           | [s]       | `Toel`     | Timer time constant                   | 1.0           |
$K_\mathrm{IFDT}$          | [p.u.]    | `KIFDT`    | Timer leak gain                       | 0.0           |
$K$                        | [p.u.]    | `K`        | Lead-lag gain                         | 1.0           |
$T_\mathrm{C}$             | [s]       | `TCoel`    | Lead time constant                    | 0.0           |
$T_\mathrm{B}$             | [s]       | `TBoel`    | Lag time constant                     | 0.0           |
$I_\mathrm{FDpulev}$       | [p.u.]    | `IFDpulev` | Activation level                      | 0.95          | Per unit of the rated value
$T_\mathrm{IFDlev}$        | [s]       | `TIFDlev`  | Activation delay                      | 0.0           | Must be 0
$I_\mathrm{ref1}$          | [p.u.]    | `TFDref1`  | Instantaneous reference               | 1.4           | Per unit of the rated value
$I_\mathrm{ref2}$          | [p.u.]    | `TFDref2`  | Timed reference                       | 1.0           | Per unit of the rated value
$K_\mathrm{POEL}$          | [p.u.]    | `KPoel`    | Proportional gain                     | 5.0           |
$K_\mathrm{IOEL}$          | [p.u./s]  | `KIoel`    | Integral gain                         | 2.0           |
$V_\mathrm{OEL}^{\max}$    | [p.u.]    | `VOELmax`  | Maximum PI controller output          | 10.0          |
$V_\mathrm{OEL}^{\min}$    | [p.u.]    | `VOELmin`  | Minimum PI controller output          | 0.0           |
$K_\mathrm{PVFE}$          | [p.u.]    | `KPvfe`    | Regulator proportional gain           | 1.0           |
$K_\mathrm{IVFE}$          | [p.u./s]  | `KIvfe`    | Regulator integral gain               | 1.0           |
$V_\mathrm{VFE}^{\max}$    | [p.u.]    | `VVFEmax`  | Maximum regulator output              | 10.0          |
$V_\mathrm{VFE}^{\min}$    | [p.u.]    | `VVFEmin`  | Minimum regulator output              | 0.0           |
$K_\mathrm{SCALE1}$        | [p.u.]    | `Kscale1`  | Input signal scaling factor           | 0.37          | Inverse of the rated value
$T_\mathrm{F1}$            | [s]       | `TF1`      | Input signal time constant            | 0.02          |
$K_\mathrm{SCALE2}$        | [p.u.]    | `Kscale2`  | Exciter field-current scaling factor  | 0.2           | Inverse of the rated value
$T_\mathrm{F2}$            | [s]       | `TF2`      | Exciter field-current time constant   | 0.02          |
$V_\mathrm{FEref}$         | [p.u.]    | `VFEref`   | Exciter field-current reference       | 1.2           | Per unit of the rated value
$I_\mathrm{SW1}$           | [integer] | `SW1`      | Output of the inactive limiter        | 1             | 1: bias (position A), 2: exciter field-current regulator (position B)
$I_\mathrm{bias}$          | [p.u.]    | `Ibias`    | Bias of the inactive limiter          | 10.0          |
$K_1$                      | [integer] | `K1`       | Exponent of the timer                 | 1             | 1 or 2

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{OEL}, T_\mathrm{B}, T_\mathrm{F1}, T_\mathrm{F2}\} \\
  K_\mathrm{IFDT}, T_\mathrm{C}, T_\mathrm{IFDlev}, K_\mathrm{POEL}, K_\mathrm{IOEL}, K_\mathrm{PVFE}, K_\mathrm{IVFE} &\ge 0 \\
  I_\mathrm{in} &\in \{0, 1, 2\} \\
  K_1 &\in \{1, 2\} \\
  I_\mathrm{SW1} &\in \{1, 2\} \\
  T_\mathrm{IFDlev} &= 0 \\
  I_\mathrm{FDpu}, I_\mathrm{FD}^{\lim} &> 0 \\
  V_{\mathrm{OEL}1}^{\max} &> I_\mathrm{FD}^{\lim} \\
  K, K_\mathrm{SCALE1}, K_\mathrm{SCALE2} &> 0 \\
  I_\mathrm{ref2} &\le I_\mathrm{ref1} \\
  K_\mathrm{POEL} + K_\mathrm{IOEL} &> 0 \\
  K_\mathrm{PVFE} + K_\mathrm{IVFE} &> 0 \\
  V_\mathrm{OEL}^{\min} &< V_\mathrm{OEL}^{\max} \\
  V_\mathrm{VFE}^{\min} &< V_\mathrm{VFE}^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_{\mathrm{in},k} &= \begin{cases} 1 & I_\mathrm{in} = k \\
  0 & \text{otherwise} \end{cases}, \quad k \in \{0, 1, 2\} \\
  s_\mathrm{reg} &= \begin{cases} 1 & I_\mathrm{SW1} = 2 \\
  0 & \text{otherwise} \end{cases} \\
  k_T &= \dfrac{1}{I_\mathrm{FD}^{\lim}}
\end{aligned}
```

## Model Ports

Name   | Port   | Init  | Description
-------|--------|-------|-----------------------------------------
`ifd`  | Input  | Known | Machine field current
`efd`  | Input  | Known | Machine field voltage
`vfe`  | Input  | Known | Exciter field-current signal
`voel` | Output | Known | Over-excitation limiter output; required

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units    | Description                    | Note
------------------|----------|--------------------------------|-----------------------------------------------
$I_\mathrm{pu}$   | [p.u.]   | Filtered field signal          | State 1 in Fig. 1; per unit of the rated value
$V_\mathrm{FE,f}$ | [p.u.]   | Filtered exciter field current | State 2 in Fig. 1; per unit of the rated value
$x_\mathrm{LL}$   | [p.u.]   | Lead-lag state                 | State 3 in Fig. 1
$x_\mathrm{PI}$   | [p.u.]   | PI controller integral state   | State 4 in Fig. 1
$x_\mathrm{V}$    | [p.u.]   | Regulator integral state       | State 5 in Fig. 1
$x_T$             | [p.u.-s] | Timer                          | State 6 in Fig. 1

#### Algebraic

Symbol           | Units  | Description                  | Note
-----------------|--------|------------------------------|-------------------------
$e_\mathrm{I}$   | [p.u.] | Field-current error          | Negative when limiting
$V_\mathrm{PI}$  | [p.u.] | Limited PI controller output |
$V_\mathrm{V}$   | [p.u.] | Limited regulator output     |
$V_\mathrm{oel}$ | [p.u.] | Limiter output               | Published through `voel`

### External Variables

#### Differential

None.

#### Algebraic

Symbol          | Units  | Description                  | Note
----------------|--------|------------------------------|---------------------------------------------------------------
$I_\mathrm{fd}$ | [p.u.] | Machine field current        | Signal port `ifd`; Required when `OELInput` is 0
$E_\mathrm{fd}$ | [p.u.] | Machine field voltage        | Signal port `efd`; Required when `OELInput` is 1
$V_\mathrm{FE}$ | [p.u.] | Exciter field-current signal | Signal port `vfe`; Required when `OELInput` is 2 or `SW1` is 2

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`leadlag`](../../../../CommonMath.md#lead-lag).

```math
\begin{aligned}
  u_F &= s_{\mathrm{in},0} I_\mathrm{fd} + s_{\mathrm{in},1} E_\mathrm{fd} + s_{\mathrm{in},2} V_\mathrm{FE} \\
  s_\mathrm{ref} &= \sigma\left(k_T(x_T - I_\mathrm{FD}^{\lim})\right) \\
  s_\mathrm{lev} &= \sigma\left(k_\mathrm{n}(I_\mathrm{pu} - I_\mathrm{FDpulev})\right) \\
  s_\mathrm{act} &= s_\mathrm{lev} + (1 - s_\mathrm{lev})s_\mathrm{ref} \\
  r_T &= \dfrac{1}{T_\mathrm{OEL}}\left(I_\mathrm{pu}^{K_1} - I_\mathrm{FDpu} - K_\mathrm{IFDT} x_T\right) \\
  u_\mathrm{PI} &= x_\mathrm{PI} + K_\mathrm{POEL} e_\mathrm{I} \\
  e_\mathrm{V} &= V_\mathrm{FEref} - V_\mathrm{FE,f} \\
  u_\mathrm{V} &= x_\mathrm{V} + K_\mathrm{PVFE} e_\mathrm{V} \\
  V_\mathrm{free} &= I_\mathrm{bias} + s_\mathrm{reg}(V_\mathrm{V} - I_\mathrm{bias})
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{I}_\mathrm{pu} + \dfrac{1}{T_\mathrm{F1}}(K_\mathrm{SCALE1} u_F - I_\mathrm{pu}) \\
  0 &= -\dot{V}_\mathrm{FE,f} + \dfrac{1}{T_\mathrm{F2}}(K_\mathrm{SCALE2} V_\mathrm{FE} - V_\mathrm{FE,f}) \\
  0 &= -\dot{x}_\mathrm{LL} + \dfrac{1}{T_\mathrm{B}}(I_\mathrm{pu} - x_\mathrm{LL}) \\
  0 &= -\dot{x}_\mathrm{PI} + K_\mathrm{IOEL}\,\text{antiwindup}_\mathrm{n}(u_\mathrm{PI}, e_\mathrm{I};\, V_\mathrm{OEL}^{\min}, V_\mathrm{OEL}^{\max}) \\
  0 &= -\dot{x}_\mathrm{V} + K_\mathrm{IVFE}\,\text{antiwindup}_\mathrm{n}(u_\mathrm{V}, e_\mathrm{V};\, V_\mathrm{VFE}^{\min}, V_\mathrm{VFE}^{\max}) \\
  0 &= -\dot{x}_T + \text{antiwindup}_\mathrm{n}(x_T, r_T;\, 0, V_{\mathrm{OEL}1}^{\max})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -e_\mathrm{I} + I_\mathrm{ref1} + s_\mathrm{ref}(I_\mathrm{ref2} - I_\mathrm{ref1}) - K\,\text{leadlag}(I_\mathrm{pu}, x_\mathrm{LL}; T_\mathrm{C}, T_\mathrm{B}) \\
  0 &= -V_\mathrm{PI} + \text{clamp}_\mathrm{n}(u_\mathrm{PI};\, V_\mathrm{OEL}^{\min}, V_\mathrm{OEL}^{\max}) \\
  0 &= -V_\mathrm{V} + \text{clamp}_\mathrm{n}(u_\mathrm{V};\, V_\mathrm{VFE}^{\min}, V_\mathrm{VFE}^{\max}) \\
  0 &= -V_\mathrm{oel} + V_\mathrm{free} + s_\mathrm{act}(V_\mathrm{PI} - V_\mathrm{free})
\end{aligned}
```

### External Equations

None.

## Initialization

### Initial Values

Symbol           | Units  | JSON   | Description                    | Default
-----------------|--------|--------|--------------------------------|--------
$V_\mathrm{oel}$ | [p.u.] | `voel` | Over-excitation limiter output |
$I_\mathrm{fd}$  | [p.u.] | `ifd`  | Machine field current          | 0.0
$E_\mathrm{fd}$  | [p.u.] | `efd`  | Machine field voltage          | 0.0
$V_\mathrm{FE}$  | [p.u.] | `vfe`  | Exciter field-current signal   | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  u_F &\leftarrow s_{\mathrm{in},0} I_\mathrm{fd} + s_{\mathrm{in},1} E_\mathrm{fd} + s_{\mathrm{in},2} V_\mathrm{FE} \\
  I_\mathrm{pu} &\leftarrow K_\mathrm{SCALE1} u_F \\
  V_\mathrm{FE,f} &\leftarrow K_\mathrm{SCALE2} V_\mathrm{FE} \\
  x_\mathrm{LL} &\leftarrow I_\mathrm{pu} \\
  x_T &\leftarrow -0.01 \\
  s_\mathrm{ref} &\leftarrow \sigma\left(k_T(x_T - I_\mathrm{FD}^{\lim})\right) \\
  e_\mathrm{I} &\leftarrow I_\mathrm{ref1} + s_\mathrm{ref}(I_\mathrm{ref2} - I_\mathrm{ref1}) - K\,x_\mathrm{LL} \\
  x_\mathrm{PI} &\leftarrow \begin{cases} V_\mathrm{OEL}^{\max} + 0.01 - K_\mathrm{POEL} e_\mathrm{I} & K_\mathrm{IOEL} > 0 \\ 0 & K_\mathrm{IOEL} = 0 \end{cases} \\
  u_\mathrm{PI} &\leftarrow x_\mathrm{PI} + K_\mathrm{POEL} e_\mathrm{I} \\
  V_\mathrm{PI} &\leftarrow \text{clamp}_\mathrm{n}(u_\mathrm{PI};\, V_\mathrm{OEL}^{\min}, V_\mathrm{OEL}^{\max}) \\
  x_\mathrm{V} &\leftarrow \begin{cases} V_\mathrm{VFE}^{\max} + 0.01 - K_\mathrm{PVFE} e_\mathrm{V} & K_\mathrm{IVFE} > 0 \text{ and } e_\mathrm{V} > 0 \\ V_\mathrm{VFE}^{\min} - 0.01 - K_\mathrm{PVFE} e_\mathrm{V} & K_\mathrm{IVFE} > 0 \text{ and } e_\mathrm{V} < 0 \\ 0 & \text{otherwise} \end{cases} \\
  u_\mathrm{V} &\leftarrow x_\mathrm{V} + K_\mathrm{PVFE} e_\mathrm{V} \\
  V_\mathrm{V} &\leftarrow \text{clamp}_\mathrm{n}(u_\mathrm{V};\, V_\mathrm{VFE}^{\min}, V_\mathrm{VFE}^{\max})
\end{aligned}
```

## Monitors

Monitor | Units    | Description           | Note
--------|----------|-----------------------|-----------------
`voel`  | [p.u.]   | Limiter output        | $V_\mathrm{oel}$
`ipu`   | [p.u.]   | Filtered field signal | $I_\mathrm{pu}$
`timer` | [p.u.-s] | Timer                 | $x_T$

## Appendix A: Sharp Limits

The limits use the CommonMath rules on arguments scaled by $k_\mathrm{n} = 15$,
which narrows the transition by the same factor:

```math
\begin{aligned}
  \text{clamp}_\mathrm{n}(x;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{clamp}(k_\mathrm{n}x;\, k_\mathrm{n}a, k_\mathrm{n}b) \\
  \text{antiwindup}_\mathrm{n}(x, f;\, a, b) &= \dfrac{1}{k_\mathrm{n}}\,\text{antiwindup}(k_\mathrm{n}x, k_\mathrm{n}f;\, k_\mathrm{n}a, k_\mathrm{n}b)
\end{aligned}
```
