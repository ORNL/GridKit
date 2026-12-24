# PERC2

PERC2 extends [PERC1](../PERC1/README.md) by a total current limit with
priority for the active current. The load does not cease or reconnect, so the
model does not show the loss and recovery of load after a voltage dip.

## Notes

- `Fcease` must be 0; the page default of 1 is rejected. The four cease zones
  and the reconnection need timers and are not modeled, so the load stays
  connected during a voltage or frequency excursion. Their parameters are
  omitted: the flags `VLMflag` to `FHflag`, `Frecon`, `Tdelay`, `VLrecon`,
  `VHrecon`, `Tramp`, `Trecon`, `VLcease`, `VHcease`, `Tcease`, `TLrampL`,
  `TLreconL`, `VLC1` to `TVLC4`, `TLrampH`, `TLreconH`, `VHC1` to `TVHC4`,
  `FLC1`, `TFLC1`, `FHC1`, and `TFHC1`.
- Fig. 1 lists the states 9 (Pcmd) and 10 (Qcmd) but draws no block for them,
  so the model has states 1 to 8.
- The initial active power divided by `Lfm` is the power base.
- The model is a stand-alone load, for which the text of the page takes the
  whole initial reactive power as $Q_\mathrm{init}$. `QPratio` applies inside a
  component-based load only and is omitted. Fig. 1 shows the constant current
  $I_{qvextra}$ for the part of the reactive power beyond `QPratio`; it is not
  modeled.
- PowerWorld replaces the load by a constant impedance for an initial voltage
  below its option `MinVoltILoad` and for an initial active power of 0. The
  model rejects an initial active power that is not positive and keeps its
  constant current down to zero voltage.
- The frequency input is zero below a terminal voltage of 0.7 p.u.
- The smooth deadband is evaluated on the system frequency base
  $f^\mathrm{sys}$.
- The rule $\text{sqrtramp}$ is defined in [Appendix A](#appendix-a-sqrtramp).

## Block Diagram

![PERC2 load block diagram](../../../../../docs/Figures/PhasorDynamics/PERC2/diagram.png)

Figure 1: PERC2 load model. Figure courtesy of the
[PowerWorld PERC2 model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20PERC2.htm).

## Model Parameters

Symbol             | Units  | JSON     | Description                                 | Typical Value | Note
-------------------|--------|----------|---------------------------------------------|---------------|----------------------------------------
$L_\mathrm{fm}$    | [-]    | `Lfm`    | Ratio of initial active power to power base | 0.8           | Values below 0.001 select 1
$T_t$              | [s]    | `Tt`     | Output current time constant                | 0.02          |
$T_v$              | [s]    | `Tv`     | Voltage measurement time constant           | 0.02          |
$T_f$              | [s]    | `Tf`     | Frequency measurement time constant         | 0.02          |
$d_l$              | [p.u.] | `Dbdl`   | Lower frequency deadband                    | 0.0           | Not positive
$d_h$              | [p.u.] | `Dbdh`   | Upper frequency deadband                    | 0.0           |
$K_\mathrm{droop}$ | [p.u.] | `Kdroop` | Frequency droop gain                        | 10.0          |
$K_{vp}$           | [s]    | `Kvp`    | Active-power washout gain                   | 0.02          |
$T_{vp}$           | [s]    | `Tvp`    | Active-power washout time constant          | 0.02          | 0 removes the washout
$K_{vq}$           | [s]    | `Kvq`    | Reactive-power washout gain                 | 0.5           |
$T_{vq}$           | [s]    | `Tvq`    | Reactive-power washout time constant        | 0.1           | 0 removes the washout
$T_{ap}$           | [s]    | `Tap`    | Active-power lead time constant             | 0.0           | Not used when $T_{bp} = 0$
$T_{bp}$           | [s]    | `Tbp`    | Active-power lag time constant              | 0.0           |
$T_{aq}$           | [s]    | `Taq`    | Reactive-power lead time constant           | 0.0           | Not used when $T_{bq} = 0$
$T_{bq}$           | [s]    | `Tbq`    | Reactive-power lag time constant            | 0.0           |
$n_P$              | [-]    | `nP`     | Active-power voltage exponent               | 0.0           |
$n_Q$              | [-]    | `nQ`     | Reactive-power voltage exponent             | 1.0           |
$I_p^{\max}$       | [p.u.] | `Ipmax`  | Maximum active current                      | 1.0           |
$I_p^{\min}$       | [p.u.] | `Ipmin`  | Minimum active current                      | 0.0           |
$I_q^{\max}$       | [p.u.] | `Iqmax`  | Maximum reactive current                    | 0.66          |
$I_q^{\min}$       | [p.u.] | `Iqmin`  | Minimum reactive current                    | -0.66         |
$I^{\max}$         | [p.u.] | `Imax`   | Maximum total current                       | 2.0           | 0 or a negative value removes the limit
$F_\mathrm{cease}$ | [-]    | `Fcease` | Fraction that ceases                        | 0.0           | Must be 0

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_t, T_v, T_f, T_{vp}, T_{vq}, T_{bp}, T_{bq}\} \\
  L_\mathrm{fm}, d_h, T_{ap}, T_{aq} &\ge 0 \\
  d_l &\le 0 \\
  F_\mathrm{cease} &= 0 \\
  I_p^{\min} < I_p^{\max},\; I_q^{\min} &< I_q^{\max}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  L_\mathrm{fm}^\ast &= \begin{cases} L_\mathrm{fm} & L_\mathrm{fm} \ge 10^{-3} \\
  1 & L_\mathrm{fm} < 10^{-3} \end{cases} \\
  G_{vp} &= \begin{cases} K_{vp} / T_{vp} & T_{vp} > \epsilon_T \\
  0 & T_{vp} \le \epsilon_T \end{cases} \\
  G_{vq} &= \begin{cases} K_{vq} / T_{vq} & T_{vq} > \epsilon_T \\
  0 & T_{vq} \le \epsilon_T \end{cases} \\
  T_{ap}^\ast &= \begin{cases} T_{ap} & T_{bp} > \epsilon_T \\
  0 & T_{bp} \le \epsilon_T \end{cases} \\
  T_{aq}^\ast &= \begin{cases} T_{aq} & T_{bq} > \epsilon_T \\
  0 & T_{bq} \le \epsilon_T \end{cases} \\
  I^\mathrm{lim} &= \begin{cases} I^{\max} & I^{\max} > 0 \\
  1 + \max(|I_p^{\max}|, |I_p^{\min}|) + \max(|I_q^{\max}|, |I_q^{\min}|) & I^{\max} \le 0 \end{cases} \\
  I_p^\mathrm{hi} &= \min(I_p^{\max}, I^\mathrm{lim}) \\
  I_p^\mathrm{lo} &= \max(I_p^{\min}, -I^\mathrm{lim}) \\
  V^{\min} &= 10^{-3} \\
  V_\omega &= 0.7
\end{aligned}
```

## Model Ports

Name   | Port  | Init  | Description
-------|-------|-------|---------------------------------
`bus`  | Bus   | Known | Terminal bus voltage
`freq` | Input | Known | Bus frequency, absolute per unit

## Model Variables

### Internal Variables

#### Differential

Symbol              | Units  | Description                   | Note
--------------------|--------|-------------------------------|----------------------------------
$x_1$               | [p.u.] | Active-power lead-lag state   | State 1 in Fig. 1
$x_2$               | [p.u.] | Reactive-power lead-lag state | State 2 in Fig. 1
$x_P$               | [p.u.] | Active-power washout state    | State 3 in Fig. 1
$x_Q$               | [p.u.] | Reactive-power washout state  | State 4 in Fig. 1
$\omega_\mathrm{f}$ | [p.u.] | Filtered frequency deviation  | State 5 in Fig. 1
$V_\mathrm{f}$      | [p.u.] | Filtered terminal voltage     | State 6 in Fig. 1
$I_p$               | [p.u.] | Active current                | State 7 in Fig. 1; component base
$I_q$               | [p.u.] | Reactive current              | State 8 in Fig. 1; component base

#### Algebraic

Symbol   | Units  | Description                           | Note
---------|--------|---------------------------------------|---------------
$I_{pv}$ | [p.u.] | Limited active current                | Component base
$I_r$    | [p.u.] | Terminal current, real component      | System base
$I_i$    | [p.u.] | Terminal current, imaginary component | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|-------------------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$f$    | [p.u.] | Bus frequency, absolute per unit      | Signal port `freq`

## Model Equations

Functions: [`above`](../../../../CommonMath.md#above), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  \omega_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega_\mathrm{f};\, f^\mathrm{sys}d_l, f^\mathrm{sys}d_h) \\
  P_\mathrm{in} &= P_\mathrm{init} + K_\mathrm{droop}\omega_\mathrm{db} + G_{vp}(E_C - x_P) \\
  Q_\mathrm{in} &= Q_\mathrm{init} + G_{vq}(E_C - x_Q) \\
  P_\mathrm{ctrl} &= \text{leadlag}(P_\mathrm{in}, x_1;\, T_{ap}^\ast, T_{bp}) \\
  Q_\mathrm{ctrl} &= \text{leadlag}(Q_\mathrm{in}, x_2;\, T_{aq}^\ast, T_{bq}) \\
  V_D &= \text{max}(V_\mathrm{f}, V^{\min}) \\
  I_\mathrm{rem} &= \text{sqrtramp}\left((I^\mathrm{lim} - I_{pv})(I^\mathrm{lim} + I_{pv})\right) \\
  I_{qv} &= \text{min}\left(\text{max}\left(\dfrac{Q_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_Q}, \text{max}(-I_\mathrm{rem}, I_q^{\min})\right), \text{min}(I_\mathrm{rem}, I_q^{\max})\right)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_1 + \dfrac{1}{T_{bp}}(P_\mathrm{in} - x_1) \\
  0 &= -\dot{x}_2 + \dfrac{1}{T_{bq}}(Q_\mathrm{in} - x_2) \\
  0 &= -\dot{x}_P + \dfrac{1}{T_{vp}}(E_C - x_P) \\
  0 &= -\dot{x}_Q + \dfrac{1}{T_{vq}}(E_C - x_Q) \\
  0 &= -\dot{\omega}_\mathrm{f} + \dfrac{1}{T_f}\left[\text{above}(E_C;\, V_\omega)(f - 1) - \omega_\mathrm{f}\right] \\
  0 &= -\dot{V}_\mathrm{f} + \dfrac{1}{T_v}(E_C - V_\mathrm{f}) \\
  0 &= -\dot{I}_p + \dfrac{1}{T_t}(I_{pv} - I_p) \\
  0 &= -\dot{I}_q + \dfrac{1}{T_t}(I_{qv} - I_q)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -I_{pv} + \text{clamp}\left(\dfrac{P_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_P};\, I_p^\mathrm{lo}, I_p^\mathrm{hi}\right) \\
  0 &= -k_\mathrm{base} I_r - \dfrac{1}{E_C}(V_r I_p + V_i I_q) \\
  0 &= -k_\mathrm{base} I_i - \dfrac{1}{E_C}(V_i I_p - V_r I_q)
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

Symbol | Units  | JSON         | Description                                                    | Default
-------|--------|--------------|----------------------------------------------------------------|--------
$I_r$  | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$  | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
       | -      | `in_service` | Initial service status                                         | `true`
$f$    | [p.u.] | `freq`       | Bus frequency, absolute per unit                               | 1.0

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
  P_\mathrm{tot} &\leftarrow -(V_r I_r + V_i I_i) \\
  k_\mathrm{base} &\leftarrow \dfrac{L_\mathrm{fm}^\ast}{P_\mathrm{tot}} \\
  V_\mathrm{init} &\leftarrow E_C \\
  \omega_\mathrm{f} &\leftarrow \text{above}(E_C;\, V_\omega)(f - 1) \\
  V_\mathrm{f} &\leftarrow E_C \\
  x_P &\leftarrow E_C \\
  x_Q &\leftarrow E_C \\
  V_D &\leftarrow \text{max}(V_\mathrm{f}, V^{\min}) \\
  x_1 &\leftarrow \dfrac{L_\mathrm{fm}^\ast}{V_\mathrm{init}}V_D \\
  Q_\mathrm{tot} &\leftarrow -(V_i I_r - V_r I_i) \\
  x_2 &\leftarrow \dfrac{k_\mathrm{base}Q_\mathrm{tot}}{V_\mathrm{init}}V_D \\
  \omega_\mathrm{db} &\leftarrow \dfrac{1}{f^\mathrm{sys}}\text{deadband2}(f^\mathrm{sys}\omega_\mathrm{f};\, f^\mathrm{sys}d_l, f^\mathrm{sys}d_h) \\
  P_\mathrm{in} &\leftarrow P_\mathrm{init} + K_\mathrm{droop}\omega_\mathrm{db} + G_{vp}(E_C - x_P) \\
  P_\mathrm{ctrl} &\leftarrow \text{leadlag}(P_\mathrm{in}, x_1;\, T_{ap}^\ast, T_{bp}) \\
  I_{pv} &\leftarrow \text{clamp}\left(\dfrac{P_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_P};\, I_p^\mathrm{lo}, I_p^\mathrm{hi}\right) \\
  I_p &\leftarrow I_{pv} \\
  I_\mathrm{rem} &\leftarrow \text{sqrtramp}\left((I^\mathrm{lim} - I_{pv})(I^\mathrm{lim} + I_{pv})\right) \\
  P_\mathrm{init} &\leftarrow x_1 - K_\mathrm{droop}\omega_\mathrm{db} \\
  Q_\mathrm{init} &\leftarrow x_2 \\
  Q_\mathrm{in} &\leftarrow Q_\mathrm{init} + G_{vq}(E_C - x_Q) \\
  Q_\mathrm{ctrl} &\leftarrow \text{leadlag}(Q_\mathrm{in}, x_2;\, T_{aq}^\ast, T_{bq}) \\
  I_{qv} &\leftarrow \text{min}\left(\text{max}\left(\dfrac{Q_\mathrm{ctrl}}{V_D}\left(\dfrac{V_D}{V_\mathrm{init}}\right)^{n_Q}, \text{max}(-I_\mathrm{rem}, I_q^{\min})\right), \text{min}(I_\mathrm{rem}, I_q^{\max})\right) \\
  I_q &\leftarrow I_{qv}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
`vfilt` | [p.u.] | Filtered terminal voltage             | $V_\mathrm{f}$

## Appendix A: `sqrtramp`

The current left on the current circle uses a smooth
$\sqrt{\max(x, 0)}$ with the CommonMath
[smoothing scale](../../../../CommonMath.md#primitives) $\mu$:

```math
\begin{aligned}
  h(x) &= \dfrac{1}{2}\left(x + \sqrt{x^2 + 10^{-12}}\right) \\
  \text{sqrtramp}(x) &= \dfrac{h(x)}{\sqrt{h(x) + \mu^{-2}}}
\end{aligned}
```
