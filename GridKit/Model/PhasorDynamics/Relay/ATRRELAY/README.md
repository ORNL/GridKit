# ATRRELAY

ATRRELAY is the acceleration trend relay of the four-unit Colstrip plant. It
detects a loss of stability from the speed, angle, and acceleration of the
plant and trips units in the order of a preference list.

## Notes

- Units 1 and 2 are small and units 3 and 4 are large. The ports are numbered by
  unit, so `GenNum` must be 1.
- One count of speed is 1e-5 p.u. and one count of angle 1.44e-3 degrees. One
  count of acceleration is 1 MW of a small unit or 2.75 MW of a large unit.
- The time-step delay of Fig. 1 is not modeled.
- The time-triggered algorithms start again only after their last evaluation and
  a new rise of the acceleration.
- The dynamic oscillation algorithm counts the speed minima that are deeper than
  every earlier one, not the peak-to-peak amplitudes.
- `LeaveOneOn` does not restrain the trip of a single unit by over-speed.

## Block Diagram

![ATRRELAY relay block diagram](../../../../../docs/Figures/PhasorDynamics/ATRRELAY/diagram.png)

Figure 1: ATRRELAY relay model. Figure courtesy of the
[PowerWorld ATRRELAY model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Relay%20Model%20ATRRELAY.htm).

## Model Parameters

Symbol            | Units     | JSON         | Description                         | Typical Value | Note
------------------|-----------|--------------|-------------------------------------|---------------|-------------------------------------------------------------
$n_{12}$          | [integer] | `u1vsu2`     | Small unit that trips first         | 0             | 0: unit 1, 1: unit 2
$n_{34}$          | [integer] | `u3vsu4`     | Large unit that trips first         | 0             | 0: unit 3, 1: unit 4
$n_\mathrm{SL}$   | [integer] | `smvslg`     | Small or large unit first           | 0             | 0: small unit, 1: large unit
$n_\mathrm{L2}$   | [integer] | `lgvs2sm`    | Large unit or two small units first | 0             | 0: large unit, 1: two small units
$n_\mathrm{mon}$  | [integer] | `Monitor`    | Mute mode                           | 0             | 0: relay trips, 1: alarm only
$T_{\mathrm{B}1}$ | [s]       | `u1delay`    | Relay and breaker time of unit 1    | 0.05          |
$T_{\mathrm{B}2}$ | [s]       | `u2delay`    | Relay and breaker time of unit 2    | 0.05          |
$T_{\mathrm{B}3}$ | [s]       | `u3delay`    | Relay and breaker time of unit 3    | 0.0667        |
$T_{\mathrm{B}4}$ | [s]       | `u4delay`    | Relay and breaker time of unit 4    | 0.0667        |
$T_\mathrm{L}$    | [s]       | `auxdelay`   | Auxiliary load trip time            | 0.1427        |
$n_\mathrm{gen}$  | [integer] | `GenNum`     | Unit of the assigned generator      | 1             | Must be 1
$n_\mathrm{one}$  | [integer] | `LeaveOneOn` | Leave one unit online               | 0             | Nonzero: the unit with the lowest initial power stays online

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_{\mathrm{B}k}, T_\mathrm{L}\} \\
  n_{12}, n_{34}, n_\mathrm{SL}, n_\mathrm{L2}, n_\mathrm{mon} &\in \{0, 1\} \\
  n_\mathrm{gen} &= 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  s_A &= 1 - n_\mathrm{mon} \\
  s_\mathrm{one} &= \begin{cases} 1 & n_\mathrm{one} \ne 0 \\
  0 & \text{otherwise} \end{cases} \\
  M_1, M_2, M_3, M_4 &= 1, 1, 2.75, 2.75 \\
  K_{\mathrm{A}k} &= \dfrac{1}{M_k} \\
  K_{\mathrm{S}1}, K_{\mathrm{S}2}, K_{\mathrm{S}3}, K_{\mathrm{S}4} &= 12.51, 12.51, 34.43, 34.43 \\
  S_\mathrm{n} &= 50 \\
  A_\mathrm{n} &= 20 \\
  \delta_\mathrm{n} &= 1500 \\
  T_\mathrm{E} &= 2.5 \\
  T_\mathrm{D} &= 0.2 \\
  T_\mathrm{W} &= 2.5 \\
  T_\mathrm{lag} &= \dfrac{4}{f^\mathrm{sys}} \\
  \phi_1, \phi_2, \phi_3, \phi_4, \phi_5 &= 0.81, 0.64, 0.48, 0.31, 0.14 \\
  \phi_\mathrm{L} &= 0.2 \\
  T_r &= 5 \times 10^{-3} \\
  T_s &= 5 \times 10^{-3}
\end{aligned}
```

$S_\mathrm{n}$, $A_\mathrm{n}$, and $\delta_\mathrm{n}$ are the noise thresholds
of speed, acceleration, and angle in counts.

## Model Ports

Name                 | Port   | Init  | Description
---------------------|--------|-------|--------------------------------------------
`speed1` to `speed4` | Input  | Known | Machine speed deviation of unit k
`pelec1` to `pelec4` | Input  | Known | Machine electrical power of unit k
`trip1` to `trip4`   | Output | Known | Trip command of unit k; required
`shed1` to `shed4`   | Output | Known | Fraction of the load at unit k disconnected

## Model Variables

### Internal Variables

#### Differential

Symbol            | Units   | Description                                       | Note
------------------|---------|---------------------------------------------------|---------------------------------------
$z_{1k}$          | [MW]    | Filtered power of unit k                          | k = 1, ..., 4
$z_{2k}$          | [MW/s]  | Rate of the filtered power of unit k              | k = 1, ..., 4
$z_{3k}$          | [count] | Speed average of unit k                           | k = 1, ..., 4
$z_{4k}$          | [-]     | Speed filter state of unit k                      | k = 1, ..., 4
$z_{5k}$          | [-]     | Rate of the speed filter state of unit k          | k = 1, ..., 4
$z_{6k}$          | [count] | Lagged speed of unit k                            | k = 1, ..., 4
$z_{7k}$          | [MW]    | Short-term power average of unit k                | k = 1, ..., 4
$z_{8k}$          | [MW/s]  | Rate of the short-term power average of unit k    | k = 1, ..., 4
$\delta_k$        | [count] | Angle of unit k                                   | k = 1, ..., 4
$s_\mathrm{E}$    | [-]     | Gross enable                                      |
$x_\mathrm{E}$    | [-]     | Normalized gross enable timer                     |
$s_{\delta+}$     | [-]     | Angle above the noise threshold                   |
$s_{\delta-}$     | [-]     | Angle reset                                       |
$s_{S+}$          | [-]     | Speed above the noise threshold                   |
$s_{S-}$          | [-]     | Speed reset                                       |
$S_\mathrm{pk}$   | [count] | Peak speed                                        |
$S_\mathrm{mn}$   | [count] | Minimum speed                                     |
$A_\mathrm{pk}$   | [count] | Peak acceleration                                 |
$A_\mathrm{lag}$  | [count] | Acceleration delayed by four cycles               | First-order lag
$s_\mathrm{D}$    | [-]     | Start of the time-triggered algorithms            |
$x_\mathrm{D}$    | [-]     | Normalized timer of the time-triggered algorithms |
$S_\mathrm{P}$    | [count] | First speed peak                                  |
$s_\mathrm{P}$    | [-]     | First speed peak detected                         |
$s_{\mathrm{O}n}$ | [-]     | Dynamic oscillation counter n                     | n = 1, ..., 4
$b_j$             | [-]     | Block of algorithm j                              | j = 1, ..., 15; Appendix A
$s_k$             | [-]     | Trip command of unit k                            | k = 1, ..., 4; before the breaker time
$x_{\mathrm{W}k}$ | [-]     | Normalized time since the trip command of unit k  | k = 1, ..., 4
$x_{\mathrm{B}k}$ | [-]     | Normalized breaker timer of unit k                | k = 1, ..., 4
$s_{\mathrm{B}k}$ | [-]     | Trip command of unit k after the breaker time     | k = 1, ..., 4; before the mute mode
$x_{\mathrm{L}k}$ | [-]     | Normalized load timer of unit k                   | k = 1, ..., 4
$s_{\mathrm{L}k}$ | [-]     | Load trip command of unit k                       | k = 1, ..., 4; before the mute mode

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                        | Note
------------------|--------|------------------------------------|-----------------------------------------------
$\omega_k$        | [p.u.] | Machine speed deviation of unit k  | Signal ports `speed1` to `speed4`
$P_{\mathrm{e}k}$ | [p.u.] | Machine electrical power of unit k | Signal ports `pelec1` to `pelec4`; system base

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`inside`](../../../../CommonMath.md#inside), [`latch`](../../../../CommonMath.md#latch), [`leadlag`](../../../../CommonMath.md#lead-lag), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp), [`sigmoid`](../../../../CommonMath.md#logistic-function).

Units, center of mass, and look-ahead angle:

```math
\begin{aligned}
  P_{\mathrm{f}k} &= z_{1k} - 0.005397 z_{2k} \\
  u_{Sk} &= 146633\omega_k - \text{leadlag}(146633\omega_k, z_{3k};\, 0.0045, 3.51) \\
  f_{5k} &= u_{Sk} - 3595 z_{4k} - 67.7 z_{5k} \\
  S_k &= 2460 z_{4k} - 9.203 z_{5k} + 0.143 f_{5k} \\
  P_{\mathrm{a}k} &= z_{7k} + 0.7825 z_{8k} - P_{\mathrm{f}k} \\
  A_k &= K_{\mathrm{A}k}P_{\mathrm{a}k} \\
  e_k &= K_{\mathrm{S}k}\dfrac{0.001562}{0.02353}(S_k - z_{6k}) - P_{\mathrm{a}k} \\
  h_k &= n_k M_k(1 - s_{\mathrm{trip},k}) \\
  H &= \text{max}\left(\sum_{k=1}^{4} h_k, 1\right) \\
  S &= \dfrac{1}{H}\sum_{k=1}^{4} h_k S_k \\
  A &= \dfrac{1}{H}\sum_{k=1}^{4} h_k A_k \\
  \delta &= \dfrac{1}{H}\sum_{k=1}^{4} h_k \delta_k \\
  \delta_\mathrm{la} &= \delta + 15 S + 35.971 A
\end{aligned}
```

Gross enable, start of the time-triggered algorithms, and speed peaks:

```math
\begin{aligned}
  e_\mathrm{E} &= \sigma\left(s_\mathrm{E} - \tfrac{1}{2}\right) \\
  r_\mathrm{E} &= 1 - \left[1 - \sigma(x_\mathrm{E} - 1)\right](1 - s_{\delta-}s_{S-}) \\
  f_\mathrm{E} &= \dfrac{e_\mathrm{E}}{T_\mathrm{E}} - \dfrac{1}{T_r}(1 - e_\mathrm{E})x_\mathrm{E} \\
  a_{\delta+} &= \sigma\left(\dfrac{\delta}{\delta_\mathrm{n}} - 1\right) \\
  a_{S+} &= \sigma\left(\dfrac{S}{S_\mathrm{n}} - 1\right) \\
  e_\mathrm{D} &= e_\mathrm{E}\,\sigma\left(s_\mathrm{D} - \tfrac{1}{2}\right) \\
  a_\mathrm{D} &= e_\mathrm{E}\,\sigma\left(\dfrac{A}{A_\mathrm{n}} - 1\right)\sigma\left(\dfrac{1}{10}(A - A_\mathrm{lag}) - 1\right) \\
  f_\mathrm{D} &= \dfrac{e_\mathrm{D}}{T_\mathrm{D}} - \dfrac{1}{T_r}(1 - e_\mathrm{D})x_\mathrm{D} \\
  a_\mathrm{P} &= \sigma\left(\dfrac{S_\mathrm{P}}{100} - 1\right)\sigma\left(\dfrac{1}{S_\mathrm{n}}\left[S_\mathrm{P} - S - \text{max}(12, 0.2 S_\mathrm{P})\right]\right) \\
  a_{\mathrm{O}1}, a_{\mathrm{O}3} &= \sigma\left(-\dfrac{S_\mathrm{mn}}{100} - 1\right)\sigma\left(\dfrac{1}{S_\mathrm{n}}\left[S - S_\mathrm{mn} - \text{max}(12, -0.2 S_\mathrm{mn})\right]\right) \\
  a_{\mathrm{O}2}, a_{\mathrm{O}4} &= \sigma\left(-\dfrac{S}{100} - 1\right)\sigma\left(\dfrac{1}{S_\mathrm{n}}(S_\mathrm{mn} - S + 6)\right) \\
  s_{\mathrm{O}0} &= 1
\end{aligned}
```

Set input $a_j$, reset input $r_j$, and trip call $q_j$ of algorithm j in
Appendix A:

```math
\begin{aligned}
  a_1 &= s_{\mathrm{O}4}a_{\mathrm{O}1}\,\sigma\left(-\dfrac{S_\mathrm{mn}}{165} - 1\right)\sigma\left(\dfrac{S_\mathrm{pk}}{100} - 1\right) \\
  a_2 &= s_\mathrm{P}\,\sigma\left(\dfrac{1}{S_\mathrm{n}}(S - S_\mathrm{P})\right)\sigma\left(\dfrac{S_\mathrm{P}}{175} - 1\right) \\
  a_j &= \sigma\left(x_\mathrm{D} - \dfrac{t_j}{T_\mathrm{D}}\right)\sigma\left(\dfrac{A_\mathrm{pk}}{A_{\mathrm{p}j}} - 1\right)\sigma\left(\dfrac{\delta}{4000} - 1\right) \quad j = 3, \dots, 8 \\
  a_9 &= \sigma\left(\dfrac{1}{\delta_\mathrm{n}}(\delta_\mathrm{la} - 12000 - 32.5 S_\mathrm{pk})\right) \\
  a_{10} &= \sigma\left(\dfrac{\delta}{16000} - 1\right) \\
  a_{11} &= \sigma\left(\dfrac{A}{190} - 1\right)\sigma\left(\dfrac{\delta}{4000} - 1\right) \\
  a_{12} &= \sigma\left(\dfrac{1}{S_\mathrm{n}}(S - 170 - 3.6 A_\mathrm{pk})\right)\sigma\left(\dfrac{\delta}{4000} - 1\right) \\
  a_{13} &= \sigma\left(\dfrac{S}{840} - 1\right) \\
  a_{14} &= \sigma\left(\dfrac{1}{\delta_\mathrm{n}}(\delta_\mathrm{la} - 12000 - 162.5 A_\mathrm{pk})\right) \\
  a_{15} &= \sigma\left(\dfrac{\delta_\mathrm{la}}{25000} - 1\right) \\
  r_2 &= 1 - e_\mathrm{E}\left[1 - \sigma\left(-\dfrac{S}{S_\mathrm{n}}\right)\right] \\
  r_\mathrm{P} &= 1 - (1 - r_2)\left[1 - \sigma\left(\dfrac{1}{S_\mathrm{n}}(S - S_\mathrm{P})\right)\sigma\left(1 - \dfrac{S_\mathrm{P}}{175}\right)\right] \\
  r_j &= 1 - e_\mathrm{E}\left[1 - (1 - e_\mathrm{D})(1 - a_\mathrm{D})\right] \quad j = 3, \dots, 8 \\
  r_{10} &= 1 - e_\mathrm{E}\left[1 - \sigma\left(\dfrac{1}{A_\mathrm{n}}(A - A_\mathrm{pk} - 1)\right)\right] \\
  r_j &= 1 - e_\mathrm{E} \quad j = 1, 9, 11, \dots, 15 \\
  q_j &= (1 - r_j)\,\text{inside}(b_j;\, 0.55, 0.95)
\end{aligned}
```

Requested trip fraction $\phi$ from the levels m of Appendix A:

```math
\begin{aligned}
  l_{21} &= \sigma\left(\dfrac{S_\mathrm{P}}{450} - 1\right) \\
  \Theta_{jm} &= \underset{i}{\text{min}}\,\Theta_{jmi} \quad j = 3, \dots, 8, 10 \\
  l_{jm} &= \sigma\left(\dfrac{1}{A_\mathrm{n}}(A - \Theta_{jm})\right) \quad j = 3, \dots, 8, 10 \\
  C_m &= 1 - \prod_{j=1}^{15}(1 - q_j l_{jm}) \\
  C &= 1 - \prod_{m=1}^{5}(1 - C_m) \\
  \phi &= \sum_{m=1}^{5} \phi_m C_m \prod_{i=1}^{m-1}(1 - C_i)
\end{aligned}
```

Trip arbitration over the combinations c of Appendix B:

```math
\begin{aligned}
  v_k &= \sigma\left(s_k - \tfrac{3}{4}\right) \\
  o_k &= n_k(1 - v_k) \\
  y_k &= (1 - q_1)\,\sigma\left(\dfrac{T_\mathrm{W}}{0.5}x_{\mathrm{W}k} - 1\right) + q_1\,\sigma\left(\dfrac{T_\mathrm{W}}{2}x_{\mathrm{W}k} - 1\right) \\
  P_\mathrm{prev} &= \sum_{k=1}^{4} P_{0k}v_k(1 - y_k) \\
  P_\mathrm{req} &= \phi\sum_{k=1}^{4} n_k P_{0k}(1 - v_k y_k) - P_\mathrm{prev} \\
  g_c &= \sigma\left(\sum_{k=1}^{4} U_{ck}P_{0k} - P_\mathrm{req}\right)\prod_{k=1}^{4}\left[1 - U_{ck}(1 - o_k)\right] \\
  w_c &= g_c\prod_{i=1}^{c-1}(1 - g_i) \\
  \lambda_c &= \prod_{k=1}^{4}\left[1 - (1 - U_{ck})o_k\right] \\
  \mu_k &= \prod_{i \in I_k}(1 - o_i) \\
  a_{\mathrm{A}k} &= C\,\sigma(P_\mathrm{req})\sum_{c=1}^{15} U_{ck}w_c(1 - s_\mathrm{one}\lambda_c\mu_k) \\
  a_{\mathrm{T}k} &= 1 - (1 - a_{\mathrm{A}k})\left[1 - n_k\,\sigma\left(\dfrac{S_k}{1170} - 1\right)\right] \\
  f_{\mathrm{W}k} &= \dfrac{s_k}{T_\mathrm{W}} - \dfrac{1}{T_r}(1 - s_k)x_{\mathrm{W}k} \\
  f_{\mathrm{B}k} &= \dfrac{s_k}{T_{\mathrm{B}k}} - \dfrac{1}{T_r}(1 - s_k)x_{\mathrm{B}k} \\
  f_{\mathrm{L}k} &= \dfrac{s_{\mathrm{B}k}}{T_\mathrm{L}} - \dfrac{1}{T_r}(1 - s_{\mathrm{B}k})x_{\mathrm{L}k}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{z}_{1k} + z_{2k} \\
  0 &= -\dot{z}_{2k} + \dfrac{1}{0.0031}(S^\mathrm{sys}P_{\mathrm{e}k} - z_{1k} - 0.0425 z_{2k}) \\
  0 &= -\dot{z}_{3k} + \dfrac{1}{3.51}(146633\omega_k - z_{3k}) \\
  0 &= -\dot{z}_{4k} + z_{5k} \\
  0 &= -\dot{z}_{5k} + f_{5k} \\
  0 &= -\dot{z}_{6k} + \dfrac{1}{0.02353}(S_k - z_{6k}) \\
  0 &= -\dot{z}_{7k} + z_{8k} \\
  0 &= -\dot{z}_{8k} + \dfrac{1}{0.2695}(P_{\mathrm{f}k} + 8 e_k - z_{7k} - 1.174 z_{8k}) \\
  0 &= -\dot{\delta}_k + \dfrac{1}{1.7065}(250 S_k - \delta_k) \\
  0 &= -\dot{s}_\mathrm{E} + \dfrac{1}{T_s}\text{latch}\left(s_\mathrm{E}, \sigma\left(\dfrac{A}{A_\mathrm{n}} - 1\right), r_\mathrm{E}\right) \\
  0 &= -\dot{x}_\mathrm{E} + \text{antiwindup}(x_\mathrm{E}, f_\mathrm{E};\, 0, 1.05) \\
  0 &= -\dot{s}_{\delta+} + \dfrac{1}{T_s}\text{latch}(s_{\delta+}, a_{\delta+}, 1 - e_\mathrm{E}) \\
  0 &= -\dot{s}_{\delta-} + \dfrac{1}{T_s}\text{latch}\left(s_{\delta-}, s_{\delta+}\,\sigma\left(-\dfrac{\delta}{\delta_\mathrm{n}} - 1\right), 1 - e_\mathrm{E}(1 - a_{\delta+})\right) \\
  0 &= -\dot{s}_{S+} + \dfrac{1}{T_s}\text{latch}(s_{S+}, a_{S+}, 1 - e_\mathrm{E}) \\
  0 &= -\dot{s}_{S-} + \dfrac{1}{T_s}\text{latch}\left(s_{S-}, s_{S+}\,\sigma\left(-\dfrac{S}{S_\mathrm{n}} - 1\right), 1 - e_\mathrm{E}(1 - a_{S+})\right) \\
  0 &= -\dot{S}_\mathrm{pk} + \dfrac{e_\mathrm{E}}{T_s}\text{ramp}(S - S_\mathrm{pk}) - \dfrac{1}{T_r}(1 - e_\mathrm{E})S_\mathrm{pk} \\
  0 &= -\dot{S}_\mathrm{mn} - \dfrac{e_\mathrm{E}}{T_s}\text{ramp}(S_\mathrm{mn} - S) - \dfrac{1}{T_r}(1 - e_\mathrm{E})S_\mathrm{mn} \\
  0 &= -\dot{A}_\mathrm{pk} + \dfrac{e_\mathrm{E}}{T_s}\text{ramp}(A - A_\mathrm{pk}) - \dfrac{1}{T_r}(1 - e_\mathrm{E})A_\mathrm{pk} \\
  0 &= -\dot{A}_\mathrm{lag} + \dfrac{1}{T_\mathrm{lag}}(A - A_\mathrm{lag}) \\
  0 &= -\dot{s}_\mathrm{D} + \dfrac{1}{T_s}\text{latch}(s_\mathrm{D}, a_\mathrm{D}, 1 - e_\mathrm{E}\left[1 - \sigma(b_8 - 0.95)\right]) \\
  0 &= -\dot{x}_\mathrm{D} + \text{antiwindup}(x_\mathrm{D}, f_\mathrm{D};\, 0, 1.05) \\
  0 &= -\dot{S}_\mathrm{P} + \dfrac{1}{T_s}(1 - r_2)(1 - s_\mathrm{P})\,\text{ramp}(S - S_\mathrm{P}) - \dfrac{r_2}{T_r}S_\mathrm{P} \\
  0 &= -\dot{s}_\mathrm{P} + \dfrac{1}{T_s}\text{latch}(s_\mathrm{P}, a_\mathrm{P}, r_\mathrm{P}) \\
  0 &= -\dot{s}_{\mathrm{O}n} + \dfrac{1}{T_s}\text{latch}(s_{\mathrm{O}n}, s_{\mathrm{O},n-1}a_{\mathrm{O}n}, 1 - e_\mathrm{E}) \\
  0 &= -\dot{b}_j + \dfrac{1}{T_s}\text{latch}(b_j, a_j, r_j) \\
  0 &= -\dot{s}_k + \dfrac{1}{T_s}\text{latch}(s_k, a_{\mathrm{T}k}, 0) \\
  0 &= -\dot{x}_{\mathrm{W}k} + \text{antiwindup}(x_{\mathrm{W}k}, f_{\mathrm{W}k};\, 0, 1) \\
  0 &= -\dot{x}_{\mathrm{B}k} + \text{antiwindup}(x_{\mathrm{B}k}, f_{\mathrm{B}k};\, 0, 1) \\
  0 &= -\dot{s}_{\mathrm{B}k} + \dfrac{1}{T_s}\text{latch}(s_{\mathrm{B}k}, \sigma(x_{\mathrm{B}k} - 1), 0) \\
  0 &= -\dot{x}_{\mathrm{L}k} + \text{antiwindup}(x_{\mathrm{L}k}, f_{\mathrm{L}k};\, 0, 1) \\
  0 &= -\dot{s}_{\mathrm{L}k} + \dfrac{1}{T_s}\text{latch}(s_{\mathrm{L}k}, \sigma(x_{\mathrm{L}k} - 1), 0)
\end{aligned}
```

#### Algebraic

None.

### External Equations

```math
\begin{aligned}
  s_{\mathrm{trip},k} &= s_A s_{\mathrm{B}k} \\
  \phi_{\mathrm{shed},k} &= \phi_\mathrm{L}s_A s_{\mathrm{L}k}
\end{aligned}
```

## Initialization

### Initial Values

Symbol                   | Units  | JSON                 | Description                                 | Default
-------------------------|--------|----------------------|---------------------------------------------|--------
$s_{\mathrm{trip},k}$    | [-]    | `trip1` to `trip4`   | Trip command of unit k                      |
$\phi_{\mathrm{shed},k}$ | [-]    | `shed1` to `shed4`   | Fraction of the load at unit k disconnected |
$\omega_k$               | [p.u.] | `speed1` to `speed4` | Machine speed deviation of unit k           | 0.0
$P_{\mathrm{e}k}$        | [p.u.] | `pelec1` to `pelec4` | Machine electrical power of unit k          | 0.0

### Internal Initialization

All internal derivatives initialize to zero.

```math
\begin{aligned}
  P_{0k} &\leftarrow P_{\mathrm{e}k} \\
  n_k &\leftarrow \begin{cases} 1 & P_{0k} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  I_k &\leftarrow \{i : P_{0i} < P_{0k} \text{ or } (P_{0i} = P_{0k} \text{ and } i < k)\} \\
  U_{ck} &\leftarrow \begin{cases} 1 & \text{unit } k \text{ in combination } c \\
  0 & \text{otherwise} \end{cases} \\
  z_{1k} &\leftarrow S^\mathrm{sys}P_{\mathrm{e}k} \\
  z_{2k} &\leftarrow 0 \\
  z_{3k} &\leftarrow 146633\omega_k \\
  z_{4k}, z_{5k}, z_{6k} &\leftarrow 0 \\
  z_{7k} &\leftarrow S^\mathrm{sys}P_{\mathrm{e}k} \\
  z_{8k}, \delta_k &\leftarrow 0 \\
  s_\mathrm{E}, x_\mathrm{E}, s_{\delta+}, s_{\delta-}, s_{S+}, s_{S-} &\leftarrow 0 \\
  S_\mathrm{pk}, S_\mathrm{mn}, A_\mathrm{pk}, A_\mathrm{lag}, S_\mathrm{P} &\leftarrow 0 \\
  s_\mathrm{D}, x_\mathrm{D}, s_\mathrm{P}, s_{\mathrm{O}n}, b_j &\leftarrow 0 \\
  s_k, x_{\mathrm{W}k}, x_{\mathrm{B}k}, s_{\mathrm{B}k}, x_{\mathrm{L}k}, s_{\mathrm{L}k} &\leftarrow 0
\end{aligned}
```

### Initialization Validation

```math
\begin{aligned}
  s_{\mathrm{trip},k} &= 0 \\
  \phi_{\mathrm{shed},k} &= 0
\end{aligned}
```

## Monitors

Monitor              | Units   | Description                                 | Note
---------------------|---------|---------------------------------------------|-------------------------
`trip1` to `trip4`   | [-]     | Trip command of unit k                      | $s_{\mathrm{trip},k}$
`alarm1` to `alarm4` | [-]     | Trip command of unit k before the mute mode | $s_{\mathrm{B}k}$
`shed1` to `shed4`   | [-]     | Fraction of the load at unit k disconnected | $\phi_{\mathrm{shed},k}$
`u1spd` to `u4spd`   | [count] | Speed of unit k                             | $S_k$
`u1ang` to `u4ang`   | [count] | Angle of unit k                             | $\delta_k$
`u1acl` to `u4acl`   | [count] | Acceleration of unit k                      | $A_k$
`cmspd`              | [count] | Center of mass speed                        | $S$
`cmang`              | [count] | Center of mass angle                        | $\delta$
`cmacl`              | [count] | Center of mass acceleration                 | $A$
`cmla6ang`           | [count] | Center of mass look-ahead angle             | $\delta_\mathrm{la}$
`peakspd`            | [count] | Peak speed                                  | $S_\mathrm{pk}$
`peakacl`            | [count] | Peak acceleration                           | $A_\mathrm{pk}$
`enable`             | [-]     | Gross enable                                | $s_\mathrm{E}$
`trippct`            | [-]     | Requested trip fraction                     | $\phi$

## Appendix A: Trip Algorithms

Algorithm j calls for a trip of the fraction $\phi_m$ where $l_{jm}$ is 1.
`always` means $l_{jm} = 1$ and an empty field $l_{jm} = 0$. The other entries
are the acceleration thresholds $\Theta_{jmi}$, separated by semicolons.

j  | Algorithm                               | $t_j$  | $A_{\mathrm{p}j}$ | m = 1, 81 %                                                  | m = 2, 64 %                    | m = 3, 48 %                      | m = 4, 31 %                    | m = 5, 14 %
---|-----------------------------------------|--------|-------------------|--------------------------------------------------------------|--------------------------------|----------------------------------|--------------------------------|------------
1  | Dynamic oscillation                     |        |                   |                                                              |                                |                                  |                                | `always`
2  | Second peak over-speed                  |        |                   | $l_{21}$                                                     |                                | `always`                         |                                |
3  | Time-triggered acceleration, 5.2 cycles | 0.0867 | 25                | $115 + 0.225 A_\mathrm{pk}$; $25 + 0.714 A_\mathrm{pk}$; 148 |                                |                                  |                                |
4  | Time-triggered acceleration, 6 cycles   | 0.1    | 75                | $50 + 0.45 A_\mathrm{pk}$                                    | $60 + 0.3 A_\mathrm{pk}$; 103  | $40.8 + 0.256 A_\mathrm{pk}$; 85 |                                |
5  | Time-triggered acceleration, 6.8 cycles | 0.1133 | 75                | $80 + 0.15 A_\mathrm{pk}$                                    | 83                             | 53                               |                                |
6  | Time-triggered acceleration, 8 cycles   | 0.1333 | 25                |                                                              |                                | $80 - 0.3 A_\mathrm{pk}$         | $25 - 0.05 A_\mathrm{pk}$      |
7  | Time-triggered acceleration, 10 cycles  | 0.1667 | 25                |                                                              |                                | $80 - 0.525 A_\mathrm{pk}$       | $50 - 0.5 A_\mathrm{pk}$; 13   |
8  | Time-triggered acceleration, 12 cycles  | 0.2    | 25                |                                                              |                                | $70 - 0.5 A_\mathrm{pk}$         | $55 - 0.583 A_\mathrm{pk}$; 10 |
9  | Speed vs look-ahead angle               |        |                   |                                                              |                                |                                  |                                | `always`
10 | Angle-triggered acceleration            |        |                   | $215 - 0.75 A_\mathrm{pk}$; 46                               | $75.33 - 0.3167 A_\mathrm{pk}$ | $20 - 0.3 A_\mathrm{pk}$; -4     | $32 - 0.45 A_\mathrm{pk}$      |
11 | Over-acceleration                       |        |                   | `always`                                                     |                                |                                  |                                |
12 | Acceleration vs speed                   |        |                   |                                                              |                                | `always`                         |                                |
13 | Over-speed                              |        |                   |                                                              |                                | `always`                         |                                |
14 | Acceleration vs look-ahead angle        |        |                   |                                                              |                                |                                  |                                | `always`
15 | Over-angle                              |        |                   |                                                              |                                |                                  |                                | `always`

## Appendix B: Trip Combinations

S1 and L1 are the small and the large unit that trip first, S2 and L2 the other
two. S1 is unit 1 for `u1vsu2` = 0 and unit 2 for 1. L1 is unit 3 for
`u3vsu4` = 0 and unit 4 for 1. The two combinations with an asterisk change
places if the first has the higher initial power $\sum_k U_{ck}P_{0k}$.

c  | `smvslg` = 0, `lgvs2sm` = 0 | `smvslg` = 0, `lgvs2sm` = 1 | `smvslg` = 1, `lgvs2sm` = 0 | `smvslg` = 1, `lgvs2sm` = 1
---|-----------------------------|-----------------------------|-----------------------------|----------------------------
1  | S1                          | S1                          | L1                          | S1, S2
2  | S2                          | S2                          | L2                          | L1
3  | L1                          | S1, S2                      | S1                          | L2
4  | L2                          | L1                          | S2                          | S1
5  | S1, S2                      | L2                          | L1, L2                      | S2
6  | S1, L1                      | S1, L1                      | S1, L1                      | L1, L2
7  | S1, L2 *                    | S1, L2 *                    | S1, L2 *                    | S1, L1
8  | S2, L1 *                    | S2, L1 *                    | S2, L1 *                    | S2, L1
9  | S2, L2                      | S2, L2                      | S2, L2                      | S1, L2
10 | L1, L2                      | L1, L2                      | S1, S2                      | S2, L2
11 | S1, S2, L1                  | S1, S2, L1                  | S1, L1, L2                  | S1, L1, L2
12 | S1, S2, L2                  | S1, S2, L2                  | S2, L1, L2                  | S2, L1, L2
13 | S1, L1, L2                  | S1, L1, L2                  | S1, S2, L1                  | S1, S2, L1
14 | S2, L1, L2                  | S2, L1, L2                  | S1, S2, L2                  | S1, S2, L2
15 | S1, S2, L1, L2              | S1, S2, L1, L2              | S1, S2, L1, L2              | S1, S2, L1, L2
