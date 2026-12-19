# REPCE

REPCE regulates plant active and reactive power at the measurement branch
and distributes commands to aggregated inverter units.

## Block Diagram

[WECC REPC_E, Figure 1](https://www.wecc.org/sites/default/files/documents/progress_report/2026/Memo_RES_Proposed_New_REPC_E_PPC_Model_061226_Clean.pdf#page=7).
[REPC_D](https://www.wecc.org/sites/default/files/documents/progress_report/2025/Memo_RES_Modeling_Updates_For_New_Plant_and_Electrical_Controls_072525.pdf#page=4)
defines unit participation.

## Model Parameters

Symbol                                                | Units          | JSON                               | Description                                      | Typical Value             | Note
------------------------------------------------------|----------------|------------------------------------|--------------------------------------------------|---------------------------|-----------------------------------------------------------------
$S^\mathrm{base}$                                     | [MVA]          | `mva`                              | Plant power base                                 | 0.0                       | Zero selects the online rating sum
$s_\mathrm{ref}$                                      | [integer]      | `RefFlag`                          | Reactive control mode                            | 1                         | 0 = Q, 1 = voltage, 2 = power factor, 3 = droop, 4 = cascaded PI
$s_\mathrm{comp}$                                     | [boolean]      | `VcompFlag`                        | Voltage compensation                             | `false`                   | `true` = line drop, `false` = reactive droop
$s_\mathrm{v}$                                        | [boolean]      | `QVCntrlMode`                      | Unit command selector                            | `false`                   | `true` = voltage, `false` = Q
$s_\mathrm{pf}$                                       | [boolean]      | `PFlimFlag`                        | Derive Q limits from initial power factor bounds | `false`                   |
$s_\mathrm{qff}$                                      | [boolean]      | `Qffwrd_flag`                      | Reactive feedforward                             | `false`                   |
$s_\mathrm{pfb}$                                      | [boolean]      | `Pefd_flag`                        | Active-power feedback                            | `true`                    |
$s_\mathrm{pff}$                                      | [boolean]      | `Ffwrd_flag`                       | Active feedforward                               | `false`                   |
$s_\mathrm{set}$                                      | [boolean]      | `Pfdbk_Flag`                       | Power-factor calculation                         | `false`                   | `true` = setpoint, `false` = measured power
$s_\mathrm{freq},s_\mathrm{sfr}$                      | [boolean]      | `Freqflag`, `SFRflag`              | Primary and secondary frequency response         | `true`, `false`           |
$T_\mathrm{fltr},T_\mathrm{q},T_\mathrm{p}$           | [s]            | `Tfltr`, `Tq`, `Tp`                | Voltage, Q, and P measurement time constants     | 0.05, 0.05, 0.05          |
$R_c,X_c$                                             | [p.u.]         | `Rc`, `Xc`                         | Line-drop resistance and reactance               | 0.0, 0.0                  | Plant base
$K_c,T_c$                                             | [p.u., s]      | `Kc`, `Tc`                         | Reactive droop gain and filter time constant     | 0.0, 0.0                  |
$V_\mathrm{frz},V_\mathrm{frz}^\mathrm{high}$         | [p.u.]         | `Vfrz`, `Vfrzhigh`                 | Control freeze thresholds                        | Required                  |
$T_\mathrm{frz}$                                      | [s]            | `Tfrz`                             | Post-fault freeze duration                       | 0.0                       |
$V_\mathrm{ref}^{\min},V_\mathrm{ref}^{\max}$         | [p.u.]         | `Vrefmin`, `Vrefmax`               | Voltage reference limits                         | 0.95, 1.05                |
$Q_\mathrm{ref}^{\min},Q_\mathrm{ref}^{\max}$         | [p.u.]         | `Qrefmin`, `Qrefmax`               | Reactive-power reference limits                  | Required                  |
$R_{Q,\mathrm{ref}}^{\min},R_{Q,\mathrm{ref}}^{\max}$ | [p.u./s]       | `dqrefmin`, `dqrefmax`             | Q reference rate limits                          | −999.0, 999.0             |
$F^{\min},F^{\max}$                                   | [-]            | `pfmin`, `pfmax`                   | Signed power-factor bounds                       | −0.95, 0.95               |
$Q_\mathrm{pom}^{\min},Q_\mathrm{pom}^{\max}$         | [p.u.]         | `Qminpom`, `Qmaxpom`               | Reactive-power setpoint limits                   | −999.0, 999.0             |
$K_\mathrm{dq}$                                       | [p.u.]         | `Kdqdv`                            | Voltage-to-Q droop gain                          | 10.0                      |
$D_\mathrm{qv}$                                       | [p.u.]         | `Dbdqv`                            | Symmetric voltage deadband half-width            | 0.0                       |
$K_\mathrm{pqv},K_\mathrm{iqv}$                       | [p.u., p.u./s] | `Kpqv`, `Kiqv`                     | Outer voltage PI gains                           | Required for mode 4       |
$e_\mathrm{qv}^{\min},e_\mathrm{qv}^{\max}$           | [p.u.]         | `Eqvmin`, `Eqvmax`                 | Outer voltage error limits                       | −1.0, 1.0                 |
$T_\mathrm{qv}$                                       | [s]            | `Tqv`                              | Outer voltage PI output lag                      | 0.0                       |
$D_{Q,1},D_{Q,2}$                                     | [p.u.]         | `dbd1q`, `dbd2q`                   | Q error deadband                                 | 0.0, 0.0                  |
$D_{V,1},D_{V,2}$                                     | [p.u.]         | `dbd1v`, `dbd2v`                   | Voltage error deadband                           | 0.0, 0.0                  |
$e_Q^{\min},e_Q^{\max}$                               | [p.u.]         | `Qemin`, `Qemax`                   | Q error limits                                   | −1.0, 1.0                 |
$e_V^{\min},e_V^{\max}$                               | [p.u.]         | `Vemin`, `Vemax`                   | Voltage error limits                             | −1.0, 1.0                 |
$K_\mathrm{pq},K_\mathrm{iq}$                         | [p.u., p.u./s] | `Kpq`, `Kiq`                       | Main PI gains for Q error                        | Required                  |
$K_\mathrm{pv},K_\mathrm{iv}$                         | [p.u., p.u./s] | `Kpv`, `Kiv`                       | Main PI gains for voltage error                  | Required                  |
$Q_\mathrm{i}^{\min},Q_\mathrm{i}^{\max}$             | [p.u.]         | `Qimin`, `Qimax`                   | Reactive PI limits                               | Required with feedforward |
$Q^{\min},Q^{\max}$                                   | [p.u.]         | `Qmin`, `Qmax`                     | Reactive command limits                          | Required                  |
$V^{\min},V^{\max}$                                   | [p.u.]         | `Vmin`, `Vmax`                     | Voltage command limits                           | 0.9, 1.1                  |
$R_Q^{\min},R_Q^{\max}$                               | [p.u./s]       | `Qrmin`, `Qrmax`                   | Reactive command rate limits                     | −999.0, 999.0             |
$R_V^{\min},R_V^{\max}$                               | [p.u./s]       | `Vrmin`, `Vrmax`                   | Voltage command rate limits                      | −999.0, 999.0             |
$T_\mathrm{fv}$                                       | [s]            | `Tfv`                              | Reactive command lag                             | 0.05                      |
$T_\mathrm{frq}$                                      | [s]            | `Tfrq`                             | Frequency measurement time constant              | 0.02                      |
$f^{\min},f^{\max}$                                   | [p.u.]         | `frmin`, `frmax`                   | Measured frequency limits                        | Required                  |
$D_1^f,D_2^f,D_3^f,D_4^f$                             | [p.u.]         | `fdbd1`, `fdbd2`, `fdbd3`, `fdbd4` | Primary and secondary deadbands                  | Required                  |
$\Delta f_1^{\min},\Delta f_1^{\max}$                 | [p.u.]         | `dfmin`, `dfmax`                   | Primary frequency error limits                   | Required                  |
$\Delta f_2^{\min},\Delta f_2^{\max}$                 | [p.u.]         | `dfmin1`, `dfmax1`                 | Secondary frequency error limits                 | Required                  |
$D_{\mathrm{dn},1},D_{\mathrm{up},1}$                 | [p.u./p.u.]    | `Ddn`, `Dup`                       | Primary over- and underfrequency gains           | Required                  |
$D_{\mathrm{dn},2},D_{\mathrm{up},2}$                 | [p.u./p.u.]    | `Ddn1`, `Dup1`                     | Secondary over- and underfrequency gains         | Required                  |
$T_1^f,T_2^f$                                         | [s]            | `Tpfr`, `Tsfr`                     | Primary and secondary response lags              | 0.0, 0.0                  |
$R_{P,\mathrm{ref}}^{\min},R_{P,\mathrm{ref}}^{\max}$ | [p.u./s]       | `dprmin`, `dprmax`                 | Plant reference rate limits                      | −999.0, 999.0             |
$P_\mathrm{ref}^{\min},P_\mathrm{ref}^{\max}$         | [p.u.]         | `Prefmin`, `Prefmax`               | Total active-power setpoint limits               | 0.0, 1.0                  |
$e_P^{\min},e_P^{\max}$                               | [p.u.]         | `femin`, `femax`                   | Active-power error limits                        | −1.0, 1.0                 |
$K_\mathrm{pg},K_\mathrm{ig}$                         | [p.u., p.u./s] | `Kpg`, `Kig`                       | Active-power PI gains                            | Required                  |
$P_\mathrm{i}^{\min},P_\mathrm{i}^{\max}$             | [p.u.]         | `Pimin`, `Pimax`                   | Active PI limits                                 | Required with feedforward |
$P^{\min},P^{\max}$                                   | [p.u.]         | `Pmin`, `Pmax`                     | Active command limits                            | 0.0, 1.0                  |
$R_P^{\min},R_P^{\max}$                               | [p.u./s]       | `Prmin`, `Prmax`                   | Active command rate limits                       | −999.0, 999.0             |
$T_\mathrm{lag}$                                      | [s]            | `Tlag`                             | Active command lag                               | 0.05                      |
$R_\mathrm{loss},X_\mathrm{loss}$                     | [p.u.]         | `Rloss`, `Xloss`                   | Loss coefficients                                | 0.0, 0.0                  |
$S_i$                                                 | [MVA]          | `mva1`, `…`                        | Unit rating                                      | Required                  | $i=1,\ldots,n$
$K_{z,i},K_{w,i}$                                     | [-]            | `Kz1`, `Kw1`, `…`                  | Unit P and Q participation factors               | 1.0, 1.0                  |
$T_{z,i},T_{w,i}$                                     | [s]            | `Tz1`, `Tw1`, `…`                  | Unit P and Q command lags                        | 0.0, 0.0                  |

### Parameter Validation

All parameters must be finite. Require nonnegative time constants and gains,
ordered limits, deadbands containing zero, and rate limits spanning zero.

```math
\begin{aligned}
  S^\mathrm{base}&\ge 0,\qquad S_i>0,\qquad 1\le n\le 50 \\
  s_\mathrm{ref}&\in\{0,1,2,3,4\},\qquad V_\mathrm{frz}<V_\mathrm{frz}^\mathrm{high} \\
  -1&\le F^{\min}<0<F^{\max}\le 1,\qquad D_\mathrm{qv}\ge 0 \\
  0&\le K_{z,i},K_{w,i}\le 1
\end{aligned}
```

Active feedforward requires $s_\mathrm{pfb}=1$ and $K_\mathrm{ig}>0$.
Without feedback and integral action, set $s_\mathrm{set}=0$.
Voltage commands require a nonzero main integral gain. Mode 3 requires
$K_\mathrm{dq}>0$. Mode 2 requires $0<|F^\mathrm{ref}|\le 1$.

### Model Derived Parameters

Let $\mathcal{I}=\{i\mid s_i=1\}$ be the set of online units.
Require positive denominators.
Use $\epsilon_T=10^{-3}\ \mathrm{s}$ as in [REPCA](../REPCA/README.md#model-derived-parameters).
Raise filter and command lag time constants below $\epsilon_T$ to that floor.

```math
\begin{aligned}
  S_\mathrm{plant} &=
  \begin{cases}
    S^\mathrm{base} & S^\mathrm{base}>0 \\
    \sum_{i\in\mathcal{I}} S_i & S^\mathrm{base}=0
  \end{cases} \\
  k_\mathrm{base} &= S^\mathrm{sys}/S_\mathrm{plant} \\
  a_{j,i} &= \dfrac{K_{j,i}S_i}{\sum_{l\in\mathcal{I}}K_{j,l}S_l},\quad j\in\{z,w\} \\
  (K_\mathrm{p},K_\mathrm{i},b) &=
    \begin{cases}
      (K_\mathrm{pv},K_\mathrm{iv},V) & s_\mathrm{ref}=1 \\
      (K_\mathrm{pq},K_\mathrm{iq},Q) & \text{otherwise}
    \end{cases}
\end{aligned}
```

Use the $b$ deadband and error limits. Let $X$ select $Q$ command limits
for $s_\mathrm{v}=0$ and $V$ limits otherwise. Set $K_{w,i}=1$ for voltage
commands. Disable reactive feedforward for voltage commands, mode 1, or
$K_\mathrm{i}=0$. In these cases or for $K_\mathrm{ig}=0$ set both loss
coefficients to zero. Without feedforward, use the corresponding command
limits for the PI. Use voltage limits for the voltage-output PI.

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|---------------------------------------
`bus`     | Bus    | Known | Regulated bus voltage
`ir`      | Input  | Known | Branch-current real component
`ii`      | Input  | Known | Branch-current imaginary component
`p`       | Input  | Known | Branch active power
`q`       | Input  | Known | Branch reactive power
`freq`    | Input  | Known | Absolute frequency
`vaux`    | Input  | Known | Auxiliary voltage
`paux`    | Input  | Known | Auxiliary active power
`vref`    | Input  | Known | Voltage reference
`qref`    | Input  | Known | Reactive-power reference
`pfref`   | Input  | Known | Signed power-factor reference
`pref`    | Input  | Known | Plant active-power reference
`freqref` | Input  | Known | Absolute frequency reference
`online`  | Input  | Known | Unit status, 1 online and 0 offline
`pext`    | Output | Known | Unit active-power command
`qext`    | Output | Known | Unit reactive-power or voltage command

For multiple units, number `online`, `pext`, and `qext` from 1 through $n$.
Supply all three values for every configured unit, including offline units.
Power and current signals use the system base. Positive branch power flows
toward the grid. [Appendix A](#appendix-a-shunt-switching) defines the shunt ports.

## Model Variables

### Internal Variables

#### Differential

Symbol                                    | Units  | Description                                | Note
------------------------------------------|--------|--------------------------------------------|---------------------
$V^\mathrm{ldc},V^\mathrm{meas}$          | [p.u.] | Filtered line-drop and regulated voltage   |
$V^\mathrm{droop}$                        | [p.u.] | Filtered reactive droop                    |
$P^\mathrm{meas},Q^\mathrm{meas}$         | [p.u.] | Measured branch powers                     | Plant base
$f^\mathrm{meas}$                         | [p.u.] | Filtered frequency                         |
$P_1^f,P_2^f$                             | [p.u.] | Primary and secondary frequency response   | Plant base
$P^\mathrm{lim},Q^\mathrm{lim}$           | [p.u.] | Rate-limited references                    | Plant base
$x_\mathrm{qv}^\mathrm{PI},Q^\mathrm{qv}$ | [p.u.] | Outer voltage controller state and output  |
$x_Q^\mathrm{PI},x_P^\mathrm{PI}$         | [p.u.] | Main reactive and active controller states |
$X^\mathrm{cmd},P^\mathrm{cmd}$           | [p.u.] | Filtered plant commands                    |
$Q_i^\mathrm{ext},P_i^\mathrm{ext}$       | [p.u.] | Unit commands                              | Power on system base

#### Algebraic

Symbol                          | Units  | Description                                   | Note
--------------------------------|--------|-----------------------------------------------|-----------
$V^\mathrm{ctrl}$               | [p.u.] | Compensated voltage                           |
$P^\mathrm{set},Q^\mathrm{set}$ | [p.u.] | Plant setpoints                               | Plant base
$e_\mathrm{qv},e_Q,e_P$         | [p.u.] | Outer, reactive, and active controller errors |
$s_\mathrm{frz}$                | [-]    | Control freeze indication                     |

### External Variables

#### Differential

None.

#### Algebraic

Symbol                          | Units  | Description                           | Note
--------------------------------|--------|---------------------------------------|-------------------------------
$V_r,V_i$                       | [p.u.] | Regulated bus voltage components      | Bus input
$I_r,I_i$                       | [p.u.] | Measurement branch current            | Signal ports `ir`, `ii`
$P,Q$                           | [p.u.] | Measurement branch power              | Signal ports `p`, `q`
$f,f^\mathrm{ref}$              | [p.u.] | Frequency and reference               | Signal ports `freq`, `freqref`
$V^\mathrm{aux},P^\mathrm{aux}$ | [p.u.] | Auxiliary signals                     | Signal ports `vaux`, `paux`
$V^\mathrm{ref},Q^\mathrm{ref}$ | [p.u.] | Voltage and reactive-power references | Signal ports `vref`, `qref`
$F^\mathrm{ref}$                | [-]    | Signed power-factor reference         | Signal port `pfref`
$P_\mathrm{plant}^\mathrm{ref}$ | [p.u.] | Plant active-power reference          | Signal port `pref`
$s_i$                           | [-]    | Unit in-service status                | Signal port `online`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`aslew`](../REECB/README.md#appendix-a-aslew).

Let $k=k_\mathrm{base}$ and $g=1-s_\mathrm{frz}$.
For a bound pair $Y$, define

```math
\begin{aligned}
  C_Y(x)&=\text{clamp}(x;Y^{\min},Y^{\max}) \\
  A_Y(x,r)&=\text{antiwindup}(x,r;Y^{\min},Y^{\max}) \\
  L_Y(r)&=\text{aslew}(r;Y^{\min},Y^{\max})
\end{aligned}
```

For $j=1,2$, the frequency response uses

```math
\begin{aligned}
  [x]_+ &= \tfrac{1}{2}(x+|x|) \\
  \Delta f &= f^\mathrm{ref}-f^\mathrm{meas} \\
  b_j &= [\Delta f-D_{2j}^f]_+-[D_{2j-1}^f-\Delta f]_+ \\
  e_j^f &= \min(\Delta f_j^{\max},\max(\Delta f_j^{\min},b_j)) \\
  d_j &= D_{\mathrm{up},j}[e_j^f]_+-D_{\mathrm{dn},j}[-e_j^f]_+
\end{aligned}
```

For readability, define

```math
\begin{aligned}
  V &= \sqrt{V_r^2+V_i^2},\qquad V_c=|V_r+\mathrm{j}V_i-(R_c+\mathrm{j}X_c)k(I_r+\mathrm{j}I_i)| \\
  e &= C_{V_\mathrm{ref}}(V^\mathrm{ref})+V^\mathrm{aux}-V^\mathrm{ctrl} \\
  e^\mathrm{reg} &= C_{V_\mathrm{ref}}(V^\mathrm{ref})+V^\mathrm{aux}-V^\mathrm{meas} \\
  P^\mathrm{fb} &= (1-s_\mathrm{set})P^\mathrm{meas}+s_\mathrm{set}P^\mathrm{set} \\
  h(F)&=\tan(\arccos F),\qquad
  h^\mathrm{ref}=\text{clamp}(h(F^\mathrm{ref});h(F^{\min}),h(F^{\max})) \\
  Q^\mathrm{droop} &= K_\mathrm{dq}\,\text{deadband2}(e^\mathrm{reg};-D_\mathrm{qv},D_\mathrm{qv}) \\
  U^\mathrm{loss} &= (P^\mathrm{set})^2+(Q^\mathrm{set})^2 \\
  y_\mathrm{qv} &= C_{Q_\mathrm{pom}}(x_\mathrm{qv}^\mathrm{PI}+K_\mathrm{pqv}e_\mathrm{qv}) \\
  y_Q &= C_{X_\mathrm{i}}(x_Q^\mathrm{PI}+K_\mathrm{p}e_Q) \\
  y_P &= C_{P_\mathrm{i}}(x_P^\mathrm{PI}+K_\mathrm{pg}e_P) \\
  u_Q &= C_X(y_Q+s_\mathrm{qff}Q^\mathrm{set}+X_\mathrm{loss}U^\mathrm{loss}) \\
  u_P &= C_P(y_P+s_\mathrm{pff}P^\mathrm{set}+R_\mathrm{loss}U^\mathrm{loss})
\end{aligned}
```

Here $X_\mathrm{i}$ selects $Q_\mathrm{i}$ or $V$ limits. A zero integral
gain holds the corresponding state at zero. Outside mode 4, hold the outer
PI and its lag at zero.

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot V^\mathrm{ldc}+\dfrac{V_c-V^\mathrm{ldc}}{T_\mathrm{fltr}} \\
  0 &= -\dot V^\mathrm{meas}+\dfrac{V-V^\mathrm{meas}}{T_\mathrm{fltr}} \\
  0 &= -\dot V^\mathrm{droop}+\dfrac{K_c kQ-V^\mathrm{droop}}{T_c} \\
  0 &= -\dot P^\mathrm{meas}+\dfrac{kP-P^\mathrm{meas}}{T_\mathrm{p}} \\
  0 &= -\dot Q^\mathrm{meas}+\dfrac{kQ-Q^\mathrm{meas}}{T_\mathrm{q}} \\
  0 &= -\dot f^\mathrm{meas}+\dfrac{C_f(f)-f^\mathrm{meas}}{T_\mathrm{frq}} \\
  0 &= -\dot P_j^f+\dfrac{d_j-P_j^f}{T_j^f},\quad j=1,2 \\
  0 &= -\dot P^\mathrm{lim}+L_{R_{P,\mathrm{ref}}}\!\left(\dfrac{kP_\mathrm{plant}^\mathrm{ref}-P^\mathrm{lim}}{\epsilon_T}\right) \\
  0 &= -\dot Q^\mathrm{lim}+L_{R_{Q,\mathrm{ref}}}\!\left(\dfrac{C_{Q_\mathrm{ref}}(kQ^\mathrm{ref})-Q^\mathrm{lim}}{\epsilon_T}\right)
\end{aligned}
```

```math
\begin{aligned}
  0 &= -\dot x_\mathrm{qv}^\mathrm{PI}+g A_{Q_\mathrm{pom}}(x_\mathrm{qv}^\mathrm{PI},K_\mathrm{iqv}e_\mathrm{qv}) \\
  0 &= -\dot Q^\mathrm{qv}+g\dfrac{y_\mathrm{qv}-Q^\mathrm{qv}}{T_\mathrm{qv}} \\
  0 &= -\dot x_Q^\mathrm{PI}+g A_{X_\mathrm{i}}(x_Q^\mathrm{PI},K_\mathrm{i}e_Q) \\
  0 &= -\dot x_P^\mathrm{PI}+g A_{P_\mathrm{i}}(x_P^\mathrm{PI},K_\mathrm{ig}e_P) \\
  0 &= -\dot X^\mathrm{cmd}+g L_{R_X}\!\left(\dfrac{u_Q-X^\mathrm{cmd}}{T_\mathrm{fv}}\right) \\
  0 &= -\dot P^\mathrm{cmd}+g L_{R_P}\!\left(\dfrac{u_P-P^\mathrm{cmd}}{T_\mathrm{lag}}\right)
\end{aligned}
```

Let $\bar P,\bar X$ and $\bar P_i,\bar X_i$ denote the initial plant and
unit commands. Hold both command states constant for offline units.
For each online unit,

```math
\begin{aligned}
  0 &= -\dot Q_i^\mathrm{ext}+\dfrac{\bar X_i+
    \left(s_\mathrm{v}+(1-s_\mathrm{v})a_{w,i}/k\right)(X^\mathrm{cmd}-\bar X)-Q_i^\mathrm{ext}}{T_{w,i}} \\
  0 &= -\dot P_i^\mathrm{ext}+\dfrac{\bar P_i+a_{z,i}(P^\mathrm{cmd}-\bar P)/k-P_i^\mathrm{ext}}{T_{z,i}}
\end{aligned}
```

#### Algebraic

Set $b_\mathrm{frz}(t)=1$ when $V^\mathrm{meas}$ leaves
$[V_\mathrm{frz},V_\mathrm{frz}^\mathrm{high}]$. Clear it after uninterrupted
recovery for $T_\mathrm{frz}$. Each new excursion restarts the delay.

```math
\begin{aligned}
  0 &= -V^\mathrm{ctrl}+s_\mathrm{comp}V^\mathrm{ldc}
    +(1-s_\mathrm{comp})(V^\mathrm{meas}+V^\mathrm{droop}) \\
  0 &= -P^\mathrm{set}+C_{P_\mathrm{ref}}\!\left(P^\mathrm{lim}+kP^\mathrm{aux}
    +s_\mathrm{freq}P_1^f+s_\mathrm{sfr}P_2^f\right) \\
  0 &= -Q^\mathrm{set}+\begin{cases}
    C_{Q_\mathrm{pom}}(Q^\mathrm{lim}) & s_\mathrm{ref}=0 \\
    0 & s_\mathrm{ref}=1 \\
    C_{Q_\mathrm{pom}}(|P^\mathrm{fb}|h^\mathrm{ref}) & s_\mathrm{ref}=2 \\
    C_{Q_\mathrm{pom}}(Q^\mathrm{droop}) & s_\mathrm{ref}=3 \\
    Q^\mathrm{qv} & s_\mathrm{ref}=4
  \end{cases} \\
  0 &= -e_\mathrm{qv}+C_{e_\mathrm{qv}}(e^\mathrm{reg}) \\
  0 &= -e_Q+C_{e_b}\!\left(\text{deadband2}(e^\mathrm{raw};D_{b,1},D_{b,2})\right) \\
  0 &= -e_P+C_{e_P}(P^\mathrm{set}-s_\mathrm{pfb}P^\mathrm{meas}) \\
  0 &= -s_\mathrm{frz}+b_\mathrm{frz}(t)
\end{aligned}
```

Here $e^\mathrm{raw}=e$ in mode 1 and $Q^\mathrm{set}-Q^\mathrm{meas}$ otherwise.

### External Equations

None.

## Initialization

### Input Initialization

Use the supplied unit commands for $\bar P_i,\bar X_i$. For $s_\mathrm{v}=1$,
supply the mean terminal voltage magnitude $\bar V_T$ of the online units
in the device state (`vtavg` in per unit).

```math
\begin{aligned}
  \bar P &\leftarrow k\sum_{i\in\mathcal{I}}\bar P_i \\
  \bar X &\leftarrow\begin{cases}
    k\sum_{i\in\mathcal{I}}\bar X_i & s_\mathrm{v}=0 \\
    \bar V_T & s_\mathrm{v}=1
  \end{cases}
\end{aligned}
```

### Internal Initialization

Initialize unfrozen with no pending delay. Set the measurement filters to
their steady inputs and evaluate both droop responses using $f^\mathrm{ref}$.

```math
\begin{aligned}
  V^\mathrm{ldc},V^\mathrm{meas},V^\mathrm{droop} &\leftarrow V_c,V,K_c kQ \\
  P^\mathrm{meas},Q^\mathrm{meas} &\leftarrow kP,kQ \\
  f^\mathrm{meas} &\leftarrow C_f(f),\qquad P_j^f\leftarrow d_j,\quad j=1,2 \\
  P^\mathrm{lim},Q^\mathrm{lim} &\leftarrow kP_\mathrm{plant}^\mathrm{ref},C_{Q_\mathrm{ref}}(kQ^\mathrm{ref}) \\
  P^\mathrm{cmd},X^\mathrm{cmd} &\leftarrow \bar P,\bar X
\end{aligned}
```

For $s_\mathrm{pf}=1$, use $|P^\mathrm{meas}|h(F^{\min,\max})$ as the
effective $Q_\mathrm{pom}$ limits. Mode 2 falls back to mode 0 when
$|P^\mathrm{meas}|<0.01$. Evaluate setpoints and errors from the supplied
references. In mode 4, solve for $Q^\mathrm{qv}=Q^\mathrm{set}$ with both
loops at equilibrium.

Use [`iclamp`](../../../../CommonMath.md#inverse-clamp) for $C_Y^{-1}$.
Apply the following inversions only to enabled PI loops with nonzero
integral gain. Set the other integrator states to zero.

```math
\begin{aligned}
  x_\mathrm{qv}^\mathrm{PI} &\leftarrow C_{Q_\mathrm{pom}}^{-1}(Q^\mathrm{qv})-K_\mathrm{pqv}e_\mathrm{qv},\quad s_\mathrm{ref}=4 \\
  y_Q &\leftarrow C_X^{-1}(\bar X)-s_\mathrm{qff}Q^\mathrm{set}-X_\mathrm{loss}U^\mathrm{loss} \\
  y_P &\leftarrow C_P^{-1}(\bar P)-s_\mathrm{pff}P^\mathrm{set}-R_\mathrm{loss}U^\mathrm{loss} \\
  x_Q^\mathrm{PI} &\leftarrow C_{X_\mathrm{i}}^{-1}(y_Q)-K_\mathrm{p}e_Q \\
  x_P^\mathrm{PI} &\leftarrow C_{P_\mathrm{i}}^{-1}(y_P)-K_\mathrm{pg}e_P
\end{aligned}
```

Reject infeasible inverses or nonzero residuals at zero derivatives.

## Monitors

Monitor | Units  | Description                            | Note
--------|--------|----------------------------------------|------------------------------------------
`pext`  | [p.u.] | Unit active-power command              | $P_i^\mathrm{ext}$ (system base)
`qext`  | [p.u.] | Unit reactive-power or voltage command | $Q_i^\mathrm{ext}$ (power on system base)
`vmeas` | [p.u.] | Filtered regulated voltage             | $V^\mathrm{meas}$
`pmeas` | [p.u.] | Filtered branch active power           | $P^\mathrm{meas}$ (plant base)
`qmeas` | [p.u.] | Filtered branch reactive power         | $Q^\mathrm{meas}$ (plant base)
`frz`   | [-]    | Control freeze indication              | $s_\mathrm{frz}$

Number `pext` and `qext` as for the signal ports.

## Appendix A: Shunt Switching

[WECC REPC_C, Figure 8](https://www.wecc.org/sites/default/files/documents/products/2024/Memo_RES_Modeling_Updates_021623_Rev27b.pdf#page=21)
uses total inverter reactive power upstream of the shunts.

Symbol                                      | Units     | JSON                 | Description              | Typical Value | Note
--------------------------------------------|-----------|----------------------|--------------------------|---------------|-----
$n_\mathrm{sh}$                             | [integer] | `nshunt`             | Number of shunts         | 0             | 0 to 50
$s_{r,i}$                                   | [boolean] | `reactor1`, `…`      | Shunt type               | `false`       | `true` = reactor, `false` = capacitor
$Q_{\mathrm{dn},1},Q_{\mathrm{dn},2}$       | [Mvar]    | `Qdn1`, `Qdn2`       | Inductive thresholds     | Required      |
$Q_{\mathrm{up},1},Q_{\mathrm{up},2}$       | [Mvar]    | `Qup1`, `Qup2`       | Capacitive thresholds    | Required      |
$T_{\mathrm{delay},1},T_{\mathrm{delay},2}$ | [s]       | `Tdelay1`, `Tdelay2` | Stage delays             | Required      |
$T_\mathrm{brk}$                            | [s]       | `Tmssbrk`            | Breaker delay            | 0.05          |
$T_\mathrm{out}$                            | [s]       | `Tout`               | Capacitor discharge time | 120.0         |

Name     | Port   | Init  | Description
---------|--------|-------|--------------------------------------------------
`qinv`   | Input  | Known | Total inverter reactive power on system base
`shunt1` | Output | Known | Shunt status command, numbered by switching order

For `nshunt` > 0, supply `qinv` and one binary command per
configured shunt (`shunt1`, `shunt2`, …). Start with no pending operations
or active timers. Require nonnegative delays and
$Q_{\mathrm{dn},2}<Q_{\mathrm{dn},1}<0<Q_{\mathrm{up},1}<Q_{\mathrm{up},2}$.
Compare $S^\mathrm{sys}Q^\mathrm{inv}$ with the thresholds. After a continuous
stage violation for $T_{\mathrm{delay},j}$, issue one operation with delay
$T_\mathrm{brk}$ and restart timing. Stage 2 takes precedence.

- Above $Q_{\mathrm{up},j}$, open a reactor first, otherwise close an available capacitor.
- Below $Q_{\mathrm{dn},j}$, open a capacitor first, otherwise close an available reactor.

An opened capacitor remains unavailable for $T_\mathrm{out}$.
