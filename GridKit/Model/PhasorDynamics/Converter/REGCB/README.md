# REGCB

REGCB represents a renewable generator/converter as a voltage source behind
an impedance.

## Block Diagram

![REGCB generator/converter block diagram](../../../../../docs/Figures/PhasorDynamics_REGCB_Diagram.png)

Figure 1: REGCB generator/converter model. Figure courtesy of
[PowerWorld](https://www.powerworld.com/WebHelp/Content/TransientModels_PDF/Generator/Machine/Machine%20Model%20REGC_B.pdf).

## Model Parameters

Symbol                  | Units     | JSON             | Description                                 | Typical Value | Note
------------------------|-----------|------------------|---------------------------------------------|---------------|----------------------------------
$S^\mathrm{base}$       | [MVA]     | `mva`            | Converter power base                        | Required      |
$T_\mathrm{g}$          | [s]       | `Tg`             | Current-control lag time constant           | 0.02          |
$T_M$                   | [s]       | `TM`             | Terminal voltage filter time constant       | 0.02          | Source label `Tfltr`
$T_\mathrm{e}$          | [s]       | `Te`             | Internal voltage lag time constant          | 0.01          |
$R_q^{\min},R_q^{\max}$ | [p.u./s]  | `Rqmin`, `Rqmax` | Reactive-current recovery rate limits       | −999.0, 999.0 |
$R_p^{\max}$            | [p.u./s]  | `Rpmax`          | Active-current or power recovery rate limit | 10.0          | Source label `rrpwr`
$s_R$                   | [boolean] | `RateFlag`       | Rate selector                               | `false`       | `false` = current, `true` = power
$R_\mathrm{e}$          | [p.u.]    | `Re`             | Source resistance                           | 0.0           | Component base
$X_\mathrm{e}$          | [p.u.]    | `Xe`             | Source reactance                            | 0.1           | Component base
$I^{\max}$              | [p.u.]    | `Imax`           | Terminal current limit                      | 1.2           | Component base
$s_\mathrm{pq}$         | [boolean] | `Pqflag`         | Current priority                            | `false`       | `false` = Q, `true` = P

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base},T_\mathrm{g},I^{\max},X_\mathrm{e} &> 0 \\
  T_M,T_\mathrm{e},R_\mathrm{e},R_p^{\max} &\ge 0 \\
  R_q^{\min} &\le 0 \le R_q^{\max}
\end{aligned}
```

### Model Derived Parameters

Use $\epsilon_T=10^{-3}\ \mathrm{s}$ as in [REECB](../../Controller/REECB/README.md#model-derived-parameters).

```math
\begin{aligned}
  T_j &\leftarrow \max(T_j,\epsilon_T),\quad j\in\{\mathrm{g},M,\mathrm{e}\} \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  G &= \dfrac{R_\mathrm{e}}{R_\mathrm{e}^2+X_\mathrm{e}^2},\qquad
  B = \dfrac{-X_\mathrm{e}}{R_\mathrm{e}^2+X_\mathrm{e}^2}
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|-------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`ipcmd`   | Input  | Known | Active-current command
`iqcmd`   | Input  | Known | Reactive-current command
`block`   | Input  | Known | Converter blocking signal
`ir`      | Output | Known | Terminal-current real component
`ii`      | Output | Known | Terminal-current imaginary component
`pbranch` | Output | Known | Terminal active power
`qbranch` | Output | Known | Terminal reactive power

All current and power signals use the system base.

## Model Variables

### Internal Variables

#### Differential

Symbol    | Units  | Description                 | Note
----------|--------|-----------------------------|-------------------------
$I_q$     | [p.u.] | Reactive-current state      | State 1 in Fig. 1
$x_p$     | [p.u.] | Active current or power     | State 2 in Fig. 1
$V_M$     | [p.u.] | Filtered terminal voltage   | State 3 in Fig. 1
$E_q,E_d$ | [p.u.] | Internal voltage components | States 4 and 5 in Fig. 1

#### Algebraic

Symbol                        | Units  | Description                                 | Note
------------------------------|--------|---------------------------------------------|---------------
$V_T$                         | [p.u.] | Terminal voltage magnitude                  |
$I_p$                         | [p.u.] | Active current before the network interface | Component base
$I_r,I_i$                     | [p.u.] | Terminal current components                 | System base
$P^\mathrm{br},Q^\mathrm{br}$ | [p.u.] | Terminal active and reactive power          | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol                              | Units  | Description                 | Note
------------------------------------|--------|-----------------------------|--------------------------------------------
$V_r,V_i$                           | [p.u.] | Terminal voltage components | Bus input
$I_p^\mathrm{cmd},I_q^\mathrm{cmd}$ | [p.u.] | Current commands            | Signal ports `ipcmd`, `iqcmd` (system base)
$s_\mathrm{blk}$                    | [-]    | Converter blocking signal   | Signal port `block`

## Model Equations

The $d$-axis follows the terminal voltage. Positive $I_q$ supplies reactive
power. The continuous-time command uses $V_T$ for $V_\mathrm{last}$ in Fig. 1.
Active recovery follows [`rrpwr`](../REGCA/README.md#appendix-a-rrpwr).

```math
\begin{aligned}
  a &= 1-s_R+s_R\,\text{max}(V_M,0.01) \\
  f_q &= \dfrac{k_\mathrm{base}I_q^\mathrm{cmd}-I_q}{T_\mathrm{g}} \\
  f_p &= \dfrac{a k_\mathrm{base}I_p^\mathrm{cmd}-x_p}{T_\mathrm{g}} \\
  E_d^\mathrm{cmd} &= V_T+R_\mathrm{e}I_p+X_\mathrm{e}I_q \\
  E_q^\mathrm{cmd} &= X_\mathrm{e}I_p-R_\mathrm{e}I_q
\end{aligned}
```

The initial sign $s_q$ of $Q^\mathrm{br}$ selects the reactive recovery limit.

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot I_q+
    \begin{cases}
      \text{min}(f_q,R_q^{\max}) & s_q>0,\ R_q^{\max}>0 \\
      \text{max}(f_q,R_q^{\min}) & s_q<0,\ R_q^{\min}<0 \\
      f_q & \text{otherwise}
    \end{cases} \\
  0 &= -\dot x_p+\text{rrpwr}(x_p,f_p;R_p^{\max}) \\
  0 &= -\dot V_M+\dfrac{V_T-V_M}{T_M} \\
  0 &= -\dot E_q+\dfrac{E_q^\mathrm{cmd}-E_q}{T_\mathrm{e}} \\
  0 &= -\dot E_d+\dfrac{E_d^\mathrm{cmd}-E_d}{T_\mathrm{e}}
\end{aligned}
```

#### Algebraic

Limit the priority component first. For $i_d^2+i_q^2\le (I^{\max})^2$,
retain both components.

```math
\begin{aligned}
  i_d &= G(E_d-V_T)-BE_q,\qquad i_q=B(E_d-V_T)+GE_q \\
  (h,\ell) &=
  \begin{cases}
    (i_d,i_q) & s_\mathrm{pq}=1 \\
    (i_q,i_d) & s_\mathrm{pq}=0
  \end{cases} \\
  h^\mathrm{lim} &= \operatorname{sgn}(h)\min(|h|,I^{\max}) \\
  L &= \sqrt{(I^{\max})^2-(h^\mathrm{lim})^2} \\
  \ell^\mathrm{lim} &= \operatorname{sgn}(\ell)\min(|\ell|,L) \\
  (i_d^\mathrm{lim},i_q^\mathrm{lim}) &= (1-s_\mathrm{blk})
  \begin{cases}
    (h^\mathrm{lim},\ell^\mathrm{lim}) & s_\mathrm{pq}=1 \\
    (\ell^\mathrm{lim},h^\mathrm{lim}) & s_\mathrm{pq}=0
  \end{cases}
\end{aligned}
```

Let $(c,s)=(V_r,V_i)/V_T$ for $V_T>0$. At zero voltage retain the last
defined terminal angle.

```math
\begin{aligned}
  0 &= -V_T^2+V_r^2+V_i^2 \\
  0 &= -a I_p+x_p \\
  0 &= -k_\mathrm{base} I_r+c i_d^\mathrm{lim}-s i_q^\mathrm{lim} \\
  0 &= -k_\mathrm{base} I_i+s i_d^\mathrm{lim}+c i_q^\mathrm{lim} \\
  0 &= -P^\mathrm{br}+V_r I_r+V_i I_i \\
  0 &= -Q^\mathrm{br}+V_i I_r-V_r I_i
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

Require $s_\mathrm{blk}=0$, $V_T>0$, and
$k_\mathrm{base}\sqrt{I_r^2+I_i^2}\le I^{\max}$.
The supplied powers and commands must satisfy

```math
\begin{aligned}
  V_T &\leftarrow \sqrt{V_r^2+V_i^2} \\
  P^\mathrm{br} &= V_r I_r+V_i I_i \\
  Q^\mathrm{br} &= V_i I_r-V_r I_i \\
  I_p^\mathrm{cmd} &= P^\mathrm{br}/V_T,\qquad I_q^\mathrm{cmd}=Q^\mathrm{br}/V_T
\end{aligned}
```

Initialize the filters and internal voltage at zero derivatives.

```math
\begin{aligned}
  V_M &\leftarrow V_T,\qquad s_q\leftarrow \operatorname{sgn}(Q^\mathrm{br}) \\
  I_p &\leftarrow k_\mathrm{base}I_p^\mathrm{cmd},\qquad I_q\leftarrow k_\mathrm{base}I_q^\mathrm{cmd} \\
  x_p &\leftarrow aI_p \\
  E_d,E_q &\leftarrow E_d^\mathrm{cmd},E_q^\mathrm{cmd}
\end{aligned}
```

## Monitors

Monitor   | Units  | Description                          | Note
----------|--------|--------------------------------------|------------------------------
`ir`      | [p.u.] | Terminal-current real component      | $I_r$ (system base)
`ii`      | [p.u.] | Terminal-current imaginary component | $I_i$ (system base)
`pbranch` | [p.u.] | Terminal active power                | $P^\mathrm{br}$ (system base)
`qbranch` | [p.u.] | Terminal reactive power              | $Q^\mathrm{br}$ (system base)
`ed`      | [p.u.] | Internal voltage, direct axis        | $E_d$
`eq`      | [p.u.] | Internal voltage, quadrature axis    | $E_q$
