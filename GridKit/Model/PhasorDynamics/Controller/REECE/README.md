# REECE

REECE supplies active- and reactive-current commands to a renewable
generator/converter.

## Block Diagram

[WECC REEC_E, Figure 1](https://www.wecc.org/sites/default/files/documents/progress_report/2025/Memo_RES_Modeling_Updates_For_New_Plant_and_Electrical_Controls_072525.pdf#page=2).
[REEC_D, Section 3](https://www.wecc.org/sites/default/files/documents/products/2024/Memo_RES_Modeling_Updates_021623_Rev27b.pdf#page=8)
defines the current limits, holds, and blocking logic.

## Model Parameters

Symbol                                                | Units     | JSON                              | Description                                            | Typical Value    | Note
------------------------------------------------------|-----------|-----------------------------------|--------------------------------------------------------|------------------|--------------------------------------------------------
$S^\mathrm{base}$                                     | [MVA]     | `mva`                             | Converter power base                                   | Required         |
$s_\mathrm{comp}$                                     | [boolean] | `Vcmpflag`                        | Voltage compensation                                   | `false`          | `true` = current compensation, `false` = reactive droop
$s_\mathrm{pf}$                                       | [boolean] | `PfFlag`                          | Power-factor control                                   | `false`          |
$s_V$                                                 | [boolean] | `VFlag`                           | Voltage-reference selector                             | `true`           | `true` = Q controller, `false` = external voltage
$s_Q$                                                 | [integer] | `QFlag`                           | Reactive control mode                                  | 1                | 0 = current lag, 1 = voltage PI, 2 = Q PI
$s_\mathrm{pe}$                                       | [boolean] | `PEflag`                          | Local active-power PI control                          | `false`          |
$s_P$                                                 | [boolean] | `Pflag`                           | Multiply active-power reference by generator speed     | `false`          |
$s_\mathrm{pq},s_\mathrm{frt}$                        | [boolean] | `Pqflag`, `PqflagFRT`             | Normal and fault current priority                      | `false`, `false` | `true` = P, `false` = Q
$T_\mathrm{rv},T_\mathrm{r1}$                         | [s]       | `Trv`, `Tr1`                      | Terminal and compensated voltage filter time constants | 0.02, 0.02       |
$R_c,X_c$                                             | [p.u.]    | `Rc`, `Xc`                        | Compensation resistance and reactance                  | 0.0, 0.0         | Component base
$K_c$                                                 | [p.u.]    | `Kc`                              | Reactive droop gain                                    | 0.0              |
$V_\mathrm{dip},V_\mathrm{up}$                        | [p.u.]    | `Vdip`, `Vup`                     | Voltage-dip thresholds                                 | 0.85, 1.15       |
$V^\mathrm{ref},V^\mathrm{bias}$                      | [p.u.]    | `Vref0`, `Vref1`                  | Injection reference and voltage bias                   | $V_T$, 0.0       |
$D_1^\mathrm{db},D_2^\mathrm{db}$                     | [p.u.]    | `dbd1`, `dbd2`                    | Voltage-error deadband thresholds                      | 0.0, 0.0         |
$K_\mathrm{qv}$                                       | [p.u.]    | `kqv`                             | Reactive-current injection gain                        | 5.0              |
$I_{q,\mathrm{inj}}^{\min},I_{q,\mathrm{inj}}^{\max}$ | [p.u.]    | `Iql1`, `Iqh1`                    | Reactive-current injection limits                      | −1.1, 1.1        |
$I_q^\mathrm{frz}$                                    | [p.u.]    | `Iqfrz`                           | Post-dip reactive current                              | 0.0              |
$T_\mathrm{hld},T_\mathrm{hld2}$                      | [s]       | `Thld`, `Thld2`                   | Reactive and active current hold times                 | 0.0, 0.0         |
$T_\mathrm{p}$                                        | [s]       | `Tp`                              | Electrical-power filter time constant                  | 0.02             |
$Q_V^{\min},Q_V^{\max}$                               | [p.u.]    | `QVmin`, `QVmax`                  | Incoming Q or voltage limits                           | Required         |
$V^{\min},V^{\max}$                                   | [p.u.]    | `Vmin`, `Vmax`                    | Voltage-reference limits                               | 0.9, 1.1         |
$K_\mathrm{qp},K_\mathrm{vp},K_\mathrm{pp}$           | [p.u.]    | `Kqp`, `Kvp`, `Kpp`               | Q, voltage, and active-power proportional gains        | Required         |
$K_\mathrm{qi},K_\mathrm{vi},K_\mathrm{pi}$           | [p.u./s]  | `Kqi`, `Kvi`, `Kpi`               | Q, voltage, and active-power integral gains            | Required         |
$T_\mathrm{iq},T_\mathrm{pord}$                       | [s]       | `Tiq`, `Tpord`                    | Reactive-current and power-order lag time constants    | 0.02, 0.02       |
$R_P^{\min},R_P^{\max}$                               | [p.u./s]  | `dPmin`, `dPmax`                  | Active-power reference rate limits                     | −99.0, 99.0      |
$P^{\min},P^{\max}$                                   | [p.u.]    | `Pmin`, `Pmax`                    | Power-order limits                                     | 0.0, 1.0         |
$I^{\max}$                                            | [p.u.]    | `Imax`                            | Total converter current limit                          | 1.2              |
$K_\mathrm{e}$                                        | [-]       | `Ke`                              | Charging-current fraction                              | 0.0              | Zero for wind
$V_\mathrm{blk}^{\min},V_\mathrm{blk}^{\max}$         | [p.u.]    | `Vblkl`, `Vblkh`                  | Blocking thresholds                                    | Required         |
$T_\mathrm{blk}$                                      | [s]       | `Tblkdelay`                       | Unblocking delay                                       | 0.0              |
$V_{p,j},I_{p,j}$                                     | [p.u.]    | `Vp1`, `Ip1`, `…`, `Vp10`, `Ip10` | Active-current limit curve                             | Required         | $j=1,\ldots,10$
$V_{q,j},I_{q,j}$                                     | [p.u.]    | `Vq1`, `Iq1`, `…`, `Vq10`, `Iq10` | Reactive-current limit curve                           | Required         | $j=1,\ldots,10$

### Parameter Validation

```math
\begin{aligned}
  S^\mathrm{base},I^{\max} &> 0,\qquad 0\le K_\mathrm{e}\le 1,\qquad s_Q\in\{0,1,2\} \\
  T_\mathrm{rv},T_\mathrm{r1},T_\mathrm{p},T_\mathrm{iq},T_\mathrm{pord},T_\mathrm{hld2},T_\mathrm{blk} &\ge 0 \\
  V_\mathrm{dip} &< V_\mathrm{up},\qquad V_\mathrm{blk}^{\min}<V_\mathrm{blk}^{\max} \\
  D_1^\mathrm{db} &\le 0\le D_2^\mathrm{db},\qquad R_P^{\min}<0<R_P^{\max} \\
  K_\mathrm{qv},K_\mathrm{qp},K_\mathrm{vp},K_\mathrm{pp},K_\mathrm{qi},K_\mathrm{vi},K_\mathrm{pi} &\ge 0,\qquad K_\mathrm{pi}>0\ \text{if }s_\mathrm{pe}=1 \\
  y^{\min}&\le y^{\max},\quad y\in\{I_{q,\mathrm{inj}},Q_V,V,P\} \\
  0 &\le V_{a,1}<\cdots<V_{a,10},\quad a\in\{p,q\},\qquad I_{p,j}\ge 0
\end{aligned}
```

### Model Derived Parameters

Use $\epsilon_T=10^{-3}\ \mathrm{s}$ as in [REECB](../REECB/README.md#model-derived-parameters).
The limit curves use [`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  T_j &\leftarrow \max(T_j,\epsilon_T),\quad j\in\{\mathrm{rv},\mathrm{r1},\mathrm{p},\mathrm{iq},\mathrm{pord}\} \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  L_a(v) &= I_{a,1}+\sum_{j=1}^9\text{linseg}(v;V_{a,j},V_{a,j+1},I_{a,j+1}-I_{a,j}),\quad a\in\{p,q\}
\end{aligned}
```

## Model Ports

Name     | Port   | Init  | Description
---------|--------|-------|-------------------------------------
`bus`    | Bus    | Known | Terminal bus voltage
`ir`     | Input  | Known | Terminal-current real component
`ii`     | Input  | Known | Terminal-current imaginary component
`pe`     | Input  | Known | Electrical active power
`qgen`   | Input  | Known | Electrical reactive power
`speed`  | Input  | Known | Generator speed deviation
`paux`   | Input  | Known | Auxiliary active power
`qext`   | Input  | Known | Reactive-power or voltage reference
`pfaref` | Input  | Known | Power-factor angle reference
`pref`   | Input  | Known | Active-power reference
`iqcmd`  | Output | Known | Reactive-current command
`ipcmd`  | Output | Known | Active-current command
`pord`   | Output | Known | Active-power order
`dip`    | Output | Known | Voltage-dip indication
`block`  | Output | Known | Converter blocking signal

Power and current signals use the system base. With WTGTRQA set `Pflag` to `false`.

## Model Variables

### Internal Variables

#### Differential

Symbol                                            | Units  | Description                                    | Note
--------------------------------------------------|--------|------------------------------------------------|---------------
$V^\mathrm{meas},V^\mathrm{ctrl}$                 | [p.u.] | Filtered terminal and compensated voltages     |
$P^\mathrm{meas}$                                 | [p.u.] | Filtered electrical power                      | Component base
$x_Q^\mathrm{PI},x_V^\mathrm{PI},x_P^\mathrm{PI}$ | [p.u.] | Q, voltage, and active-power controller states |
$Q_V$                                             | [p.u.] | Reactive-current lag state                     | Component base
$P^\mathrm{lim},P^\mathrm{ord}$                   | [p.u.] | Rate-limited reference and power order         | Component base

#### Algebraic

Symbol                              | Units  | Description                                 | Note
------------------------------------|--------|---------------------------------------------|---------------
$V_T,V^\mathrm{comp}$               | [p.u.] | Terminal and compensated voltage magnitudes |
$s_\mathrm{dip},s_\mathrm{blk}$     | [-]    | Voltage-dip and blocking indications        |
$I_q^\mathrm{inj}$                  | [p.u.] | Reactive-current injection                  | Component base
$e_Q,e_V,e_P$                       | [p.u.] | Q, voltage, and active-power errors         |
$I_p^\mathrm{cmd},I_q^\mathrm{cmd}$ | [p.u.] | Current commands                            | System base
$P_\mathrm{sys}^\mathrm{ord}$        | [p.u.] | Active-power order                          | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol                          | Units  | Description                                | Note
--------------------------------|--------|--------------------------------------------|----------------------------
$V_r,V_i$                       | [p.u.] | Terminal voltage components                | Bus input
$I_r,I_i$                       | [p.u.] | Terminal current components                | Signal ports `ir`, `ii`
$P_\mathrm{e},Q^\mathrm{gen}$   | [p.u.] | Electrical power feedback                  | Signal ports `pe`, `qgen`
$\omega$                        | [p.u.] | Generator speed deviation                  | Signal port `speed`
$P^\mathrm{aux},P^\mathrm{ref}$ | [p.u.] | Auxiliary power and active-power reference | Signal ports `paux`, `pref`
$Q^\mathrm{ext}$                | [p.u.] | Reactive-power or voltage reference        | Signal port `qext`
$\phi^\mathrm{ref}$             | [rad]  | Power-factor angle reference               | Signal port `pfaref`

## Model Equations

Functions: [`clamp`](../../../../CommonMath.md#clamp), [`antiwindup`](../../../../CommonMath.md#antiwindup), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`aslew`](../REECB/README.md#appendix-a-aslew), [`sqrtramp`](../REECB/README.md#appendix-b-sqrtramp).

Let $k=k_\mathrm{base}$, $v=\text{max}(V^\mathrm{meas},0.01)$, and
$g=1-s_\mathrm{dip}$. Use $s_Q=1,\ s_V=0$ for direct voltage control.

```math
\begin{aligned}
  U &= \begin{cases}
    Q^\mathrm{ext} & s_Q=1,\ s_V=0 \\
    P^\mathrm{meas}\tan(\phi^\mathrm{ref}) & s_\mathrm{pf}=1 \\
    kQ^\mathrm{ext} & \text{otherwise}
  \end{cases} \\
  U^\mathrm{lim} &= \text{clamp}(U;Q_V^{\min},Q_V^{\max}) \\
  P^\mathrm{set} &= (1+s_P\omega)P^\mathrm{lim}
\end{aligned}
```

[Appendix A](#appendix-a-current-limits) defines the component-base limits.
For $j\in\{Q,V,P\}$, let $(\ell_j,u_j)$ be the controller limits.

```math
\begin{aligned}
  (\ell_Q,u_Q) &= \begin{cases}
    (I_q^{\min},I_q^{\max}) & s_Q=2 \\
    (V^{\min},V^{\max}) & \text{otherwise}
  \end{cases} \\
  (\ell_V,u_V) &= (I_q^{\min},I_q^{\max}),\qquad
  (\ell_P,u_P)=(P^{\min},P^{\max}) \\
  y_j &= \text{clamp}(x_j^\mathrm{PI}+K_{j,\mathrm{p}}e_j;\ell_j,u_j) \\
  f_j &= \text{antiwindup}(x_j^\mathrm{PI},K_{j,\mathrm{i}}e_j;\ell_j,u_j)
\end{aligned}
```

The gain pairs for $Q,V,P$ are $(K_\mathrm{qp},K_\mathrm{qi})$,
$(K_\mathrm{vp},K_\mathrm{vi})$, and $(K_\mathrm{pp},K_\mathrm{pi})$.
Enable $f_Q$ for $s_Q=2$ or $s_Q=s_V=1$, $f_V$ for $s_Q=1$, and $f_P$
for $s_\mathrm{pe}=1$. Set the other rates to zero. In cascaded control,
if the voltage integrator is blocked, suppress $f_Q$ in the same direction.

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot V^\mathrm{meas}+\dfrac{V_T-V^\mathrm{meas}}{T_\mathrm{rv}} \\
  0 &= -\dot V^\mathrm{ctrl}+\dfrac{V^\mathrm{comp}-V^\mathrm{ctrl}}{T_\mathrm{r1}} \\
  0 &= -\dot P^\mathrm{meas}+\dfrac{kP_\mathrm{e}-P^\mathrm{meas}}{T_\mathrm{p}} \\
  0 &= -\dot x_Q^\mathrm{PI}+g f_Q \\
  0 &= -\dot x_V^\mathrm{PI}+g f_V \\
  0 &= -\dot x_P^\mathrm{PI}+g f_P \\
  0 &= -\dot Q_V+g\,\dfrac{U^\mathrm{lim}/v-Q_V}{T_\mathrm{iq}} \\
  0 &= -\dot P^\mathrm{lim}+\text{aslew}\!\left(\dfrac{kP^\mathrm{ref}-P^\mathrm{lim}}{\epsilon_T};R_P^{\min},R_P^{\max}\right) \\
  0 &= -\dot P^\mathrm{ord}+g\,\text{antiwindup}\!\left(P^\mathrm{ord},
    \dfrac{s_\mathrm{pe}y_P+(1-s_\mathrm{pe})P^\mathrm{set}-P^\mathrm{ord}}{T_\mathrm{pord}};P^{\min},P^{\max}\right)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -V_T^2+V_r^2+V_i^2 \\
  0 &= -V^\mathrm{comp}+
    \begin{cases}
      |V_r+\mathrm{j}V_i-(R_c+\mathrm{j}X_c)k(I_r+\mathrm{j}I_i)| & s_\mathrm{comp}=1 \\
      V_T+K_c kQ^\mathrm{gen} & s_\mathrm{comp}=0
    \end{cases} \\
  0 &= -s_\mathrm{dip}+\begin{cases}
    1 & V^\mathrm{meas}<V_\mathrm{dip}\ \lor\ V^\mathrm{meas}>V_\mathrm{up} \\
    0 & \text{otherwise}
  \end{cases} \\
  0 &= -s_\mathrm{blk}+b(t) \\
  0 &= -I_q^\mathrm{inj}+\text{clamp}\!\left(K_\mathrm{qv}\text{deadband2}
    (V^\mathrm{ref}-V^\mathrm{meas};D_1^\mathrm{db},D_2^\mathrm{db});
    I_{q,\mathrm{inj}}^{\min},I_{q,\mathrm{inj}}^{\max}\right) \\
  0 &= -e_Q+U^\mathrm{lim}-kQ^\mathrm{gen} \\
  0 &= -e_V+s_V y_Q+(1-s_V)\text{clamp}(U^\mathrm{lim}+V^\mathrm{bias};V^{\min},V^{\max})-V^\mathrm{ctrl} \\
  0 &= -e_P+P^\mathrm{set}-P^\mathrm{meas} \\
  0 &= -kI_p^\mathrm{cmd}+i_p^\mathrm{hld} \\
  0 &= -kI_q^\mathrm{cmd}+\text{clamp}(i_q^\mathrm{hld};I_q^{\min},I_q^{\max}) \\
  0 &= -kP_\mathrm{sys}^\mathrm{ord}+P^\mathrm{ord}
\end{aligned}
```

### External Equations

None.

## Initialization

Require $s_\mathrm{dip}=s_\mathrm{blk}=0$ and $1+s_P\omega>0$. Start with
no holds or pending unblock. Evaluate voltage compensation from the supplied
measurements. Use $V_T$ for `Vref0` when the parameter is omitted.
Convert the supplied `pord` to component base for $P^\mathrm{ord}$.

```math
\begin{aligned}
  V_T &\leftarrow \sqrt{V_r^2+V_i^2} \\
  V^\mathrm{meas},V^\mathrm{ctrl} &\leftarrow V_T,V^\mathrm{comp} \\
  P^\mathrm{meas},P^\mathrm{lim} &\leftarrow kP_\mathrm{e},kP^\mathrm{ref} \\
  Q_V &\leftarrow U^\mathrm{lim}/v
\end{aligned}
```

Use the supplied commands for the current limits and the supplied references
for the errors. Recover enabled PI states with
[`iclamp`](../../../../CommonMath.md#inverse-clamp). Set bypassed states to zero.

```math
\begin{aligned}
  i_q^\mathrm{ctrl} &\leftarrow \text{iclamp}(kI_q^\mathrm{cmd};I_q^{\min},I_q^{\max})-I_q^\mathrm{inj},\quad s_Q\ne 0 \\
  y_Q &\leftarrow \begin{cases}
    V^\mathrm{ctrl} & s_Q=1,\ s_V=1 \\
    i_q^\mathrm{ctrl} & s_Q=2
  \end{cases} \\
  y_V &\leftarrow i_q^\mathrm{ctrl},\quad s_Q=1 \\
  y_P &\leftarrow P^\mathrm{ord},\quad s_\mathrm{pe}=1 \\
  x_j^\mathrm{PI} &\leftarrow \text{iclamp}(y_j;\ell_j,u_j)-K_{j,\mathrm{p}}e_j
\end{aligned}
```

Reject infeasible inverses or nonzero residuals at zero derivatives.

## Monitors

Monitor | Units  | Description               | Note
--------|--------|---------------------------|---------------------------------
`ipcmd` | [p.u.] | Active-current command    | $I_p^\mathrm{cmd}$ (system base)
`iqcmd` | [p.u.] | Reactive-current command  | $I_q^\mathrm{cmd}$ (system base)
`pord`  | [p.u.] | Active-power order        | $P_\mathrm{sys}^\mathrm{ord}$ (system base)
`vmeas` | [p.u.] | Filtered terminal voltage | $V^\mathrm{meas}$
`dip`   | [-]    | Voltage-dip indication    | $s_\mathrm{dip}$
`block` | [-]    | Converter blocking signal | $s_\mathrm{blk}$

## Appendix A: Current Limits

Let $s=(1-s_\mathrm{dip})s_\mathrm{pq}+s_\mathrm{dip}s_\mathrm{frt}$.
The priority current consumes capacity first.

```math
\begin{aligned}
  C(i) &= \text{sqrtramp}((I^{\max})^2-i^2) \\
  L_p^\mathrm{lim} &= \text{min}(L_p(V^\mathrm{meas}),C((1-s)kI_q^\mathrm{cmd})) \\
  L_q^\mathrm{lim} &= \text{min}(L_q(V^\mathrm{meas}),C(skI_p^\mathrm{cmd})) \\
  i_p &= (P^\mathrm{ord}+kP^\mathrm{aux})/v \\
  i_q &= I_q^\mathrm{inj}+\begin{cases}
    Q_V & s_Q=0 \\
    y_V & s_Q=1 \\
    y_Q & s_Q=2
  \end{cases}
\end{aligned}
```

At each falling edge $t_d$ of `dip`, sample the left limits. Outside
the indicated intervals use the live values.

```math
\begin{aligned}
  (i_p^\mathrm{hld},I_p^{\max}) &=
  \begin{cases}
    (kI_p^\mathrm{cmd},L_p^\mathrm{lim})(t_d^-) & 0\le t-t_d<T_\mathrm{hld2} \\
    (\text{clamp}(i_p;I_p^{\min},I_p^{\max}),L_p^\mathrm{lim}) & \text{otherwise}
  \end{cases} \\
  i_q^\mathrm{hld} &=
  \begin{cases}
    i_q(t_d^-) & 0\le t-t_d<T_\mathrm{hld} \\
    I_q^\mathrm{frz} & 0\le t-t_d<-T_\mathrm{hld} \\
    i_q & \text{otherwise}
  \end{cases} \\
  I_p^{\min}&=-K_\mathrm{e}I_p^{\max},\qquad
  I_q^{\max}=L_q^\mathrm{lim},\qquad I_q^{\min}=-|I_q^{\max}|
\end{aligned}
```

A new dip cancels both holds. Set $b(t)=1$ while $V^\mathrm{meas}$ is outside
$(V_\mathrm{blk}^{\min},V_\mathrm{blk}^{\max})$ and for $T_\mathrm{blk}$
after re-entry. Otherwise $b(t)=0$. Blocking overrides all four current
limits and both current commands with zero.
