# ASPSH

ASPSH is an adjustable-speed pumped storage hydro unit with a doubly fed
induction machine (type 3): a pump-turbine with gate and speed control, a
frequency governor, the converter control, and the generator and converter.

## Notes

- `IMODE` is constant, so the unit does not change between generating and
  pumping. Active power, flow, and no-load flow are negative when pumping.
- The bus number `IREG` is replaced by the input `vreg`. The unit numbers of a
  shared penstock are replaced by the inputs `head2` to `head4`, which take the
  outputs `head` of the other units. With none attached `Tw` applies.
- `Kpsp` and `Kisp` must be 0. The specification gives no equation for this pump
  speed control and leaves the pumping speed to the power balance.
- The specification gives the pump maps for one head only, so `H0` must be 1
  when pumping.
- The generator and converter are those of [WT3G2](../WT3G2/README.md) without
  the phase-locked loop, which Fig. 1 does not have.
- The power setpoint follows its rate limits, and the active-current state its
  moving LVPL limit, through a 1 ms lag. The rate limit
  [`rrpwr`](../REGCA/README.md#appendix-a-rrpwr) is defined in the REGCA README.

## Block Diagram

![ASPSH converter block diagram](../../../../../docs/Figures/PhasorDynamics/ASPSH/diagram.png)

Figure 1: ASPSH converter model. Figure courtesy of the
[WECC ASPSH model specification](https://www.wecc.org/sites/default/files/documents/meeting/2026/16%20-%20TanJ%20-%20AS-PSH%20Specification_September%202026.pdf).

## Model Parameters

Symbol                      | Units     | JSON       | Description                                                 | Typical Value | Note
----------------------------|-----------|------------|-------------------------------------------------------------|---------------|----------------------------------------------
$S^\mathrm{base}$           | [MVA]     | `mva`      | Component power base                                        | 100.0         |
$s_\mathrm{T}$              | [integer] | `IMODE`    | Operating mode                                              | 1             | 0 pump; 1 turbine
$T_\mathrm{bf}$             | [s]       | `Tbf`      | Bus frequency filter time constant                          | 0.02          |
$D_B$                       | [p.u.]    | `DB`       | Frequency deadband                                          | 0.0           | 0.005 when pumping
$T_\mathrm{n}$              | [s]       | `Tn`       | Shaping numerator time constant                             | 1.0           |
$T_\mathrm{np}$             | [s]       | `Tnp`      | Shaping denominator time constant                           | 1.0           |
$T_\mathrm{ff}$             | [s]       | `Tff`      | Frequency error filter time constant                        | 0.02          |
$r_\mathrm{r}$              | [p.u.]    | `rr`       | Inverse proportional gain of the frequency governor         | 1.0           | 0.25 when pumping
$T_\mathrm{r}$              | [s]       | `Tr`       | Integrator time constant of the frequency governor          | 1.0           | 0.5 when pumping
$R$                         | [p.u.]    | `R`        | Permanent droop                                             | 0.03          | 0 when pumping
$H_v$                       | [s]       | `Hv`       | Virtual inertia constant                                    | 0.0           | 0 disables the response to the rate of change
$D_v$                       | [p.u.]    | `Dv`       | Droop gain of the fast frequency response                   | 0.0           | 0 disables the response to the deviation
$T_D$                       | [s]       | `TD`       | Time constant of the fast frequency response                | 0.02          |
$R_\mathrm{set}^{\min}$     | [p.u./s]  | `dPsetmin` | Minimum power setpoint derivative                           | -10.0         |
$R_\mathrm{set}^{\max}$     | [p.u./s]  | `dPsetmax` | Maximum power setpoint derivative                           | 10.0          |
$H$                         | [s]       | `H`        | Rotor inertia constant                                      | 4.0           |
$\omega_\mathrm{PB}^{\min}$ | [p.u.]    | `wPBmin`   | Minimum speed deviation without pull-back                   | -0.5          | -0.1 when pumping
$\omega_\mathrm{PB}^{\max}$ | [p.u.]    | `wPBmax`   | Maximum speed deviation without pull-back                   | 0.5           | 0.1 when pumping
$K_\mathrm{lim}$            | [p.u.]    | `Klim`     | Pull-back gain                                              | 40.0          |
$K_\mathrm{g1}$             | [p.u.]    | `Kg1`      | Gate reference gain                                         | 1.0           |
$T_\mathrm{g1}$             | [s]       | `Tg1`      | Gate reference time constant                                | 0.5           |
$K_\mathrm{p1}$             | [1/s]     | `Kp1`      | Gate servo gain                                             | 10.0          |
$T_\mathrm{p1}$             | [s]       | `Tp1`      | Gate servo time constant                                    | 0.1           |
$K_\mathrm{pgov}$           | [p.u.]    | `Kpgov`    | Turbine governor proportional gain                          | 3.0           | Turbine
$K_\mathrm{igov}$           | [1/s]     | `Kigov`    | Turbine governor integral gain                              | 0.2           | Turbine
$K_\mathrm{dgov}$           | [s]       | `Kdgov`    | Turbine governor derivative gain                            | 0.0           | Turbine
$T_\mathrm{dgov}$           | [s]       | `Tdgov`    | Turbine governor derivative time constant                   | 0.1           | Turbine
$G_1^{\min}$                | [p.u.]    | `Gmin1`    | Minimum gate opening                                        | 0.0           |
$G_1^{\max}$                | [p.u.]    | `Gmax1`    | Maximum gate opening                                        | 1.0           |
$G_2^{\min}$                | [p.u.]    | `Gmin2`    | Minimum turbine governor integrator output                  | 0.0           | Turbine
$G_2^{\max}$                | [p.u.]    | `Gmax2`    | Maximum turbine governor integrator output                  | 1.02          | Turbine
$r_\mathrm{gate}$           | [p.u.]    | `rgate`    | Gate feedback gain                                          | 0.0           | Turbine
$D_\mathrm{turb}$           | [p.u.]    | `Dturb`    | Turbine damping coefficient                                 | 0.5           | 2.0 when pumping
$A_\mathrm{t}$              | [p.u.]    | `At`       | Turbine gain                                                | 1.2           | Turbine
$T^\mathrm{rate}$           | [p.u.]    | `Trate`    | Turbine rating                                              | 1.0           | Component base
$H_\mathrm{dam}$            | [p.u.]    | `H0`       | Head available at the dam                                   | 1.0           | Must be 1 when pumping
$K_\mathrm{psp}$            | [p.u.]    | `Kpsp`     | Pump speed control proportional gain                        | 0.0           | Must be 0
$K_\mathrm{isp}$            | [1/s]     | `Kisp`     | Pump speed control integral gain                            | 0.0           | Must be 0
$q_\mathrm{NL}$             | [p.u.]    | `qnl`      | No-load flow at nominal head                                | 0.08          | -0.08 when pumping
$V_\mathrm{OP}$             | [p.u./s]  | `VOP1`     | Maximum gate opening velocity                               | 0.2           |
$V_\mathrm{CL}$             | [p.u./s]  | `VCL1`     | Maximum gate closing velocity, negative                     | -0.2          |
$T_w$                       | [s]       | `Tw`       | Water inertia time constant                                 | 1.72          | 1.17 when pumping
$A_0$                       | [p.u.]    | `A0`       | Constant coefficient of the pump head                       | 1.174         | Pump
$B_0$                       | [p.u.]    | `B0`       | Linear coefficient of the pump head                         | -0.0666       | Pump
$C_0$                       | [p.u.]    | `C0`       | Quadratic coefficient of the pump head                      | -0.354        | Pump
$T_{w11}$                   | [s]       | `Tw11`     | Water time constant of the whole penstock of unit 1         | 0.84          | Shared penstock; unit 1 is this unit
$T_{w12}$                   | [s]       | `Tw12`     | Water time constant of the penstock shared by units 1 and 2 | 0.52          | Shared penstock
$T_{w13}$                   | [s]       | `Tw13`     | Water time constant of the penstock shared by units 1 and 3 | 0.52          | Shared penstock
$T_{w14}$                   | [s]       | `Tw14`     | Water time constant of the penstock shared by units 1 and 4 | 0.52          | Shared penstock
$T_{w21}$                   | [s]       | `Tw21`     | Water time constant of the penstock shared by units 2 and 1 | 0.52          | Shared penstock
$T_{w22}$                   | [s]       | `Tw22`     | Water time constant of the whole penstock of unit 2         | 0.84          | Shared penstock
$T_{w23}$                   | [s]       | `Tw23`     | Water time constant of the penstock shared by units 2 and 3 | 0.52          | Shared penstock
$T_{w24}$                   | [s]       | `Tw24`     | Water time constant of the penstock shared by units 2 and 4 | 0.52          | Shared penstock
$T_{w31}$                   | [s]       | `Tw31`     | Water time constant of the penstock shared by units 3 and 1 | 0.52          | Shared penstock
$T_{w32}$                   | [s]       | `Tw32`     | Water time constant of the penstock shared by units 3 and 2 | 0.52          | Shared penstock
$T_{w33}$                   | [s]       | `Tw33`     | Water time constant of the whole penstock of unit 3         | 0.84          | Shared penstock
$T_{w34}$                   | [s]       | `Tw34`     | Water time constant of the penstock shared by units 3 and 4 | 0.52          | Shared penstock
$T_{w41}$                   | [s]       | `Tw41`     | Water time constant of the penstock shared by units 4 and 1 | 0.52          | Shared penstock
$T_{w42}$                   | [s]       | `Tw42`     | Water time constant of the penstock shared by units 4 and 2 | 0.52          | Shared penstock
$T_{w43}$                   | [s]       | `Tw43`     | Water time constant of the penstock shared by units 4 and 3 | 0.52          | Shared penstock
$T_{w44}$                   | [s]       | `Tw44`     | Water time constant of the whole penstock of unit 4         | 0.84          | Shared penstock
$T_v$                       | [s]       | `Tv`       | Voltage filter time constant                                | 0.2           |
$K_\mathrm{pv}$             | [p.u.]    | `Kpv`      | Voltage regulator proportional gain                         | 1.0           |
$K_\mathrm{iv}$             | [1/s]     | `Kiv`      | Voltage regulator integral gain                             | 1.0           |
$T_e$                       | [s]       | `Te`       | Internal voltage command time constant                      | 0.2           |
$E_q^{\min}$                | [p.u.]    | `Eqmin`    | Minimum internal voltage command                            | 0.9           | 0.7 when pumping
$E_q^{\max}$                | [p.u.]    | `Eqmax`    | Maximum internal voltage command                            | 1.1           | 1.3 when pumping
$T_p$                       | [s]       | `Tp`       | Electrical power filter time constant                       | 0.02          |
$K_\mathrm{ptrq}$           | [p.u.]    | `Kptrq`    | Active-power regulator proportional gain                    | 1.0           |
$K_\mathrm{itrq}$           | [1/s]     | `Kitrq`    | Active-power regulator integral gain                        | 1.0           |
$T_\mathrm{po}$             | [s]       | `Tpo`      | Active-power order time constant                            | 0.02          |
$P^{\min}$                  | [p.u.]    | `Pmin`     | Minimum power order                                         | -1.0          |
$P^{\max}$                  | [p.u.]    | `Pmax`     | Maximum power order                                         | 1.0           |
$R_P^{\min}$                | [p.u./s]  | `dPmin`    | Minimum power order derivative                              | -10.0         |
$R_P^{\max}$                | [p.u./s]  | `dPmax`    | Maximum power order derivative                              | 10.0          |
$I_p^{\min}$                | [p.u.]    | `IPmin`    | Minimum active-current command                              | -1.2          |
$I_p^{\max}$                | [p.u.]    | `IPmax`    | Maximum active-current command                              | 1.2           |
$T_\mathrm{iqcmd}$          | [s]       | `Tiqcmd`   | Reactive command time constant                              | 0.2           |
$T_\mathrm{ipcmd}$          | [s]       | `Tipcmd`   | Active command time constant                                | 0.2           |
$V_\mathrm{LVPL1}$          | [p.u.]    | `VLVPL1`   | LVPL zero-crossing voltage                                  | 0.5           |
$V_\mathrm{LVPL2}$          | [p.u.]    | `VLVPL2`   | LVPL upper breakpoint voltage                               | 0.9           |
$G_\mathrm{LVPL}$           | [p.u.]    | `GLVPL`    | LVPL current at the upper breakpoint                        | 1.0           | LVPL is disabled when $G_\mathrm{LVPL}\le 0$
$V_\mathrm{HVRCR}$          | [p.u.]    | `VHVRCR`   | High-voltage reactive-current logic threshold               | 1.1           |
$I_\mathrm{HVRCR}$          | [p.u.]    | `CurHVRCR` | Maximum high-voltage reactive current                       | 2.0           |
$R_{I_p}$                   | [p.u./s]  | `RIP_LVPL` | Active-current magnitude rate limit                         | 15.0          |
$T_\mathrm{LVPL}$           | [s]       | `T_LVPL`   | Voltage sensor time constant                                | 0.02          |
$X_\mathrm{eq}$             | [p.u.]    | `Xeq`      | Generator effective reactance                               | 0.8           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{bf}, T_\mathrm{np}, T_\mathrm{ff}, T_\mathrm{r}, T_D, T_\mathrm{g1}, T_\mathrm{p1}, T_\mathrm{dgov}, T_v, T_e, T_p, T_\mathrm{po}, T_\mathrm{iqcmd}, T_\mathrm{ipcmd}, T_\mathrm{LVPL}\} \\
  S^\mathrm{base} &> 0 \\
  s_\mathrm{T} &\in \{0, 1\} \\
  r_\mathrm{r}, H, K_\mathrm{g1}, K_\mathrm{p1}, A_\mathrm{t}, T^\mathrm{rate}, H_\mathrm{dam}, T_w, X_\mathrm{eq}, R_{I_p} &> 0 \\
  T_\mathrm{n}, D_B, R, H_v, D_v, K_\mathrm{lim}, K_\mathrm{pgov}, K_\mathrm{igov}, K_\mathrm{dgov}, r_\mathrm{gate}, D_\mathrm{turb} &\ge 0 \\
  K_\mathrm{pv}, K_\mathrm{iv}, K_\mathrm{ptrq}, K_\mathrm{itrq}, V_\mathrm{LVPL1}, I_\mathrm{HVRCR}, T_{wij} &\ge 0 \\
  R_\mathrm{set}^{\min} < 0 &< R_\mathrm{set}^{\max} \\
  \omega_\mathrm{PB}^{\min} < 0 &< \omega_\mathrm{PB}^{\max} \\
  0 \le G_1^{\min} &< G_1^{\max} \le 1 \\
  G_2^{\min} &< G_2^{\max} \\
  V_\mathrm{CL} < 0 &< V_\mathrm{OP} \\
  (2s_\mathrm{T} - 1)q_\mathrm{NL} &\ge 0 \\
  H_\mathrm{dam} &= 1 \quad \text{if } s_\mathrm{T} = 0 \\
  K_\mathrm{psp} = K_\mathrm{isp} &= 0 \\
  T_{wii} &> 0 \\
  \det(T_W) &> 0 \\
  E_q^{\min} &< E_q^{\max} \\
  P^{\min} &< P^{\max} \\
  R_P^{\min} < 0 &< R_P^{\max} \\
  I_p^{\min} &< I_p^{\max} \\
  V_\mathrm{LVPL1} &< V_\mathrm{LVPL2} \\
  V_\mathrm{HVRCR} &> V_{A1}
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  k_\omega &= 1.25 \\
  \omega_\mathrm{opt} &= -0.85 - 0.25H_\mathrm{dam} \\
  G_\mathrm{opt} &= 0.8 - H_\mathrm{dam} \\
  s_\mathrm{M} &= 2s_\mathrm{T} - 1 \\
  s_\mathrm{reg} &= \begin{cases} 1 & \text{signal \texttt{vreg} attached} \\
  0 & \text{otherwise} \end{cases} \\
  s_1 &= 1 \\
  s_j &= \begin{cases} 1 & \text{head input of unit } j \text{ attached} \\
  0 & \text{otherwise} \end{cases} \quad j \in \{2, 3, 4\} \\
  (T_W)_{11} &= \begin{cases} T_{w11} & s_2 + s_3 + s_4 > 0 \\
  T_w & \text{otherwise} \end{cases} \\
  (T_W)_{ii} &= T_{wii} \quad i \in \{2, 3, 4\} \\
  (T_W)_{ij} &= s_i s_j T_{wij} \quad i \ne j \\
  y_j &= (T_W^{-1})_{1j} \quad j \in \{1, 2, 3, 4\} \\
  s_\mathrm{LVPL} &= \begin{cases} 1 & G_\mathrm{LVPL} > 0 \\
  0 & \text{otherwise} \end{cases} \\
  K_L &= 100 \\
  K_\mathrm{HV} &= 10 \\
  V_{A0} &= 0.4 \\
  V_{A1} &= 0.8 \\
  V_\mathrm{div} &= 0.01
\end{aligned}
```

## Model Ports

Name      | Port   | Init  | Description
----------|--------|-------|--------------------------------------------------------------
`bus`     | Bus    | Known | Terminal bus voltage
`freq`    | Input  | Known | Bus frequency, absolute per unit
`freqref` | Input  | Known | Frequency reference, absolute per unit
`pref`    | Input  | Known | Active-power reference
`vref`    | Input  | Known | Voltage-control reference
`vreg`    | Input  | Known | Regulated voltage magnitude; terminal voltage when unattached
`head2`   | Input  | Known | Head of unit 2 on the shared penstock
`head3`   | Input  | Known | Head of unit 3 on the shared penstock
`head4`   | Input  | Known | Head of unit 4 on the shared penstock
`ir`      | Output | Known | Terminal current, real component
`ii`      | Output | Known | Terminal current, imaginary component
`pbranch` | Output | Known | Active power into the bus
`qbranch` | Output | Known | Reactive power into the bus
`speed`   | Output | Known | Machine speed deviation
`head`    | Output | Known | Pump-turbine head

## Model Variables

### Internal Variables

#### Differential

Symbol             | Units    | Description                              | Note
-------------------|----------|------------------------------------------|---------------------------------------
$x_\mathrm{bf}$    | [p.u.]   | Filtered bus frequency                   | Absolute
$x_\mathrm{n}$     | [p.u.]   | Shaping lead-lag state                   |
$x_\mathrm{ff}$    | [p.u.]   | Filtered frequency error                 |
$x_I$              | [p.u.]   | Frequency governor integrator            | Component base
$P_D$              | [p.u.]   | Fast frequency response to the deviation | Component base; $\Delta P_D$ in Fig. 1
$P_\mathrm{set}$   | [p.u.]   | Power setpoint                           | Component base
$x_\mathrm{gf}$    | [p.u.]   | Filtered gate reference                  |
$x_\mathrm{gi}$    | [p.u.]   | Turbine governor integrator              |
$x_\mathrm{gd}$    | [p.u.]   | Turbine governor derivative state        |
$v$                | [p.u./s] | Gate velocity                            |
$g$                | [p.u.]   | Gate position                            |
$q$                | [p.u.]   | Pump-turbine flow                        | Negative when pumping
$\omega$           | [p.u.]   | Machine speed deviation                  | Published through `speed`
$V_f$              | [p.u.]   | Filtered regulated voltage               |
$x_V$              | [p.u.]   | Voltage regulator integrator             |
$E_q^\mathrm{cmd}$ | [p.u.]   | Internal voltage command                 |
$P_f$              | [p.u.]   | Filtered electrical power                | Component base
$x_P$              | [p.u.]   | Active-power regulator integrator        | Component base
$P_\mathrm{ord}$   | [p.u.]   | Active-power order                       | Component base
$E_q$              | [p.u.]   | Internal voltage                         |
$I_p$              | [p.u.]   | Active-current state                     | Component base
$V_M$              | [p.u.]   | Filtered terminal voltage                |

#### Algebraic

Symbol          | Units  | Description                          | Note
----------------|--------|--------------------------------------|-------------------------
$H_\mathrm{t}$  | [p.u.] | Pump-turbine head                    | Published through `head`
$e_\mathrm{HV}$ | [p.u.] | High-voltage logic before its limits | Component base

### External Variables

#### Differential

None.

#### Algebraic

Symbol            | Units  | Description                            | Note
------------------|--------|----------------------------------------|------------------------------------------------------------
$V_r$             | [p.u.] | Terminal voltage, real component       | Bus input
$V_i$             | [p.u.] | Terminal voltage, imaginary component  | Bus input
$f$               | [p.u.] | Bus frequency, absolute per unit       | Signal port `freq`
$f^\mathrm{ref}$  | [p.u.] | Frequency reference, absolute per unit | Signal port `freqref`
$P^\mathrm{ref}$  | [p.u.] | Active-power reference                 | Signal port `pref`; system base; $P_\mathrm{cmd}$ in Fig. 1
$V^\mathrm{ref}$  | [p.u.] | Voltage-control reference              | Signal port `vref`
$V_\mathrm{reg}$  | [p.u.] | Regulated voltage magnitude            | Signal port `vreg`
$H_{\mathrm{t}2}$ | [p.u.] | Head of unit 2 on the shared penstock  | Signal port `head2`
$H_{\mathrm{t}3}$ | [p.u.] | Head of unit 3 on the shared penstock  | Signal port `head3`
$H_{\mathrm{t}4}$ | [p.u.] | Head of unit 4 on the shared penstock  | Signal port `head4`

## Model Equations

Functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`deadband2`](../../../../CommonMath.md#type-ii-deadband), [`leadlag`](../../../../CommonMath.md#lead-lag), [`linseg`](../../../../CommonMath.md#linear-segment), [`max`](../../../../CommonMath.md#maximum), [`min`](../../../../CommonMath.md#minimum), [`ramp`](../../../../CommonMath.md#ramp).

The pump maps $N_G$ and $N_\eta$ are defined in [Appendix A](#appendix-a-pump-maps).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  f_\mathrm{db} &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}\left(f^\mathrm{sys}(x_\mathrm{bf} - 1);\, -f^\mathrm{sys}D_B, f^\mathrm{sys}D_B\right) \\
  f_D &= \dfrac{1}{f^\mathrm{sys}}\text{deadband2}\left(f^\mathrm{sys}(x_\mathrm{bf} - f^\mathrm{ref});\, -f^\mathrm{sys}D_B, f^\mathrm{sys}D_B\right) \\
  d_P &= \dfrac{1}{r_\mathrm{r}}x_\mathrm{ff} + x_I \\
  e_f &= f^\mathrm{ref} - 1 - \text{leadlag}(f_\mathrm{db}, x_\mathrm{n};\, T_\mathrm{n}, T_\mathrm{np}) - R d_P \\
  P_H &= -\dfrac{2H_v}{T_\mathrm{bf}}(f - x_\mathrm{bf}) \\
  P_\mathrm{pb} &= K_\mathrm{lim}\,\text{deadband2}(\omega;\, \omega_\mathrm{PB}^{\min}, \omega_\mathrm{PB}^{\max}) \\
  P_a &= s_\mathrm{M} P_\mathrm{set} \\
  \omega_\mathrm{ref} &= k_\omega P_a + \omega_\mathrm{opt} \\
  G_\mathrm{ref} &= s_\mathrm{T}(P_a + G_\mathrm{opt}) + (1 - s_\mathrm{T})N_G(P_a) \\
  k_P &= s_\mathrm{T}A_\mathrm{t} + \dfrac{1 - s_\mathrm{T}}{N_\eta(P_a)} \\
  e_g &= s_\mathrm{T}(\omega_\mathrm{ref} - \omega - r_\mathrm{gate}g) \\
  u_g &= K_\mathrm{pgov}e_g + x_\mathrm{gi} + \dfrac{K_\mathrm{dgov}}{T_\mathrm{dgov}}(e_g - x_\mathrm{gd}) \\
  P_\mathrm{g} &= \text{linseg}(g;\, 0, g_0, P_\mathrm{g0}) + \text{linseg}(g;\, g_0, 1, 1 - P_\mathrm{g0}) \\
  P_\mathrm{m} &= T^\mathrm{rate}\left[k_P H_\mathrm{t}(q - q_\mathrm{NL}) - D_\mathrm{turb}g(\omega - \omega_0)\right] \\
  e_V &= V^\mathrm{ref} - V_f \\
  e_P &= P_\mathrm{set} + P_\mathrm{pb} + P_H - P_f \\
  u_P &= K_\mathrm{ptrq}e_P + x_P \\
  I_p^\mathrm{cmd} &= \text{clamp}\left(\dfrac{P_\mathrm{ord}}{\text{max}(E_C, V_\mathrm{div})};\, I_p^{\min}, I_p^{\max}\right) \\
  I_L &= \text{linseg}(V_M;\, V_\mathrm{LVPL1}, V_\mathrm{LVPL2}, G_\mathrm{LVPL}) + K_L\,\text{ramp}(V_M - V_\mathrm{LVPL2}) \\
  f_p &= \text{rrpwr}\left(I_p, \dfrac{1}{T_\mathrm{ipcmd}}(I_p^\mathrm{cmd} - I_p);\, R_{I_p}\right) \\
  I_q^\mathrm{extra} &= \text{clamp}(e_\mathrm{HV};\, 0, I_\mathrm{HVRCR}) \\
  I_p^\mathrm{net} &= I_p\,\text{linseg}(E_C;\, V_{A0}, V_{A1}, 1) \\
  P_e &= E_C I_p^\mathrm{net} \\
  I_q^\mathrm{net} &= \dfrac{1}{X_\mathrm{eq}}(E_q - E_C) - I_q^\mathrm{extra}
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{x}_\mathrm{bf} + \dfrac{1}{T_\mathrm{bf}}(f - x_\mathrm{bf}) \\
  0 &= -\dot{x}_\mathrm{n} + \dfrac{1}{T_\mathrm{np}}(f_\mathrm{db} - x_\mathrm{n}) \\
  0 &= -\dot{x}_\mathrm{ff} + \dfrac{1}{T_\mathrm{ff}}(e_f - x_\mathrm{ff}) \\
  0 &= -\dot{x}_I + \dfrac{1}{T_\mathrm{r}}x_\mathrm{ff} \\
  0 &= -\dot{P}_D + \dfrac{1}{T_D}(-D_v f_D - P_D) \\
  0 &= -\dot{P}_\mathrm{set} + \text{clamp}\left(\dfrac{1}{\epsilon_T}(k_\mathrm{base}P^\mathrm{ref} + d_P + P_D - P_\mathrm{set});\, R_\mathrm{set}^{\min}, R_\mathrm{set}^{\max}\right) \\
  0 &= -\dot{x}_\mathrm{gf} + \dfrac{1}{T_\mathrm{g1}}(K_\mathrm{g1}G_\mathrm{ref} - x_\mathrm{gf}) \\
  0 &= -\dot{x}_\mathrm{gi} + \text{antiwindup}(x_\mathrm{gi}, K_\mathrm{igov}e_g;\, G_2^{\min}, G_2^{\max}) \\
  0 &= -\dot{x}_\mathrm{gd} + \dfrac{1}{T_\mathrm{dgov}}(e_g - x_\mathrm{gd}) \\
  0 &= -\dot{v} + \text{antiwindup}\left(v, \dfrac{1}{T_\mathrm{p1}}\left[K_\mathrm{p1}(x_\mathrm{gf} - g + u_g) - v\right];\, V_\mathrm{CL}, V_\mathrm{OP}\right) \\
  0 &= -\dot{g} + \text{antiwindup}(g, v;\, G_1^{\min}, G_1^{\max}) \\
  0 &= -\dot{q} + y_1(H_\mathrm{dam} - H_\mathrm{t}) + y_2(H_\mathrm{dam} - H_{\mathrm{t}2}) + y_3(H_\mathrm{dam} - H_{\mathrm{t}3}) + y_4(H_\mathrm{dam} - H_{\mathrm{t}4}) \\
  0 &= -\dot{\omega} + \dfrac{1}{2H(1 + \omega)}(P_\mathrm{m} - P_e) \\
  0 &= -\dot{V}_f + \dfrac{1}{T_v}\left[E_C + s_\mathrm{reg}(V_\mathrm{reg} - E_C) - V_f\right] \\
  0 &= -\dot{x}_V + K_\mathrm{iv}e_V \\
  0 &= -\dot{E}_q^\mathrm{cmd} + \text{antiwindup}\left(E_q^\mathrm{cmd}, \dfrac{1}{T_e}(K_\mathrm{pv}e_V + x_V - E_q^\mathrm{cmd});\, E_q^{\min}, E_q^{\max}\right) \\
  0 &= -\dot{P}_f + \dfrac{1}{T_p}(P_e - P_f) \\
  0 &= -\dot{x}_P + \text{antiwindup}(u_P, K_\mathrm{itrq}e_P;\, P^{\min}, P^{\max}) \\
  0 &= -\dot{P}_\mathrm{ord} + \text{antiwindup}\left(P_\mathrm{ord}, \text{clamp}\left(\dfrac{1}{T_\mathrm{po}}\left[\text{clamp}(u_P;\, P^{\min}, P^{\max}) - P_\mathrm{ord}\right];\, R_P^{\min}, R_P^{\max}\right);\, P^{\min}, P^{\max}\right) \\
  0 &= -\dot{E}_q + \dfrac{1}{T_\mathrm{iqcmd}}(E_q^\mathrm{cmd} - E_q) \\
  0 &= -\dot{I}_p + f_p + s_\mathrm{LVPL}\left[\text{min}\left(f_p, \dfrac{1}{\epsilon_T}(I_L - I_p)\right) - f_p\right] \\
  0 &= -\dot{V}_M + \dfrac{1}{T_\mathrm{LVPL}}(E_C - V_M)
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -H_\mathrm{t} + s_\mathrm{T}\left(\dfrac{q}{P_\mathrm{g}}\right)^2 + (1 - s_\mathrm{T})(1 + \omega)^2(A_0 + B_0 q + C_0 q^2) \\
  0 &= -e_\mathrm{HV} + I_q^\mathrm{extra} + K_\mathrm{HV}(E_C - V_\mathrm{HVRCR})
\end{aligned}
```

### External Equations

```math
\begin{aligned}
  I_r &= \dfrac{1}{k_\mathrm{base}E_C}(V_r I_p^\mathrm{net} + V_i I_q^\mathrm{net}) \\
  I_i &= \dfrac{1}{k_\mathrm{base}E_C}(V_i I_p^\mathrm{net} - V_r I_q^\mathrm{net}) \\
  P^\mathrm{br} &= \dfrac{1}{k_\mathrm{base}}P_e \\
  Q^\mathrm{br} &= \dfrac{1}{k_\mathrm{base}}E_C I_q^\mathrm{net} \\
  \Delta I_r^\mathrm{bus} &+= I_r \\
  \Delta I_i^\mathrm{bus} &+= I_i
\end{aligned}
```

## Initialization

### Initial Values

Symbol            | Units  | JSON         | Description                                                    | Default
------------------|--------|--------------|----------------------------------------------------------------|--------
$I_r$             | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$             | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
                  | -      | `in_service` | Initial service status                                         | `true`
$P^\mathrm{br}$   | [p.u.] | `pbranch`    | Active power into the bus                                      |
$Q^\mathrm{br}$   | [p.u.] | `qbranch`    | Reactive power into the bus                                    |
$\omega$          | [p.u.] | `speed`      | Machine speed deviation                                        |
$H_\mathrm{t}$    | [p.u.] | `head`       | Pump-turbine head                                              |
$f$               | [p.u.] | `freq`       | Bus frequency, absolute per unit                               | 1.0
$f^\mathrm{ref}$  | [p.u.] | `freqref`    | Frequency reference, absolute per unit                         | 1.0
$P^\mathrm{ref}$  | [p.u.] | `pref`       | Active-power reference                                         | 0.0
$V^\mathrm{ref}$  | [p.u.] | `vref`       | Voltage-control reference                                      | 0.0
$V_\mathrm{reg}$  | [p.u.] | `vreg`       | Regulated voltage magnitude                                    | 0.0
$H_{\mathrm{t}2}$ | [p.u.] | `head2`      | Head of unit 2 on the shared penstock                          | 1.0
$H_{\mathrm{t}3}$ | [p.u.] | `head3`      | Head of unit 3 on the shared penstock                          | 1.0
$H_{\mathrm{t}4}$ | [p.u.] | `head4`      | Head of unit 4 on the shared penstock                          | 1.0
$g$               | [p.u.] | `gate`       | Gate position                                                  |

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
  V_M &\leftarrow E_C \\
  I_q^\mathrm{extra} &\leftarrow \begin{cases} I_\mathrm{HVRCR} & E_C > V_\mathrm{HVRCR} \\ 0 & \text{otherwise} \end{cases} \\
  e_\mathrm{HV} &\leftarrow I_q^\mathrm{extra} + K_\mathrm{HV}(E_C - V_\mathrm{HVRCR}) \\
  I_p &\leftarrow \dfrac{k_\mathrm{base} P^\mathrm{br}}{E_C\,\text{linseg}(E_C;\, V_{A0}, V_{A1}, 1)} \\
  E_q &\leftarrow E_C + X_\mathrm{eq}\left(\dfrac{k_\mathrm{base}}{E_C}Q^\mathrm{br} + I_q^\mathrm{extra}\right) \\
  E_q^\mathrm{cmd} &\leftarrow E_q \\
  V_f &\leftarrow E_C + s_\mathrm{reg}(V_\mathrm{reg} - E_C) \\
  x_V &\leftarrow E_q^\mathrm{cmd} - K_\mathrm{pv}(V^\mathrm{ref} - V_f) \\
  P_f &\leftarrow k_\mathrm{base}P^\mathrm{br} \\
  P_\mathrm{ord} &\leftarrow E_C I_p \\
  x_P &\leftarrow P_\mathrm{ord} \\
  x_\mathrm{bf} &\leftarrow f \\
  x_\mathrm{n} &\leftarrow f_\mathrm{db} \\
  x_\mathrm{ff} &\leftarrow 0 \\
  P_D &\leftarrow -D_v f_D \\
  P_\mathrm{set} &\leftarrow P_f - P_\mathrm{pb} \\
  x_I &\leftarrow P_\mathrm{set} - k_\mathrm{base}P^\mathrm{ref} - P_D \\
  x_\mathrm{gf} &\leftarrow K_\mathrm{g1}G_\mathrm{ref} \\
  x_\mathrm{gi} &\leftarrow s_\mathrm{T}(g - x_\mathrm{gf}) \\
  x_\mathrm{gd} &\leftarrow e_g \\
  v &\leftarrow 0 \\
  q &\leftarrow \dfrac{P_f}{T^\mathrm{rate}k_P H_\mathrm{t}} + q_\mathrm{NL} \\
  \omega_0 &\leftarrow \omega \\
  g_0 &\leftarrow g \\
  P_\mathrm{g} &\leftarrow \dfrac{s_\mathrm{T}}{\sqrt{H_\mathrm{t}}}q + (1 - s_\mathrm{T})g \\
  P_\mathrm{g0} &\leftarrow \dfrac{P_\mathrm{g} - \text{linseg}(g_0;\, g_0, 1, 1)}{\text{linseg}(g_0;\, 0, g_0, 1) - \text{linseg}(g_0;\, g_0, 1, 1)}
\end{aligned}
```

At rest $H_\mathrm{t}$ is $H_\mathrm{dam}$. When generating, $\omega$ is
$\omega_\mathrm{ref} - r_\mathrm{gate}g$. When pumping, $\omega$ follows from
$H_\mathrm{t}$ and $q$, and $g$ is $x_\mathrm{gf}$.

### Initialization Validation

```math
\begin{aligned}
  0 &< g < 1 \\
  H_\mathrm{t} &> 0 \\
  q &> 0 \quad \text{if } s_\mathrm{T} = 1
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|------------------------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | $P^\mathrm{br}$ (system base)
`q`     | [p.u.] | Reactive power into the bus           | $Q^\mathrm{br}$ (system base)
`speed` | [p.u.] | Machine speed deviation               | $\omega$
`pmech` | [p.u.] | Mechanical power                      | $P_\mathrm{m}$ (component base)
`pset`  | [p.u.] | Power setpoint                        | $P_\mathrm{set}$ (component base)
`gate`  | [p.u.] | Gate position                         | $g$
`flow`  | [p.u.] | Pump-turbine flow                     | $q$
`head`  | [p.u.] | Pump-turbine head                     | $H_\mathrm{t}$
`eqcmd` | [p.u.] | Internal voltage command              | $E_q^\mathrm{cmd}$
`ipcmd` | [p.u.] | Active-current command                | $I_p^\mathrm{cmd}$ (component base)

## Appendix A: Pump Maps

The optimal gate $N_G$ and the pump efficiency $N_\eta$ pass through the points
of the specification. Points on a straight line between their neighbors are
omitted. Both maps are constant beyond their end points and use the smooth
[`linseg`](../../../../CommonMath.md#linear-segment).

$k$            | 0   | 1    | 2    | 3    | 4    | 5    | 6    | 7
---------------|-----|------|------|------|------|------|------|-----
$P_G^{(k)}$    | 0.4 | 0.96 | 1.0  |      |      |      |      |
$G^{(k)}$      | 0.4 | 0.96 | 0.99 |      |      |      |      |
$P_\eta^{(k)}$ | 0.5 | 0.7  | 0.8  | 0.84 | 0.88 | 0.9  | 0.92 | 1.0
$\eta^{(k)}$   | 0.4 | 0.6  | 0.85 | 0.87 | 0.88 | 0.89 | 0.91 | 0.85

```math
\begin{aligned}
  N_G(P) &= G^{(0)} + \sum_{k=0}^{1} \text{linseg}\left(P;\, P_G^{(k)}, P_G^{(k+1)}, G^{(k+1)} - G^{(k)}\right) \\
  N_\eta(P) &= \eta^{(0)} + \sum_{k=0}^{6} \text{linseg}\left(P;\, P_\eta^{(k)}, P_\eta^{(k+1)}, \eta^{(k+1)} - \eta^{(k)}\right)
\end{aligned}
```
