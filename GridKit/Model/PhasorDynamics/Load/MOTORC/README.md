# MOTORC

MOTORC is the INDMOT1P single-phase motor with its saturation curve given
directly, a mechanical power exponent, and contactors that disconnect and
reconnect motors by voltage.

## Notes

- The motor phases are balanced over the network. The machine equations use the
  magnitude of the terminal voltage, and the terminal current turns with its
  angle.
- The backward rotor flux is algebraic, as in the PowerWorld document.
- `freq` is the speed of the terminal voltage. It enters the internal voltages
  and the slip.
- The load torque opposes the rotation in both directions through the smooth
  sign $2\sigma(1 + \omega) - 1$ of the speed, with the [logistic
  function](../../../../CommonMath.md#logistic-function) $\sigma$.
- The machine equations stay those of one motor. The contactors scale only the
  terminal current.
- The contactors open and close on one curve: `Vc1on` = `Vc1off` and `Vc2on` =
  `Vc2off`. Other values make a hysteresis and are rejected.
- `ndelt` and `wdelt` are omitted; PowerWorld does not use them.
- The undervoltage relay acts after a delay and is not modeled: `Fuvr` must be
  0, and `Vtr1`, `Ttr1`, `Vtr2`, and `Ttr2` are omitted. The thermal relay
  (`Tth`, `Th1t`, `Th2t`), which disconnects motors permanently, is not
  modeled.
- `D` is the exponent of the mechanical power, so `D` = 1 is a constant torque.
  Lower values are rejected, because the torque is unbounded at standstill.
- The shunt susceptance $B_\mathrm{sh}$ supplies the difference between the
  initial and motor reactive power.

## Block Diagram

![MOTORC load block diagram](../../../../../docs/Figures/PhasorDynamics/MOTORC/diagram.png)

Figure 1: MOTORC load model. Figure courtesy of the
[PowerWorld MOTORC model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20MOTORC.htm).

## Model Parameters

Symbol             | Units  | JSON     | Description                                             | Typical Value | Note
-------------------|--------|----------|---------------------------------------------------------|---------------|------------------------------------------------------------------------------------------------------------------
$R_{ds}$           | [p.u.] | `Rds`    | Stator d-axis resistance                                | 0.0365        |
$R_{qs}$           | [p.u.] | `Rqs`    | Stator q-axis resistance                                | 0.0729        |
$X_m$              | [p.u.] | `Xm`     | Magnetizing reactance                                   | 2.28          |
$X_c$              | [p.u.] | `Xc`     | Capacitor reactance                                     | -2.779        | Negative
$X'_{ds}$          | [p.u.] | `Xds`    | Stator d-axis reactance                                 | 0.1033        |
$X'_{qs}$          | [p.u.] | `Xqs`    | Stator q-axis reactance                                 | 0.1489        |
$X_r$              | [p.u.] | `Xr`     | Rotor reactance                                         | 2.33          |
$T'_o$             | [s]    | `Tpo`    | Rotor time constant                                     | 0.1212        |
$H$                | [s]    | `H`      | Inertia constant                                        | 0.048         |
$D$                | [-]    | `D`      | Mechanical power speed exponent                         | 1.0           |
$A_\mathrm{sat}$   | [p.u.] | `Asat`   | Saturation gain                                         | 5.6           |
$B_\mathrm{sat}$   | [p.u.] | `Bsat`   | Saturation threshold                                    | 0.7212        |
$n$                | [-]    | `n`      | Turns ratio of the auxiliary to the main stator winding | 1.22          |
$V_\mathrm{c1off}$ | [p.u.] | `Vc1off` | Voltage below which contactors start to open            | 0.5           |
$V_\mathrm{c2off}$ | [p.u.] | `Vc2off` | Voltage below which all contactors are open             | 0.4           |
$V_\mathrm{c1on}$  | [p.u.] | `Vc1on`  | Voltage above which all contactors are closed           | 0.5           | Must equal $V_\mathrm{c1off}$
$V_\mathrm{c2on}$  | [p.u.] | `Vc2on`  | Voltage above which contactors start to close           | 0.4           | Must equal $V_\mathrm{c2off}$
$F_\mathrm{uvr}$   | [-]    | `Fuvr`   | Fraction of motors with undervoltage relays             | 0.0           | Must be 0
$T_\mathrm{v}$     | [s]    | `Tv`     | Voltage measurement time constant                       | 0.02          |
$S^\mathrm{base}$  | [MVA]  | `MBase`  | Motor power base                                        | 0.0           | Zero selects the initial active power; a negative value selects the initial active power divided by its magnitude

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{v}\} \\
  R_{ds}, R_{qs}, A_\mathrm{sat}, B_\mathrm{sat}, V_\mathrm{c2off} &\ge 0 \\
  X'_{ds}, X'_{qs}, X_m, X_r &> 0 \\
  T'_o &> 0 \\
  X'_{qs} + X_c &< 0 \\
  n &> 0 \\
  H &> 0 \\
  D &\ge 1 \\
  V_\mathrm{c2off} &< V_\mathrm{c1off} \\
  V_\mathrm{c1on} &= V_\mathrm{c1off} \\ V_\mathrm{c2on} &= V_\mathrm{c2off} \\
  F_\mathrm{uvr} &= 0
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  \tau &= 2\pi f_\mathrm{base}T'_o \\
  k_\mathrm{base} &= \dfrac{S^\mathrm{sys}}{S^\mathrm{base}} \\
  k_r &= \dfrac{X_m}{X_r} \\
  X_{qc} &= X'_{qs} + X_c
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

Symbol         | Units  | Description                             | Note
---------------|--------|-----------------------------------------|------------------------------------------
$\omega$       | [p.u.] | Speed deviation                         | $\omega_r$ minus 1
$\psi_{fR}$    | [p.u.] | Forward rotor flux, real component      | In phase with the terminal voltage
$\psi_{fI}$    | [p.u.] | Forward rotor flux, imaginary component |
$V_\mathrm{m}$ | [p.u.] | Measured terminal voltage               | Voltage of the contactor curves in Fig. 1

#### Algebraic

Symbol      | Units  | Description                                    | Note
------------|--------|------------------------------------------------|-----------------------------------------------
$\psi_{bR}$ | [p.u.] | Backward rotor flux, real component            |
$\psi_{bI}$ | [p.u.] | Backward rotor flux, imaginary component       |
$I_{dsR}$   | [p.u.] | Main winding current, real component           | Motor base; in phase with the terminal voltage
$I_{dsI}$   | [p.u.] | Main winding current, imaginary component      | Motor base
$I_{qsR}$   | [p.u.] | Auxiliary winding current, real component      | Motor base
$I_{qsI}$   | [p.u.] | Auxiliary winding current, imaginary component | Motor base
$I_r$       | [p.u.] | Terminal current, real component               | System base
$I_i$       | [p.u.] | Terminal current, imaginary component          | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol | Units  | Description                           | Note
-------|--------|---------------------------------------|----------------------------------------------------------
$V_r$  | [p.u.] | Terminal voltage, real component      | Bus input
$V_i$  | [p.u.] | Terminal voltage, imaginary component | Bus input
$f$    | [p.u.] | Bus frequency, absolute per unit      | Signal port `freq`; $\omega_s$ in the PowerWorld document

## Model Equations

Functions: [`linseg`](../../../../CommonMath.md#linear-segment), [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  \omega_0 &= 2\pi f_\mathrm{base} \\
  I_{fR} &= \dfrac{1}{2}(I_{dsR} + n I_{qsI}) \\
  I_{fI} &= \dfrac{1}{2}(I_{dsI} - n I_{qsR}) \\
  I_{bR} &= \dfrac{1}{2}(I_{dsR} - n I_{qsI}) \\
  I_{bI} &= \dfrac{1}{2}(I_{dsI} + n I_{qsR}) \\
  \psi &= \sqrt{\psi_{fR}^2 + \psi_{fI}^2 + \psi_{bR}^2 + \psi_{bI}^2} \\
  k_\mathrm{sat} &= 1 + A_\mathrm{sat}\,\text{qramp}(\psi - B_\mathrm{sat}) \\
  T_\mathrm{e} &= 2k_r(I_{fI}\psi_{fR} - I_{fR}\psi_{fI} - I_{bI}\psi_{bR} + I_{bR}\psi_{bI}) \\
  T_\mathrm{m} &= T_\mathrm{load}\left[2\sigma(1 + \omega) - 1\right]|1 + \omega|^{D - 1} \\
  I_{sR} &= I_{dsR} + I_{qsR} \\
  I_{sI} &= I_{dsI} + I_{qsI} \\
  k_\mathrm{con} &= \text{linseg}(V_\mathrm{m};\, V_\mathrm{c2off}, V_\mathrm{c1off}, 1)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega} + \dfrac{1}{2H}(T_\mathrm{e} - T_\mathrm{m}) \\
  0 &= -\dot{\psi}_{fR} + \dfrac{\omega_0}{\tau}(X_m I_{fR} - k_\mathrm{sat}\psi_{fR}) + \omega_0(f - 1 - \omega)\psi_{fI} \\
  0 &= -\dot{\psi}_{fI} + \dfrac{\omega_0}{\tau}(X_m I_{fI} - k_\mathrm{sat}\psi_{fI}) - \omega_0(f - 1 - \omega)\psi_{fR} \\
  0 &= -\dot{V}_\mathrm{m} + \dfrac{1}{T_\mathrm{v}}(E_C - V_\mathrm{m})
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= X_m I_{bR} - k_\mathrm{sat}\psi_{bR} + \tau(f + 1 + \omega)\psi_{bI} \\
  0 &= X_m I_{bI} - k_\mathrm{sat}\psi_{bI} - \tau(f + 1 + \omega)\psi_{bR} \\
  0 &= -E_C + R_{ds}I_{dsR} - X'_{ds}I_{dsI} - f k_r(\psi_{fI} + \psi_{bI}) \\
  0 &= R_{ds}I_{dsI} + X'_{ds}I_{dsR} + f k_r(\psi_{fR} + \psi_{bR}) \\
  0 &= -E_C + R_{qs}I_{qsR} - X_{qc}I_{qsI} - f n k_r(\psi_{fR} - \psi_{bR}) \\
  0 &= R_{qs}I_{qsI} + X_{qc}I_{qsR} + f n k_r(\psi_{bI} - \psi_{fI}) \\
  0 &= -k_\mathrm{base} I_r - k_\mathrm{con}\left[\dfrac{1}{E_C}(I_{sR}V_r - I_{sI}V_i) - B_\mathrm{sh}V_i\right] \\
  0 &= -k_\mathrm{base} I_i - k_\mathrm{con}\left[\dfrac{1}{E_C}(I_{sR}V_i + I_{sI}V_r) + B_\mathrm{sh}V_r\right]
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

Symbol   | Units  | JSON         | Description                                                    | Default
---------|--------|--------------|----------------------------------------------------------------|--------
$I_r$    | [p.u.] | `ir`         | Initial real terminal current into the bus on system base      |
$I_i$    | [p.u.] | `ii`         | Initial imaginary terminal current into the bus on system base |
         | -      | `in_service` | Initial service status                                         | `true`
$f$      | [p.u.] | `freq`       | Bus frequency, absolute per unit                               | 1.0
$\omega$ | [p.u.] | `speed`      | Speed deviation                                                |
$\psi$   | [p.u.] | `psi`        | Rotor flux magnitude                                           |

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
  V_\mathrm{m} &\leftarrow E_C \\
  k_\mathrm{sat} &\leftarrow 1 + A_\mathrm{sat}\,\text{qramp}(\psi - B_\mathrm{sat}) \\
  K_f, K_b &\leftarrow \dfrac{X_m}{k_\mathrm{sat} + \mathrm{j}\tau(f - 1 - \omega)},\ \dfrac{X_m}{k_\mathrm{sat} + \mathrm{j}\tau(f + 1 + \omega)} \\
  U, W &\leftarrow \dfrac{f k_r}{2}(K_f + K_b),\ \dfrac{f k_r}{2}(K_f - K_b) \\
  Z_d, Z_q &\leftarrow R_{ds} + \mathrm{j}(X_{ds} + U),\ R_{qs} + \mathrm{j}(X_{qc} + n^2 U) \\
  I_{dsR} + \mathrm{j}I_{dsI} &\leftarrow \dfrac{E_C(Z_q - nW)}{Z_d Z_q + n^2 W^2} \\
  I_{qsR} + \mathrm{j}I_{qsI} &\leftarrow \dfrac{E_C(Z_d + nW)}{Z_d Z_q + n^2 W^2} \\
  I_{bI} &\leftarrow \dfrac{1}{2}(I_{dsI} + n I_{qsR}) \\
  I_{bR} &\leftarrow \dfrac{1}{2}(I_{dsR} - n I_{qsI}) \\
  \psi_{fR} + \mathrm{j}\psi_{fI} &\leftarrow K_f(I_{fR} + \mathrm{j}I_{fI}) \\
  \psi_{bR} + \mathrm{j}\psi_{bI} &\leftarrow K_b(I_{bR} + \mathrm{j}I_{bI}) \\
  I_{fI} &\leftarrow \dfrac{1}{2}(I_{dsI} - n I_{qsR}) \\
  I_{fR} &\leftarrow \dfrac{1}{2}(I_{dsR} + n I_{qsI}) \\
  I_{sI} &\leftarrow I_{dsI} + I_{qsI} \\
  k_\mathrm{con} &\leftarrow \text{linseg}(V_\mathrm{m};\, V_\mathrm{c2off}, V_\mathrm{c1off}, 1) \\
  B_\mathrm{sh} &\leftarrow \dfrac{1}{E_C^2}\left[\dfrac{k_\mathrm{base}}{k_\mathrm{con}}(V_i I_r - V_r I_i) - E_C I_{sI}\right] \\
  T_\mathrm{e} &\leftarrow 2k_r(I_{fI}\psi_{fR} - I_{fR}\psi_{fI} - I_{bI}\psi_{bR} + I_{bR}\psi_{bI}) \\
  T_\mathrm{load} &\leftarrow \dfrac{T_\mathrm{e}}{(1 + \omega)^{D - 1}}
\end{aligned}
```

## Monitors

Monitor | Units  | Description                           | Note
--------|--------|---------------------------------------|--------------------
`ir`    | [p.u.] | Terminal current, real component      | $I_r$ (system base)
`ii`    | [p.u.] | Terminal current, imaginary component | $I_i$ (system base)
`p`     | [p.u.] | Active power into the bus             | System base
`q`     | [p.u.] | Reactive power into the bus           | System base
`omega` | [p.u.] | Speed deviation                       | $\omega$
`kcon`  | [-]    | Connected fraction of the motors      | $k_\mathrm{con}$
