# INDMOT1PPTR

INDMOT1PPTR is the PowerWorld model INDMOT1P_PTR, the INDMOT1P motor without
saturation, with a load torque exponent and a connected fraction that follows
the terminal voltage.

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
- The machine equations stay those of one motor. The connected fraction scales
  only the terminal current.
- The progressive block has one curve for tripping and reconnecting: `V1on` =
  `V1off`, `V2on` = `V2off`, and `Frecon` = 1. Other values need the lowest
  fraction seen during the simulation and are rejected.
- The time constant $T_\mathrm{used}$ switches between disconnection and
  reconnection through the [logistic
  function](../../../../CommonMath.md#logistic-function) $\sigma$.
- The thermal relay (`Tth`, `Th1t`, `Th2t`), which disconnects motors
  permanently, and motor starting (`Tnom`) are not modeled.
- The shunt susceptance $B_\mathrm{sh}$ supplies the difference between the
  initial and motor reactive power.

## Block Diagram

![INDMOT1PPTR load block diagram](../../../../../docs/Figures/PhasorDynamics/INDMOT1PPTR/diagram.png)

Figure 1: INDMOT1PPTR load model. Figure courtesy of the
[PowerWorld INDMOT1PPTR model reference](https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Load%20Characteristic%20INDMOT1P_PTR.htm).

## Model Parameters

Symbol             | Units  | JSON     | Description                                                        | Typical Value | Note
-------------------|--------|----------|--------------------------------------------------------------------|---------------|----------------------------------------------------------------
$L_\mathrm{F}$     | [-]    | `LF`     | Ratio of initial active power to motor power base                  | 1.0           |
$S^\mathrm{base}$  | [MVA]  | `MBase`  | Motor power base                                                   | 0.0           | Zero selects the initial active power divided by $L_\mathrm{F}$
$R_{ds}$           | [p.u.] | `Rds`    | Stator d-axis resistance                                           | 0.0365        |
$X'_{ds}$          | [p.u.] | `Xds`    | Stator d-axis reactance                                            | 0.1033        |
$R_{qs}$           | [p.u.] | `Rqs`    | Stator q-axis resistance                                           | 0.0729        |
$X'_{qs}$          | [p.u.] | `Xqs`    | Stator q-axis reactance                                            | 0.1489        |
$X_c$              | [p.u.] | `Xc`     | Capacitor reactance                                                | -2.779        | Negative
$X_m$              | [p.u.] | `Xm`     | Magnetizing reactance                                              | 2.28          |
$n$                | [-]    | `n`      | Turns ratio of the auxiliary to the main stator winding            | 1.22          |
$H$                | [s]    | `H`      | Inertia constant                                                   | 0.048         |
$R_r$              | [p.u.] | `Rr`     | Rotor resistance                                                   | 0.051         |
$X_r$              | [p.u.] | `Xr`     | Rotor reactance                                                    | 2.33          |
$E_\mathrm{trq}$   | [-]    | `Etrq`   | Load torque speed exponent                                         | 0.0           |
$T_\mathrm{v}$     | [s]    | `Tv`     | Voltage measurement time constant                                  | 0.02          |
$V_\mathrm{1off}$  | [p.u.] | `V1off`  | Voltage below which motors start to disconnect                     | 0.7           |
$V_\mathrm{2off}$  | [p.u.] | `V2off`  | Voltage below which all motors are disconnected                    | 0.5           |
$V_\mathrm{1on}$   | [p.u.] | `V1on`   | Voltage above which all motors are reconnected                     | 0.7           | Must equal $V_\mathrm{1off}$
$V_\mathrm{2on}$   | [p.u.] | `V2on`   | Voltage above which motors start to reconnect                      | 0.5           | Must equal $V_\mathrm{2off}$
$F_\mathrm{recon}$ | [-]    | `Frecon` | Fraction of the disconnected motors that reconnects                | 1.0           | Must be 1
$T_\mathrm{delay}$ | [s]    | `Tdelay` | Disconnection time constant                                        | 0.1           |
$V_\mathrm{td}$    | [p.u.] | `Vtd`    | Voltage below which the disconnection time constant decreases to 0 | 0.3           |
$T_\mathrm{recon}$ | [s]    | `Trecon` | Reconnection time constant                                         | 0.5           |

Omitted parameters default to the typical value.

### Parameter Validation

```math
\begin{aligned}
  \epsilon_T &= 10^{-3} \\
  T &\leftarrow \max(T, \epsilon_T) \quad T \in \{T_\mathrm{v}, T_\mathrm{delay}, T_\mathrm{recon}\} \\
  S^\mathrm{base}, R_{ds}, R_{qs}, E_\mathrm{trq}, V_\mathrm{2off}, V_\mathrm{td} &\ge 0 \\
  X'_{ds}, X'_{qs}, X_m, X_r &> 0 \\
  R_r &> 0 \\
  X'_{qs} + X_c &< 0 \\
  n &> 0 \\
  H &> 0 \\
  L_\mathrm{F} &> 0 \text{ when } S^\mathrm{base} = 0 \\
  V_\mathrm{2off} &< V_\mathrm{1off} \\
  V_\mathrm{1on} &= V_\mathrm{1off} \\ V_\mathrm{2on} &= V_\mathrm{2off} \\
  F_\mathrm{recon} &= 1
\end{aligned}
```

Time constants below $\epsilon_T$ are raised to $\epsilon_T$ and logged as a
warning. Every other condition is a configuration error.

### Model Derived Parameters

```math
\begin{aligned}
  \tau &= \omega_0 T'_o = \dfrac{X_r}{R_r} \\
  T_\epsilon &= 10^{-3}\ \text{s} \\
  V_\mathrm{w} &= \max(V_\mathrm{td}, 10^{-3}) \\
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
---------------|--------|-----------------------------------------|------------------------------------------------
$\omega$       | [p.u.] | Speed deviation                         | $\omega_r$ minus 1
$\psi_{fR}$    | [p.u.] | Forward rotor flux, real component      | In phase with the terminal voltage
$\psi_{fI}$    | [p.u.] | Forward rotor flux, imaginary component |
$V_\mathrm{m}$ | [p.u.] | Measured terminal voltage               | $V_{input}$ after the measurement lag in Fig. 1
$\phi$         | [p.u.] | Connected fraction of the motors        | $Frac$ in Fig. 1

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

Functions: [`linseg`](../../../../CommonMath.md#linear-segment).

```math
\begin{aligned}
  E_C &= \sqrt{V_r^2 + V_i^2} \\
  \omega_0 &= 2\pi f_\mathrm{base} \\
  I_{fR} &= \dfrac{1}{2}(I_{dsR} + n I_{qsI}) \\
  I_{fI} &= \dfrac{1}{2}(I_{dsI} - n I_{qsR}) \\
  I_{bR} &= \dfrac{1}{2}(I_{dsR} - n I_{qsI}) \\
  I_{bI} &= \dfrac{1}{2}(I_{dsI} + n I_{qsR}) \\
  T_\mathrm{e} &= 2k_r(I_{fI}\psi_{fR} - I_{fR}\psi_{fI} - I_{bI}\psi_{bR} + I_{bR}\psi_{bI}) \\
  T_\mathrm{m} &= T_\mathrm{load}\left[2\sigma(1 + \omega) - 1\right]|1 + \omega|^{E_\mathrm{trq}} \\
  I_{sR} &= I_{dsR} + I_{qsR} \\
  I_{sI} &= I_{dsI} + I_{qsI} \\
  \Delta\phi &= \text{linseg}(V_\mathrm{m};\, V_\mathrm{2off}, V_\mathrm{1off}, 1) - \phi \\
  T_\mathrm{trip} &= T_\epsilon + (T_\mathrm{delay} - T_\epsilon)\,\text{linseg}(V_\mathrm{m};\, 0, V_\mathrm{w}, 1) \\
  T_\mathrm{used} &= T_\mathrm{trip} + (T_\mathrm{recon} - T_\mathrm{trip})\,\sigma(\Delta\phi)
\end{aligned}
```

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -\dot{\omega} + \dfrac{1}{2H}(T_\mathrm{e} - T_\mathrm{m}) \\
  0 &= -\dot{\psi}_{fR} + \dfrac{\omega_0}{\tau}(X_m I_{fR} - \psi_{fR}) + \omega_0(f - 1 - \omega)\psi_{fI} \\
  0 &= -\dot{\psi}_{fI} + \dfrac{\omega_0}{\tau}(X_m I_{fI} - \psi_{fI}) - \omega_0(f - 1 - \omega)\psi_{fR} \\
  0 &= -\dot{V}_\mathrm{m} + \dfrac{1}{T_\mathrm{v}}(E_C - V_\mathrm{m}) \\
  0 &= -\dot{\phi} + \dfrac{\Delta\phi}{T_\mathrm{used}}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= X_m I_{bR} - \psi_{bR} + \tau(f + 1 + \omega)\psi_{bI} \\
  0 &= X_m I_{bI} - \psi_{bI} - \tau(f + 1 + \omega)\psi_{bR} \\
  0 &= -E_C + R_{ds}I_{dsR} - X'_{ds}I_{dsI} - f k_r(\psi_{fI} + \psi_{bI}) \\
  0 &= R_{ds}I_{dsI} + X'_{ds}I_{dsR} + f k_r(\psi_{fR} + \psi_{bR}) \\
  0 &= -E_C + R_{qs}I_{qsR} - X_{qc}I_{qsI} - f n k_r(\psi_{fR} - \psi_{bR}) \\
  0 &= R_{qs}I_{qsI} + X_{qc}I_{qsR} + f n k_r(\psi_{bI} - \psi_{fI}) \\
  0 &= -k_\mathrm{base} I_r - \phi\left[\dfrac{1}{E_C}(I_{sR}V_r - I_{sI}V_i) - B_\mathrm{sh}V_i\right] \\
  0 &= -k_\mathrm{base} I_i - \phi\left[\dfrac{1}{E_C}(I_{sR}V_i + I_{sI}V_r) + B_\mathrm{sh}V_r\right]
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
  K_f, K_b &\leftarrow \dfrac{X_m}{1 + \mathrm{j}\tau(f - 1 - \omega)},\ \dfrac{X_m}{1 + \mathrm{j}\tau(f + 1 + \omega)} \\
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
  T_\mathrm{e} &\leftarrow 2k_r(I_{fI}\psi_{fR} - I_{fR}\psi_{fI} - I_{bI}\psi_{bR} + I_{bR}\psi_{bI}) \\
  T_\mathrm{load} &\leftarrow \dfrac{T_\mathrm{e}}{(1 + \omega)^{E_\mathrm{trq}}} \\
  \phi &\leftarrow \text{linseg}(V_\mathrm{m};\, V_\mathrm{2off}, V_\mathrm{1off}, 1) \\
  I_{sI} &\leftarrow I_{dsI} + I_{qsI} \\
  B_\mathrm{sh} &\leftarrow \dfrac{1}{E_C^2}\left[\dfrac{k_\mathrm{base}}{\phi}(V_i I_r - V_r I_i) - E_C I_{sI}\right]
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
`frac`  | [-]    | Connected fraction of the motors      | $\phi$
