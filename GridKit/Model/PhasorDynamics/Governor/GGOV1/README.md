# GGOV1

GGOV1 is a general turbine-governor model with PID governor control and load
and acceleration limiters. For gas coupling, connect `m_inj` to the Injection request and
connect the Injection output `m` to `m_gas`. Fuel withdrawal has a negative sign on both ports.

## Notes

- The GGOV1D-only `Db` speed deadband is not part of GGOV1.

## Block Diagram

![](../../../../../docs/Figures/PhasorDynamics/GGOV1_diagram.png)

Figure 1: Governor GGOV1 model. Figure courtesy of [PowerWorld](https://www.powerworld.com/WebHelp/Content/TransientModels_PDF/Generator/Governor/Governor%20GGOV1.pdf)

## Model Parameters

Symbol              | Units     | JSON      | Description                                     | Typical Value | Note
--------------------|-----------|-----------|-------------------------------------------------|---------------|----------------------------------------------------------------------------------------------------
$P^{\mathrm{rate}}$ | [MW]      | `Trate`   | Turbine-rating power base                       | 0.0           | Zero uses the system base
$I_R$               | [integer] | `Rselect` | Droop feedback selector                         | 1             | 1 electrical power, 0 none, −1 valve stroke, −2 governor output
$s_\mathrm{flag}$   | [binary]  | `Flag`    | Turbine-speed multiplier selector               | 1             | 1 uses $1+\omega$, 0 uses 1.0
$R$                 | [p.u.]    | `R`       | Permanent droop                                 | 0.05          | Source label: `r`
$T_\mathrm{pelec}$  | [s]       | `Tpelec`  | Electrical-power measurement time constant      | 0.0           | State 1 in Fig. 1
$e^{\max}$          | [p.u.]    | `Maxerr`  | Upper limit on the signed governor error        | 1.0           | Source label: `maxerr`
$e^{\min}$          | [p.u.]    | `Minerr`  | Lower limit on the signed governor error        | -1.0          | Source label: `minerr`
$K_\mathrm{pgov}$   | [p.u.]    | `Kpgov`   | Governor proportional gain                      | 10.0          |
$K_\mathrm{igov}$   | [p.u./s]  | `Kigov`   | Governor integral gain                          | 1.0           | State 3
$K_\mathrm{dgov}$   | [p.u.]    | `Kdgov`   | Governor differential gain                      | 0.0           | State 2
$T_\mathrm{dgov}$   | [s]       | `Tdgov`   | Governor differential time constant             | 0.0           |
$V^{\max}$          | [p.u.]    | `Vmax`    | Maximum governor output before actuator         | 1.0           |
$V^{\min}$          | [p.u.]    | `Vmin`    | Minimum governor output before actuator         | 0.0           |
$T_\mathrm{act}$    | [s]       | `Tact`    | Turbine actuator time constant                  | 0.1           | State 4 in Fig. 1
$R_\mathrm{open}$   | [p.u./s]  | `Ropen`   | Maximum actuator opening rate                   | 1.0           |
$R_\mathrm{close}$  | [p.u./s]  | `Rclose`  | Maximum actuator closing rate                   | -1.0          |
$K_\mathrm{turb}$   | [p.u.]    | `Kturb`   | Turbine gain                                    | 1.0           |
$W_\mathrm{fnl}$    | [p.u.]    | `Wfnl`    | No-load fuel flow                               | 0.0           |
$T_B$               | [s]       | `Tb`      | Turbine lead–lag denominator time constant      | 0.0           | State 5 in Fig. 1
$T_C$               | [s]       | `Tc`      | Turbine lead–lag numerator time constant        | 0.0           |
$T_\mathrm{eng}$    | [s]       | `Teng`    | Engine transport delay                          | 0.0           | Unused
$T_\mathrm{fload}$  | [s]       | `Tfload`  | Load-limiter lag time constant                  | 0.0           | State 6 in Fig. 1
$K_\mathrm{pload}$  | [p.u.]    | `Kpload`  | Load-limiter proportional gain                  | 0.0           |
$K_\mathrm{iload}$  | [p.u./s]  | `Kiload`  | Load-limiter integral gain                      | 0.0           | State 7 in Fig. 1
$L_\mathrm{dref}$   | [p.u.]    | `Ldref`   | Load reference                                  | 1.0           |
$D_\mathrm{m}$      | [p.u.]    | `Dm`      | Speed sensitivity coefficient                   | 0.0           |
$K_\mathrm{imw}$    | [p.u./s]  | `Kimw`    | Supervisory load-control integral gain          | 0.0           | State 8 in Fig. 1
$A_\mathrm{set}$    | [p.u./s]  | `Aset`    | Acceleration-control reference                  | 0.0           | Source label: `aset`
$K_A$               | [p.u.]    | `Ka`      | Acceleration-control gain                       | 0.0           | Source label: `KA`
$T_A$               | [s]       | `Ta`      | Acceleration-control time constant              | 0.0           | State 9 in Fig. 1
$T_\mathrm{track}$  | [s]       | `Ttrack`  | Fuel command tracking time                      | 0.01          | Replaces $\Delta t$ in Fig. 1
$T_\mathrm{sa}$     | [s]       | `Tsa`     | Temperature-detection numerator time constant   | 0.0           | State 10 in Fig. 1
$T_\mathrm{sb}$     | [s]       | `Tsb`     | Temperature-detection denominator time constant | 0.0           | State 10 in Fig. 1
$R_\mathrm{up}$     | [p.u./s]  | `Rup`     | Upward ramp rate                                | 0.0           | Unused
$R_\mathrm{down}$   | [p.u./s]  | `Rdown`   | Downward ramp rate                              | 0.0           | Unused
$K_m$               | [p.u.]    | `Km`      | Gas mass flow at unit fuel flow                 | 0.0           | System mass-flow base

### Parameter Validation

A valid GGOV1 parameter set must satisfy the following conditions:

```math
\begin{aligned}
  I_R &\in \{-2,-1,0,1\} \\
  s_\mathrm{flag} &\in \{0,1\} \\
  P^{\mathrm{rate}}, R, W_\mathrm{fnl} &\ge 0 \\
  K_\mathrm{pgov}, K_\mathrm{igov}, K_\mathrm{dgov}, K_\mathrm{pload}, K_\mathrm{iload}, K_\mathrm{imw}, K_A &\ge 0 \\
  T_\mathrm{pelec}, T_\mathrm{dgov}, T_\mathrm{fload}, T_A, T_\mathrm{sa}, T_\mathrm{sb}, T_B, T_C &\ge 0 \\
  K_\mathrm{turb}, T_\mathrm{act}, T_\mathrm{track} &\gt 0 \\
  K_m &\ge 0 \\
  K_m &\gt 0\quad\text{when } \texttt{m\_inj} \text{ is connected} \\
  \texttt{m\_inj} &\ \text{connected}\quad\text{when } \texttt{m\_gas} \text{ is connected} \\
  T_B &\gt 0\quad\text{or}\quad T_C=0 \\
  T_\mathrm{sb} &\gt 0\quad\text{or}\quad T_\mathrm{sa}=0 \\
  T_\mathrm{dgov} &\gt 0\quad\text{or}\quad K_\mathrm{dgov}=0 \\
  T_A &\gt 0\quad\text{or}\quad K_A=0 \\
  e^{\min} &\le e^{\max} \\
  V^{\min} &\le V^{\max} \\
  R_\mathrm{close} &\lt 0 \lt R_\mathrm{open}
\end{aligned}
```

### Model Derived Parameters

```math
S^\mathrm{base} =
\begin{cases}
P^\mathrm{rate} & P^\mathrm{rate} > 0 \\
S^\mathrm{sys} & \text{otherwise}
\end{cases},\qquad k_{\mathrm{base}}=\dfrac{S^\mathrm{sys}}{S^\mathrm{base}}
```

## Model Ports

Name       | Port   | Init    | Description
-----------|--------|---------|------------
`pref`     | Input  | Unknown | Governor reference, initialized by GGOV1
`paux`     | Input  | Known   | Auxiliary reference, defaults to zero
`pmwset`   | Input  | Known   | Supervisory setpoint, defaults to initial electrical power
`pelec`    | Input  | Known   | Electrical power, required for electrical droop or active MW control
`ldref`    | Input  | Known   | Load reference, defaults to parameter `Ldref` divided by $k_{\mathrm{base}}$
`speed`    | Input  | Known   | Machine speed deviation, defaults to zero
`m_gas`    | Input  | Known   | Delivered gas injection, optional, initialized by Injection
`pmech`    | Output | Known   | Mechanical power seeded by the machine
`m_inj`    | Output | Unknown | Requested gas injection, initialized by GGOV1

## Model Variables

### Internal Variables

#### Differential

Symbol                            | Units  | Description                          | Note
----------------------------------|--------|--------------------------------------|--------------------------------------------------
$P_\mathrm{elec}^{\mathrm{meas}}$ | [p.u.] | Measured electrical power            | State 1 in Fig. 1; Source label: `Pelec Measured`
$x_D$                             | [p.u.] | Governor differential control state  | State 2 in Fig. 1
$x_I$                             | [p.u.] | Governor integral control state      | State 3 in Fig. 1
$x_\mathrm{act}$                  | [p.u.] | Turbine actuator or valve stroke     | State 4 in Fig. 1
$x_\mathrm{turb}$                 | [p.u.] | Turbine lead–lag state               | State 5 in Fig. 1; Source label: `Turbine LL`
$x_\mathrm{load}$                 | [p.u.] | Turbine load-limiter lag state       | State 6 in Fig. 1
$x_\mathrm{ldint}$                | [p.u.] | Turbine load integral-control state  | State 7 in Fig. 1
$x_\mathrm{mw}$                   | [p.u.] | Supervisory load-control state       | State 8 in Fig. 1
$x_\mathrm{acc}$                  | [p.u.] | Filtered speed deviation             | State 9 in Fig. 1
$x_\mathrm{temp}$                 | [p.u.] | Temperature-detection lead–lag state | State 10 in Fig. 1
$x_\mathrm{track}$                | [p.u.] | Selected fuel command tracking state | Algebraic when $K_A=0$

#### Algebraic

Symbol           | Units  | Description               | Note
-----------------|--------|---------------------------|------------
$f_\mathrm{srn}$ | [p.u.] | Normal governor request   | PID output
$f_\mathrm{sr}$  | [p.u.] | Selected governor request |
$P_\mathrm{m}$   | [p.u.] | Mechanical power          | System base
$m^\mathrm{inj}$ | [p.u.] | Requested gas injection   | System base

### External Variables

#### Differential

None.

#### Algebraic

Symbol             | Units  | Description             | Note
-------------------|--------|-------------------------|-----------------------
$P_\mathrm{ref}$   | [p.u.] | Governor reference      | Source label: `Pref`
$P_\mathrm{aux}$   | [p.u.] | Auxiliary power input   | Source label: `Paux`
$P_\mathrm{mwset}$ | [p.u.] | Supervisory MW setpoint | Source label: `Pmwset`
$P_\mathrm{elec}$  | [p.u.] | Electrical active power | Source label: `Pelec`
$L_\mathrm{dref}$  | [p.u.] | Load reference input    | Source label: `Ldref`
$\omega$           | [p.u.] | Machine speed deviation | Source label: `Speed`
$m_\mathrm{gas}$   | [p.u.] | Delivered gas injection | System base

## Model Equations

Smooth functions: [`antiwindup`](../../../../CommonMath.md#antiwindup), [`clamp`](../../../../CommonMath.md#clamp), [`min`](../../../../CommonMath.md#minimum).

```math
\begin{aligned}
  y_R &=
  \begin{cases}
    P_\mathrm{elec}^\mathrm{meas} & I_R=1 \\
    0 & I_R=0 \\
    x_\mathrm{act} & I_R=-1 \\
    f_\mathrm{sr} & I_R=-2
  \end{cases} \\
  e_G &= \text{clamp}(k_{\mathrm{base}}(P_\mathrm{ref}+P_\mathrm{aux})+x_\mathrm{mw}-\omega-R y_R;\ e^{\min},e^{\max}) \\
  e_L &= k_{\mathrm{base}}(L_\mathrm{dref}+P_\mathrm{aux})/K_\mathrm{turb}+W_\mathrm{fnl}-x_\mathrm{load} \\
  a &= (\omega-x_\mathrm{acc})/T_A \\
  f_\mathrm{sra} &= x_\mathrm{track}+T_\mathrm{track}K_A(A_\mathrm{set}-a) \\
  f_\mathrm{srt} &= \text{min}(x_\mathrm{ldint}+K_\mathrm{pload}e_L,1) \\
  r_\mathrm{act} &= \text{clamp}\big((f_\mathrm{sr}-x_\mathrm{act})/T_\mathrm{act};\ R_\mathrm{close},R_\mathrm{open}\big) \\
  w_\mathrm{act} &= x_\mathrm{act}(1+s_\mathrm{flag}\omega) \\
  w_f &=
  \begin{cases}
    -m_\mathrm{gas}/K_m & \texttt{m\_gas} \text{ connected} \\
    w_\mathrm{act} & \text{otherwise}
  \end{cases} \\
  P_\mathrm{turb} &= K_\mathrm{turb}(w_f-W_\mathrm{fnl}) \\
  w_\mathrm{exh} &= w_f(1+\omega)^{\min(D_\mathrm{m},0)} \\
  w_\mathrm{temp} &= x_\mathrm{temp}+(T_\mathrm{sa}/T_\mathrm{sb})(w_\mathrm{exh}-x_\mathrm{temp})
\end{aligned}
```

The selector omits $f_\mathrm{sra}$ when $K_A=0$ and $f_\mathrm{srt}$ when $K_\mathrm{pload}=K_\mathrm{iload}=0$. A ratio with a zero denominator is zero.

### Internal Equations

#### Differential

```math
\begin{aligned}
  0 &= -T_\mathrm{pelec}\dot P_\mathrm{elec}^\mathrm{meas}-P_\mathrm{elec}^\mathrm{meas}+k_{\mathrm{base}}P_\mathrm{elec} \\
  0 &= -T_\mathrm{dgov}\dot x_D-x_D+e_G \\
  0 &= -\dot x_I+
    \begin{cases}
      (K_\mathrm{igov}/K_\mathrm{pgov})(f_\mathrm{sr}-x_I) & K_\mathrm{pgov}>0 \\
      K_\mathrm{igov} e_G & K_\mathrm{pgov}=0
    \end{cases} \\
  0 &= -\dot x_\mathrm{act}+r_\mathrm{act} \\
  0 &= -T_B\dot x_\mathrm{turb}-x_\mathrm{turb}+P_\mathrm{turb} \\
  0 &= -T_\mathrm{fload}\dot x_\mathrm{load}-x_\mathrm{load}+w_\mathrm{temp} \\
  0 &= -\dot x_\mathrm{ldint}+
    \begin{cases}
      (K_\mathrm{iload}/K_\mathrm{pload})(f_\mathrm{sr}-x_\mathrm{ldint}) & K_\mathrm{pload}>0 \\
      K_\mathrm{iload}e_L & K_\mathrm{pload}=0
    \end{cases} \\
  0 &= -\dot x_\mathrm{mw}+\text{antiwindup}\big(x_\mathrm{mw},K_\mathrm{imw}(k_{\mathrm{base}}P_\mathrm{mwset}-P_\mathrm{elec}^\mathrm{meas});\ -1.1R,1.1R\big) \\
  0 &= -T_A\dot x_\mathrm{acc}-x_\mathrm{acc}+\omega \\
  0 &= -T_\mathrm{sb}\dot x_\mathrm{temp}-x_\mathrm{temp}+w_\mathrm{exh} \\
  0 &= -T_\mathrm{track}\dot x_\mathrm{track}-x_\mathrm{track}+f_\mathrm{sr}
\end{aligned}
```

#### Algebraic

```math
\begin{aligned}
  0 &= -f_\mathrm{srn}+K_\mathrm{pgov} e_G+x_I+(K_\mathrm{dgov}/T_\mathrm{dgov})(e_G-x_D) \\
  0 &= -f_\mathrm{sr}+ \text{clamp}\big(\text{min}(\text{min}(f_\mathrm{srn},f_\mathrm{srt}),f_\mathrm{sra});\ V^{\min},V^{\max}\big) \\
  0 &= -k_{\mathrm{base}} P_\mathrm{m}+x_\mathrm{turb}+(T_C/T_B)(P_\mathrm{turb}-x_\mathrm{turb})-\max(D_\mathrm{m},0)\omega \\
  0 &= -m^\mathrm{inj}-K_m w_\mathrm{act}
\end{aligned}
```

### External Equations

None.

## Initialization

### Input Initialization

```math
\begin{aligned}
  \omega &\leftarrow \text{machine speed deviation} \\
  P_\mathrm{m} &\leftarrow \text{machine mechanical power} \\
  P_\mathrm{elec} &\leftarrow \text{machine electrical power}
\end{aligned}
```

### Internal Initialization

```math
\begin{aligned}
  x_\mathrm{turb} &\leftarrow k_{\mathrm{base}}P_\mathrm{m} \\
  w_f &\leftarrow W_\mathrm{fnl}+x_\mathrm{turb}/K_\mathrm{turb} \\
  x_\mathrm{act} &\leftarrow w_f \\
  x_\mathrm{temp},x_\mathrm{load} &\leftarrow w_f \\
  P_\mathrm{elec}^\mathrm{meas} &\leftarrow k_{\mathrm{base}}P_\mathrm{elec} \\
  x_\mathrm{mw},x_\mathrm{acc} &\leftarrow 0 \\
  f_\mathrm{sr} &\leftarrow \text{solution of } r_\mathrm{act}=0 \\
  x_\mathrm{track} &\leftarrow f_\mathrm{sr} \\
  x_\mathrm{ldint} &\leftarrow
    \begin{cases}
      f_\mathrm{sr} & K_\mathrm{pload}>0 \\
      1 & K_\mathrm{pload}=0
    \end{cases} \\
  f_\mathrm{srn} &\leftarrow \text{solution of the } f_\mathrm{sr} \text{ equation} \\
  e_G &\leftarrow
    \begin{cases}
      (f_\mathrm{srn}-f_\mathrm{sr})/K_\mathrm{pgov} & K_\mathrm{pgov}K_\mathrm{igov}>0 \\
      0 & \text{otherwise}
    \end{cases} \\
  x_D &\leftarrow e_G \\
  x_I &\leftarrow
    \begin{cases}
      f_\mathrm{sr} & K_\mathrm{pgov}K_\mathrm{igov}>0 \\
      f_\mathrm{srn}-K_\mathrm{pgov}e_G & \text{otherwise}
    \end{cases}
\end{aligned}
```

Initialization requires $\omega=0$, $V^{\min}\le x_\mathrm{act}\le V^{\max}$ and a zero residual in every equation. With gas feedback, the initial operating point assumes the Injection can deliver the requested fuel.

### Output Initialization

```math
\begin{aligned}
  P_\mathrm{ref} &\leftarrow \dfrac{1}{k_{\mathrm{base}}}(e+R y_R)-P_\mathrm{aux}, \quad \text{clamp}(e;\ e^{\min},e^{\max})=e_G \\
  P_\mathrm{mwset} &\leftarrow P_\mathrm{elec} \quad \text{when unattached} \\
  m^\mathrm{inj} &\leftarrow -K_m w_f
\end{aligned}
```

## Monitors

Monitor         | Units  | Description                          | Note
----------------|--------|--------------------------------------|------------------------
`m_inj`         | [p.u.] | Requested gas injection              | System mass-flow base
`pmech`         | [p.u.] | Mechanical-power output              | $P_\mathrm{m}$
`pelec_meas`    | [p.u.] | Measured electrical power            | State 1
`xd`            | [p.u.] | Governor differential-control state  | State 2
`xi`            | [p.u.] | Governor integral-control state      | State 3
`valve`         | [p.u.] | Turbine actuator or valve stroke     | State 4
`turbine_ll`    | [p.u.] | Turbine lead–lag state               | State 5
`load_limiter`  | [p.u.] | Turbine load-limiter state           | State 6
`load_int`      | [p.u.] | Turbine load integral-control state  | State 7
`mw_control`    | [p.u.] | Supervisory load-control state       | State 8
`accel_control` | [p.u.] | Filtered speed deviation             | State 9
`temp_ll`       | [p.u.] | Temperature-detection lead–lag state | State 10
`fsrn`          | [p.u.] | Normal governor request              | Low-value select input
`fsra`          | [p.u.] | Acceleration-control request         | Low-value select input
`fsrt`          | [p.u.] | Temperature/load request             | Low-value select input
`fsr`           | [p.u.] | Selected governor request            | Low-value select output
