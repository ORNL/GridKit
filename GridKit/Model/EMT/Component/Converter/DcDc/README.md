# DcDc Model

`DcDc` is a bidirectional synchronous buck–boost converter with a common
negative terminal. Positive inductor current discharges storage into the DC
link. Negative current charges storage. The same smooth equations apply
through current reversal.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$R$ | [Ω] | `R` | Inductor series resistance | Nonnegative, default 0
$L$ | [H] | `L` | Inductance | Required, positive
$\mathcal{P}$ | [-] | `pwm` | [PWM](../../../Operators/Modulation/PWM/README.md) | `N = 1`, `injection = false`

## Model Ports

Symbol | Port | Type | Units | Description
------ | ---- | ---- | ----- | -----------
$v_+$ | `vpos` | Bus | [V] | Positive DC link terminal
$v_-$ | `vneg` | Bus | [V] | Common negative terminal
$v_\mathrm{low}$ | `vlow` | Bus | [V] | Positive storage terminal
$d$ | `duty` | Input | [-] | Upper switch duty ratio, $0 \le d \le 1$

Each bus has one conductor. Connect storage across `vlow` and `vneg`,
and link capacitance externally. An unconnected `duty` holds its supplied
value between commands.

## Model Variables

Symbol | Units | Type | Description
------ | ----- | ---- | -----------
$i$ | [A] | Differential | Current from `vlow` through $R,L$ to the switching leg
$s$ | [-] | Algebraic | Upper switching function

## Model Equations

### Internal Equations

The pole voltage is $v_\mathrm{p}=v_-+s(v_+-v_-)$. PWM receives the
modulation signal $2d-1$.

```math
\begin{aligned}
0 &= L\dot i + Ri + v_\mathrm{p} - v_\mathrm{low} \\
0 &= -s + \mathcal P(2d-1,t)
\end{aligned}
```

### External Equations

Current injections into the three buses are

```math
\begin{aligned}
\Delta I_+ &+= s i \\
\Delta I_- &+= (1-s)i \\
\Delta I_\mathrm{low} &+= -i
\end{aligned}
```

The ideal switching leg conserves power at every value of $s$.
The series resistance dissipates $Ri^2$.

## Initialization

Supply `i` and `duty` as scalars in `state.json`. The model evaluates
$s$ at the initial time and sets $\dot i$ from the pole voltage.
Use the instantaneous switching function for the bus current balances.

## Monitors

Monitor | Units | Description
------- | ----- | -----------
`i` | [A] | Inductor current
`s` | [-] | Upper switching function
