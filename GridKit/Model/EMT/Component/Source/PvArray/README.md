# PvArray Model

`PvArray` supplies a floating DC bus from a smooth five-point photovoltaic
current–voltage curve. Connect the array capacitance and leakage externally.

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$V_k$ | [V] | `V` | Five voltages in increasing order | $V_0=0$
$I_k$ | [A] | `I` | Five nonincreasing currents at reference irradiance | $I_0>0$, $I_4=0$

All entries must be finite. The end segments extend beyond the supplied range.

## Model Ports

Symbol | Port | Type | Units | Description
------ | ---- | ---- | ----- | -----------
$v_+$ | `vpos` | Bus | [V] | Positive terminal
$v_-$ | `vneg` | Bus | [V] | Negative terminal
$g$ | `irradiance` | Input | [p.u.] | Irradiance relative to the reference value

## Model Equations

Set $v=v_+-v_-$ and $m_k=(I_{k+1}-I_k)/(V_{k+1}-V_k)$.
The [smooth ramp](../../../../../CommonMath.md) rounds the three interior
corners of the piecewise linear curve. Irradiance scales the current.

```math
\begin{aligned}
0 &= -i + g\left[I_0 + m_0 v + V_4 \sum_{k=1}^3 (m_k-m_{k-1})
       \operatorname{ramp}\left(\frac{v-V_k}{V_4}\right)\right] \\
\Delta I_+ &\mathrel{+}= i \\
\Delta I_- &\mathrel{+}= -i
\end{aligned}
```

## Initialization

Supply a finite, nonnegative `irradiance` in `state.json`. The model
computes the algebraic current from both initial terminal voltages.
An unconnected input holds its supplied value between commands.

## Monitors

Monitor | Units | Description
------- | ----- | -----------
`i` | [A] | Current delivered to the positive terminal
