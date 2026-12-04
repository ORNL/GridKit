The correct per-governor change isn't a ceiling. Low supply pressure reduces the **fuel each valve position delivers**. So each governor gets one factor, in the one equation where its valve position becomes fuel flow. Its existing limits, low-value gate and anti-windup then decide what happens to P_m. This also corrects my previous answer, as explained at the end. Nothing was edited.

## The physics: one factor in each governor

A gas turbine's fuel system holds the fuel-header pressure with a regulator. The control valve's flow is proportional to its position times the header pressure. Once the pipeline pressure falls below the regulated header pressure, the regulator is wide open and the header follows the pipeline. Flow per valve position then falls in proportion to pressure, for a choked valve:

```math
h = \text{min}(1, p_\mathrm{g}/p^\mathrm{reg})
```

- **`p^reg` [Pa]**, the "regulated fuel-supply pressure", is a new parameter on each governor.
- **`p_g`** comes in through a new **optional `pgas` signal input**. When it's unconnected, set h = 1 exactly, so every existing case gives bit-identical results.

Why a factor and not a limit:
- Scaling the fuel path leaves every governor limit constant.
- A pressure-dependent limit would be a moving ceiling on an anti-windup state. As REGCA's LVPL showed, a pinned state freezes while its ceiling falls unless you add the moving-bound rule.
- The model's own controllers react to the lost fuel, so P_m isn't capped from outside.

## GGOV1

The only change is in the fuel-flow definition:

```math
w_f = h\,x_\mathrm{act}(1+s_\mathrm{flag}\omega)
```

Everything downstream sees the fuel actually burned: `P_turb`, the exhaust-temperature path and the load limiter.

- **When a megawatt loop is active,** meaning the supervisory loop `x_mw` or `I_R = 1` with the PI, it opens the stroke to restore power. The integrators already track the gated `f_sr`, so nothing winds up.
- **Once `f_sr` reaches `V^max`,** the unit is fuel-limited:

```math
k_\mathrm{base}P_\mathrm{m}^{\max} = K_\mathrm{turb}(h V^{\max} - W_\mathrm{fnl})
```

  With `W_fnl > 0`, output falls faster than h, because no-load fuel is burned first.
- **Initialization:** compute fuel first, then divide by h to get the stroke:

```math
\begin{aligned}
  w_f &\leftarrow W_\mathrm{fnl}+x_\mathrm{turb}/K_\mathrm{turb} \\
  x_\mathrm{act} &\leftarrow w_f/h \\
  x_\mathrm{temp},x_\mathrm{load} &\leftarrow w_f
\end{aligned}
```

  Today's lines read `x_temp, x_load ← x_act`. That's only correct because h = 1. The existing "feasible valve stroke" check then rejects `x_act > V^max`.

## GASTPTI

The factor goes into the fuel-flow lag, which is where valve position becomes fuel:

```math
0 = -\dot x_F + \dfrac{1}{T_2}(-x_F + h\,x_V)
```

- **Behavior:**
  - GASTPTI's droop is proportional, with no integrator, so at a held system speed the valve stays put and P_m falls by h. That's the physically right result for a droop-only unit.
  - The temperature loop tracks `x_F`, the actual fuel, so less fuel means a cooler exhaust and the limiter doesn't wrongly engage.
  - At full valve: `k_base P_m^max = h V^max − D^turb ω`.
- **Initialization:** set `x_V ← x_F/h`. Every valve-side line that currently uses `x_F` (`x_V`, `V_resp^min`, `V_resp^max`, `V`) takes `x_V` instead. `x_T` keeps `x_F`.
