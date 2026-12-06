# GASTPTI pressure feedback

Use the optional `pgas` input and regulated pressure factor $h$ defined by [GGOV1](README.md).

The factor goes into the fuel-flow lag, which is where valve position becomes fuel:

```math
0 = -\dot x_F + \dfrac{1}{T_2}(-x_F + h\,x_V)
```

- **Behavior:**
  - GASTPTI's droop is proportional, with no integrator, so at a held system speed the valve stays put and P_m falls by h. That's the physically right result for a droop-only unit.
  - The temperature loop tracks `x_F`, the actual fuel, so less fuel means a cooler exhaust and the limiter doesn't wrongly engage.
  - At full valve: `k_base P_m^max = h V^max − D^turb ω`.
- **Initialization:** set `x_V ← x_F/h`. Every valve-side line that currently uses `x_F` (`x_V`, `V_resp^min`, `V_resp^max`, `V`) takes `x_V` instead. `x_T` keeps `x_F`.
