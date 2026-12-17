# TapController

TapController regulates bus voltage magnitude through a continuous transformer tap.
Connect its `bus` port to the regulated bus and its `tap` output to the Branch `tap` input.

## Block Diagram

```text
 Vr, Vi ──► magnitude ──► Vref − V ──► Dir × K ──► (+ tap) ──► position limit
                                                                    │
 tap ◄── integrator ◄── optional slew limit ◄── divide by T ◄── (− tap)
```

## Model Parameters

Symbol | Units | JSON | Description
--- | --- | --- | ---
$V^\mathrm{ref}$ | [p.u.] | `Vref` | Regulated voltage target
$\tau_\mathrm{min}$ | [p.u.] | `Tapmin` | Minimum tap position
$\tau_\mathrm{max}$ | [p.u.] | `Tapmax` | Maximum tap position
$s$ | [-] | `Dir` | Sign of the voltage response to increasing tap
$K$ | [p.u./p.u.] | `K` | Tap displacement per unit voltage error
$T$ | [s] | `T` | Actuator response time
$R_\mathrm{max}$ | [p.u./s] | `Rmax` | Optional maximum tap speed

### Parameter Validation

All supplied values must be finite. Require $V^\mathrm{ref},K,T>0$,
$0<\tau_\mathrm{min}<\tau_\mathrm{max}$, $s\in\{-1,+1\}$, and a positive
`Rmax` when supplied. The initial tap must lie within the position limits.

## Model Ports

Name | Port | Init | Description
--- | --- | --- | ---
`bus` | Bus | Known | Required regulated-bus voltage [p.u.]
`tap` | Output | Known | Required transformer tap connection [p.u.]

## Model Variables

### Internal Variables

#### Differential

Symbol | Units | Description | Implementation
--- | --- | --- | ---
$\tau$ | [p.u.] | Transformer tap position | `TAP`

### External Variables

The regulated bus supplies $V_\mathrm{r}$ and $V_\mathrm{i}$ in p.u.

## Model Equations

### Internal Equations

#### Differential

```math
\begin{aligned}
 V &= \sqrt{V_\mathrm{r}^2+V_\mathrm{i}^2} \\
 \Delta\tau &= \operatorname{clamp}\!\left(\tau+sK(V^\mathrm{ref}-V),
                 \tau_\mathrm{min},\tau_\mathrm{max}\right)-\tau \\
 r &= \Delta\tau/T \\
 \dot\tau &=
   \begin{cases}
     r & \text{with unlimited tap speed},\\
     R_\mathrm{max}\operatorname{slew}(r/R_\mathrm{max},1) & \text{with a speed limit}.
   \end{cases}
\end{aligned}
```

The position and rate limits use the smooth [CommonMath functions](../../../../CommonMath.md).
For a fixed voltage at terminal 1 of an unloaded transformer, $V_2=V_1/\tau$.
Use `Dir = -1` to regulate terminal 2 in this configuration.

## Initialization

### Internal Initialization

Read `tap` from the controller's state entry. The default is the legal tap
nearest to 1 p.u.

### Output Initialization

The `tap` output publishes the differential state $\tau$ directly.
In steady state the output is a free coordinate with equation
$\Delta\tau=0$. An interior tap regulates voltage to the target. At a travel
limit the regulated voltage can differ from the target. The smooth clamp rounds
the transition. The response time and rate limit affect only the transient.

## Monitors

Monitor | Units | Description
--- | --- | ---
`tap` | [p.u.] | Tap position
