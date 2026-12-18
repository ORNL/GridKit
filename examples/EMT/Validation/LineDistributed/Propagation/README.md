# Distance and soil resistivity

`Aerial25R100` denotes the aerial mode, 25 km and 100 Ω·m soil. The 345 kV tower and both 300 Ω terminations stay fixed.

[Case and state files](../../../../../cases/EMT/LineDistributed/Propagation) · [PSCAD projects and traces](reference) · [All comparisons](../LineDistributed.comparison.pdf)

![GridKit and PSCAD waveforms](figures/Propagation.comparison.png)

![distance](figures/distance.png)
![soil](figures/soil.png)

## Adaptive steps

For `Aerial25R100`, the travel time $\tau$ is 83.75 µs. IDA takes small
steps at each [pulse front](figures/pulse-front.png). Extending the run to
500 ms lets the accepted step $h$ reach $532\tau$ in the
[microvolt tail](figures/pulse-tail.png).

![Receiving voltage magnitude and step size relative to travel time](figures/pulse-recovery.png)

A [200 ms variant](figures/ac-steps.png) drives the same line and 300 Ω load
with phase A of [`Close000`](../Energization/Close000.solver.json). At
relative tolerance `1e-6`, raising the maximum BDF order from 2 to 5 increases
the largest step from $0.77\tau$ to $3.92\tau$. Dots mark accepted steps.

![One 60 Hz cycle and the corresponding step sizes](figures/ac-cycle.png)

[Delay interpolation weight](figures/delay-weight.png) · [Newton iterations and Jacobian evaluations](figures/solver-work.png)
