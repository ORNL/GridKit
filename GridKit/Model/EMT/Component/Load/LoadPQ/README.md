# LoadPQ Model

`LoadPQ` is a three-wire load with total three-phase demand `P` [W]
and `Q` [var]. Positive `Q` draws lagging current. Connect `bus` to three
phases and supply peak current **injection** phasors `i` [A] in the state
file. Initialization assumes balanced sinusoidal voltage.

Remove the mean phase voltage to obtain $v_a,v_b,v_c$. The measurement
`vms` follows the squared line-to-line RMS voltage with time constant
`Tv` [s]. For phase $a$, with cyclic permutations for $b,c$,

```math
\begin{aligned}
T_v\dot x &= v_a^2+v_b^2+v_c^2-x,\\
i_a &=-\frac{P v_a + Q(v_b-v_c)/\sqrt 3}
{V_\mathrm{min}^2\,\mathrm{max}(x/V_\mathrm{min}^2,1)}.
\end{aligned}
```

The smooth maximum transitions to constant impedance below `Vmin` [V].
Filtering limits the bandwidth of the constant-power response.
