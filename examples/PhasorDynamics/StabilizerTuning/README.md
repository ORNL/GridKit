# StabilizerTuning

`StabilizerTuning` finds the settings of the IEEEST stabilizers of a case that
best damp a set of faults, each given by a solver file. Ipopt solves

```math
\min_p \sum_{\text{faults}} \int_0^{t_\text{max}} \sum_{\text{machines}} \omega^2 \, dt,
\qquad \tfrac{1}{2} p_\text{case} \le p \le 2 p_\text{case}
```

for the $K_s$, $T_1$, $T_2$, $T_3$ and $T_4$ of every stabilizer, with exact
gradients and Hessians. IDAS integrates the sensitivities of the states forward
and the adjoint variables backward, and Enzyme evaluates the derivatives of the
models. The events split each simulation into intervals.

| Example | Description |
| --- | --- |
| [ACTIVSg2000](ACTIVSg2000/README.md) | The 20 stabilizers that matter most for one bus fault. |
| [IEEE39](IEEE39/README.md) | Ten stabilizers and three bus faults. |

`--stabilizers <n>` tunes only the $n$ stabilizers with the largest gradient at
the case. One adjoint simulation of each fault gives the gradient of all
settings, whereas the Hessian takes the sensitivities of each tuned setting.

A setting that is zero in the case is not tuned, except for a lead time constant
$T_1$ or $T_3$ with a lag $T_2$ or $T_4$, which ranges from zero to ten times
its lag.
