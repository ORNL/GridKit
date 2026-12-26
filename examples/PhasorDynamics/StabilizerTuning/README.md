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
| [IEEE39](IEEE39/README.md) | Ten stabilizers and three bus faults. |

The Hessian needs the second derivatives of every model in the case. Branch,
ConstantSignalSource, ESDC1A, GENROU, IEEEST and LoadZIP have them.
