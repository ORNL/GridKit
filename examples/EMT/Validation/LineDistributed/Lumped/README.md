# Distributed and lumped lines

`Pi0` is a 300 µs lossless delay. `Pi1` through `Pi80` replace the same 90 km line with cascaded π sections. Both ends use 300 Ω.

At the same 10 ns PSCAD step, changing the GridKit relative tolerance from
`1e-6` to `1e-8` reduced the 80-section voltage L2 error from 0.488% to
0.059%. The saved study uses the original `1e-6`.

[Case and state files](../../../../../cases/EMT/LineDistributed/Lumped) · [PSCAD projects and traces](reference) · [All comparisons](../LineDistributed.comparison.pdf)

![GridKit and PSCAD waveforms](figures/Lumped.comparison.png)

![lumped](figures/lumped.png)
