# Fault clearing

The 150 km line feeds a 375 Ω load. At 4 ms, phase A or all three phases connect to ground through 8 Ω per phase. Opening is requested at 15 ms. `Fine` tightens the IDA tolerance and halves the PSCAD step.

Phase | GridKit zero (ms) | PSCAD first open sample (ms)
--- | ---: | ---:
B | 16.3955 | 16.396
A | 19.5875 | 19.588
C | 21.6562 | 21.656

[Case and state files](../../../../../cases/EMT/LineDistributed/Fault) · [PSCAD projects and traces](reference) · [All comparisons](../LineDistributed.comparison.pdf)

![GridKit and PSCAD waveforms](figures/Fault.comparison.png)

![faults](figures/faults.png)
![clearing](figures/clearing.png)

## Adaptive steps

In `FaultAG`, the earth-return and aerial modes reach the sending end
500.69 and 502.49 µs after the fault. IDA reduces its step at each arrival.

![Sending-end phase A voltage and accepted step size at the two wavefronts](figures/wave-arrivals.png)

Phase A opens at 18.951 ms. The [first step after current zero](figures/current-zero-steps.png)
spans 7.49 ns and takes 14 Newton iterations, including retries.
