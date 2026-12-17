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
