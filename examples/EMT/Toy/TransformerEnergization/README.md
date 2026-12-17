# Transformer energization

[Case](../../../../cases/EMT/Toy/TransformerEnergization.case.json) · [Initial state](../../../../cases/EMT/Toy/TransformerEnergization.state.json) · [Four plots (PDF)](TransformerEnergization.pdf)

At 2 ms, S1 closes all three poles at phase A's rising voltage zero.
The lines start uncharged and the transformer has zero initial flux.
The plots measure time from closure.

![Voltage, flux linkage and winding current](figures/TransformerEnergization.png)

The [first surge](figures/TravellingWaves.png) reaches the transformer in
0.502 ms and the load in about 0.770 ms. Phase B peaks at −261.2 kV to
ground at the load before its primary flux reaches the knee at 3.50 ms.

[Both magnetizing branches](figures/Core.png) saturate on all three phases.
Moving the knee from 1.15 to 10 p.u. keeps the comparison on the linear
part of the characteristic. Phase A's peak primary current falls from
1,089 A to 61 A.

![Phase A comparison](figures/Saturation.png)

## Model

- The 345 kV, 60 Hz source has 1.2 Ω in series with 32 mH shunted by 500 Ω.
- Both lines use the [transposed overhead models](../../Validation/LineDistributed/README.md#line-models)
  with 100 Ω·m soil. L1 uses `Line(345, 150).model()` and L2 uses
  `Line(138, 80).model()`.
- The 250 MVA, 345/138 kV [transformer](../../../../GridKit/Model/EMT/Component/Transformer/README.md)
  has two grounded-wye windings, 0.12 p.u. leakage reactance and 0.24 p.u.
  saturation inductance. The model omits hysteresis and winding capacitance.
- The resistive load draws 20 MW at rated voltage.

## Reproduce

From the repository root with an Enzyme build, NumPy and Matplotlib, run

```sh
cmake --build build -j 10 --target TransientSimulation
python3 examples/EMT/Toy/TransformerEnergization/plot.py
```

Both runs use adaptive IDA integration with a 2 µs recording interval.
The CSV files stay in `build/examples/EMT/Toy/TransformerEnergization/`.
