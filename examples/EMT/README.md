# Electromagnetic Transients (EMT) Examples

> [!NOTE]
> The formulations support $N$ phases; initial development targets three
> phases.

| Example | Description |
| --- | --- |
| [ThreeBusBasic](Toy/ThreeBusBasic/README.md) | Line energization. |
| [SystemResponse](SystemResponse/README.md) | Phase waveforms, one-cycle RMS values and frequency response for each EMT case. |
| [TransientSimulation](TransientSimulation/README.md) | Faults, a generator trip and reference steps on the ACTIVSg200, Hawaii and WECC240 cases, and converter and fast-charging cases. |

## LineDistributed

```text
LineDistributed
  parameters: N, K, conductors
  Yc: VectorFit
  H[M]
    tau: travel time
    H: VectorFit
```

Yc represents characteristic admittance at each terminal. H lists the modes of
the propagation in each direction. The rational factors have no term linear in $s$. Pole-free
factors give the Bergeron form, while fitted poles and residues give the
frequency-dependent form.
