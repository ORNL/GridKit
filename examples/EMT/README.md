# Electromagnetic Transients (EMT) Examples

> [!NOTE]
> The formulations support $N$ phases; initial development targets three
> phases.

| Example | Description |
| --- | --- |
| [ThreeBusBasic](Toy/ThreeBusBasic/README.md) | Line energization. |
| [ReintegrateRLC](ReintegrateRLC/README.md) | Battery energization and numerical damping at three step sizes. |
| [XFC15](XFC15/README.md) | Power and voltage steps in a five-station charging network. |
| [MARSPittsburg](MARSPittsburg/README.md) | Three-phase and A–B faults on a reduced 220 kV grid. |
| [SystemResponse](SystemResponse/README.md) | Phase waveforms, one-cycle RMS values and frequency response for each EMT case. |
| [TransientSimulation](TransientSimulation/README.md) | Faults, a generator trip and reference steps on the ACTIVSg200, Hawaii and WECC240 cases. |

## LineDistributed

```text
LineDistributed
  parameters: N, K, conductors
  submodels
    Yc[1]: VectorFit
    Yc[2]: VectorFit
    H21: Propagation
      input: VectorFit
      delays[M]: Delay
      output: VectorFit
    H12: Propagation
      input: VectorFit
      delays[M]: Delay
      output: VectorFit
```

Yc represents characteristic admittance. H21 and H12 represent directional
propagation. The rational factors have no term linear in $s$. Pole-free
factors give the Bergeron form, while fitted poles and residues give the
frequency-dependent form.
