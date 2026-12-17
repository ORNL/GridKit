# Electromagnetic Transients (EMT) Examples

> [!NOTE]
> The formulations support $N$ phases; initial development targets three
> phases.

| Example | Description |
| --- | --- |
| [ThreeBusBasic](Toy/ThreeBusBasic/README.md) | Line energization. |
| [TransformerEnergization](Toy/TransformerEnergization/README.md) | Transformer inrush between two frequency-dependent lines. [Waveforms (PDF)](Toy/TransformerEnergization/TransformerEnergization.pdf). |
| [LineDistributed](Validation/LineDistributed/README.md) | Overhead lines and cable. [PSCAD validation](Validation/README.md). [Waveforms and frequency response (PDF)](Validation/LineDistributed/LineDistributed.pdf). |
| [SystemResponse](SystemResponse/README.md) | Phase waveforms, one-cycle RMS values and frequency response for each EMT case. |
| [TransientSimulation](TransientSimulation/README.md) | Faults, a generator trip and reference steps on the ACTIVSg200, Hawaii and WECC240 cases. |

## LineDistributed

[![Receiving voltage and current on four 80 km lines](Validation/LineDistributed/Pulse/figures/pulse.png)](Validation/LineDistributed/README.md)
