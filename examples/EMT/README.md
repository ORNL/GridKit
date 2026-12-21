# Electromagnetic Transients (EMT) Examples

> [!NOTE]
> The formulations support $N$ phases; initial development targets three
> phases.

| Example | Description |
| --- | --- |
| [ThreeBusBasic](Toy/ThreeBusBasic/README.md) | Line energization. |
| [ReintegratePV](ReintegratePV/README.md) | Five-point PV array, boost converter and grid-connected inverter. |
| [ReintegrateRLC](ReintegrateRLC/README.md) | Battery energization at three output intervals. |
| [IEEE9](IEEE9/README.md) | Source and line powers against the published PSCAD operating point. |
| [IEEE118](IEEE118/README.md) | PSCAD source and branch powers on the IEEE 118 network. |
| [XFC150](XFC150/README.md) | Ten distribution grids on IEEE 118 with a power step at bus 97. |
| [XFC300](XFC300/README.md) | IEEE 9-bus network with 300 chargers, a 90-charger power step and an A–B fault. |
| [XFC15](XFC15/README.md) | Power and voltage steps in a five-station charging network. |
| [MARSReduced](MARSReduced/README.md) | Fixed cell voltages with and without winding losses. |
| [MARSPittsburg](MARSPittsburg/README.md) | Individual MMC cells and faults with and without VSG support. |
| [SystemResponse](SystemResponse/README.md) | Phase waveforms, one-cycle RMS values and frequency response for each EMT case. |
| [TransientSimulation](TransientSimulation/README.md) | Faults, a generator trip and reference steps on the ACTIVSg200, Hawaii and WECC240 cases. |

## Reference comparisons

[Simulation times and validation results](Comparison.md) summarize the three studies.

[XFC15](XFC15/README.md#reference-comparisons),
[XFC150](XFC150/README.md#reference-comparisons),
[XFC300](XFC300/README.md#reference-comparisons),
[MARSReduced](MARSReduced/README.md#reference-comparisons),
[MARSPittsburg](MARSPittsburg/README.md#reference-comparisons),
[ReintegratePV](ReintegratePV/README.md#reference-comparisons) and
[ReintegrateRLC](ReintegrateRLC/README.md#reference-comparisons) show
one signal per figure. Orange overlays the blue GridKit trace. Green
shows GridKit minus reference with the same units and vertical span.
The circle marks the largest absolute difference. Relative RMSE uses
the reference RMS, and relative peak error uses its largest magnitude.

The `reference/*.paper.csv` files give digitized estimates in seconds and
the units shown in the plots. [IEEE9](IEEE9/README.md) and
[IEEE118](IEEE118/README.md) use published source and branch powers in
per unit. Gaps mark unreadable samples. Errors use
the reference sample times. MARS also has phasor checkpoints and the RLC
example has an analytical circuit solution.

Run [plot.py](plot.py) with the monitor CSVs to regenerate the comparisons.
With an Enzyme build, run the PV example from the repository root with

```bash
(cd examples/EMT/ReintegratePV && ../../../build/application/EMT/TransientSimulation ../../../build/examples/EMT/ReintegratePV/ReintegratePV.solver.json)
python3 examples/EMT/plot.py examples/EMT/ReintegratePV/ReintegratePV.csv
```

To run the transmission and charger examples after configuring the build,
use the example directories for monitor output. The [XFC300](XFC300/README.md) transmission
studies use parallel groups. The full 300-charger solver stops after one cycle.

```bash
for name in IEEE9 IEEE118 XFC15 XFC150 XFC300 MARSReduced MARSPittsburg; do
    (cd examples/EMT/"$name" || exit 1
     for solver in *.solver.json; do
         ../../../build/application/EMT/TransientSimulation "../../../build/examples/EMT/$name/$solver" || exit 1
     done
     python3 ../plot.py ./*.csv)
done
```

## LineDistributed

```text
LineDistributed
  parameters: N, K, conductors
  submodels
    Yc[1]: VectorFit
    Yc[2]: VectorFit
    H21: Propagation
      modes[M]: VectorFit followed by Delay
    H12: Propagation
      modes[M]: VectorFit followed by Delay
```

Yc represents characteristic admittance. H21 and H12 represent directional
propagation. The rational factors have no term linear in $s$. Pole-free
factors give the Bergeron form, while fitted poles and residues give the
frequency-dependent form.
