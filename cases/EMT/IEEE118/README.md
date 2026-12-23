# IEEE 118-bus operating point

The [PSCAD IEEE 118 project](https://www.pscad.com/knowledge-base/article/29)
contains 113 connected busbars. Its numbering omits 9, 10, 87, 111 and 116.
This case preserves the numbers, 28 voltage sources, 91 fixed PQ loads,
nine transformers, two shunt banks and 172 transmission lines. The system
base is 100 MVA at 60 Hz.

The source EMFs include the 1 Ω drop at the specified terminal phasors and
power injections. Three times the project's per-phase demand gives each
[LoadPQ](../../../GridKit/Model/EMT/Component/Load/LoadPQ/README.md)
rating. A 10 ms voltage measurement and a 0.7 p.u. low-voltage transition
are assumed. The transformer ratios use the project winding voltages and
leakage reactance. The magnetizing current is $10^{-5}$ p.u.

Each `LineLumped` π section uses the positive-sequence `ManualYZ` data
once at the nominal 1 m length. With $Z_b=V_b^2/S_b$, the series elements
are $R=rZ_b$, $L=xZ_b/\omega$ and total shunt $C=b/(\omega Z_b)$.
The PSCAD lines use Bergeron propagation. The π model omits travel time
and sequence coupling. A balanced AC network solve initializes all phasors.

[Source and branch comparison](../../../examples/EMT/Validation/IEEE118/README.md)
