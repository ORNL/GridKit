# IEEE 9-bus transmission network

This is the 60 Hz, 100 MVA [PSCAD IEEE 9-bus system](https://www.pscad.com/knowledge-base/article/25)
before charger substitution. Three sources behind 1 Ω feed the 230 kV
network through transformers with leakage reactances 0.0576, 0.0625 and
0.0586 p.u. Source EMFs include the calculated drop at the published
terminal conditions. The transformer magnetizing current is 0.001%.

Each line uses a single uncoupled π section with the positive-sequence
$R$, $X$ and total $B$ in Table 2 of the [technical note](https://www.pscad.com/knowledge-base/download/ieee_9_bus_technical_note.pdf).
The project uses a nominal length of one metre. At $Z_b=529$ Ω, the
section has $R Z_b$, $L=X Z_b/\omega$ and $C=B/(\omega Z_b)$.

The three parallel RL loads draw 125 + j50, 90 + j30 and 100 + j35 MVA
at buses 5, 6 and 8 at the solved operating point. This impedance
equivalent is for the [steady-state comparison](../../../examples/EMT/Validation/IEEE9/README.md).
[XFC300](../XFC300/README.md) replaces all three loads.
