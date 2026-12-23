# MARS at fixed cell voltage

[ORNL/TM-2022/2572](https://info.ornl.gov/sites/publications/Files/Pub188750.pdf),
Tables 2, 5 and 6 and Figures 5–6, gives 220 kV AC, ±200 kV DC,
250 cells per arm and 1.6 kV per cell. Each arm has 111 PV, 37 storage
and 102 normal cells. [Mmc](../../../GridKit/Model/EMT/Component/Converter/Mmc/README.md)
holds the cell voltages fixed. Equal insertion within an arm leaves
three AC current states with $L_s+L_o/2=55$ mH.

The base case follows the lossless Figure 5. `MARSReduced.Losses` adds
the tabulated 0.83333 Ω grid and 0.1 Ω arm resistances. Both export
100 MW at zero Mvar on a 100 MVA base. The PV and storage orders of
+32.8 and −32.8 MW cancel. Instantaneous power balance determines the
DC current. The 0.7 Ω AC source and 1 Ω per rail are assumed. The
source EMFs include the operating-point drops.

See the [PSCAD comparisons](../../../examples/EMT/Validation/MARSReduced/README.md)
and the [dynamic cell case](../MARSPittsburg/README.md).
