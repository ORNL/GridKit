# EMT validation follow-up

- [ ] Check startup separately from the event response. PSCAD energizes
  the network from cold while GridKit starts from the case state. This
  affects the IEEE 118 source 65 trace, XFC300 first cycle and Pittsburg
  switched rail current.
- [ ] Investigate the [fixed-cell DC power ripple](MARSReduced/figures/MARSReduced.pdc.png)
  and [Pittsburg DC current during the three-phase fault with VSG](MARSPittsburg/figures/MARSPittsburg.ThreePhaseFault.VSG.idc.png).
  The latter has 38.3 A RMSE despite close terminal voltage agreement.
- [ ] Match network and converter detail before drawing speedup conclusions.
  PSCAD switches each charger. Some GridKit cases group chargers or use
  continuous duty. The XFC150 Bergeron case uses propagation on two of
  172 lines, and the XFC300 fault retains a π section on 7–8.
- [ ] Obtain the original PV curve, control gains, XFC150 placement and
  orders, and full Pittsburg network if available. Both reconstructions
  share assumptions about these inputs.

Seven registered checks cover the analytical RLC solution, Pittsburg
phasor voltages and XFC15 event voltages. The remaining waveform comparisons
require review. No full repository test run was performed for this change.
