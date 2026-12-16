# Texas7kCoupled

The synthetic Texas7k electric network has 6,717 buses. Its gas network has
727 junctions, 1,668 trading hubs, 32 compressors and 2,471 pipes. At 108
delivery nodes, 418 GGOV1 governors request fuel from individual Injections
and use the delivered mass flow to drive their turbines.

Each fuel Injection regulates at 90% of its initial node pressure. The
processing plant at node 699 supplies fixed flow. Pipe parameters follow
the [standalone gas case](../Texas7k/README.md).

Initial fuel withdrawals are estimates. The
[synthetic heat-rate table](gen_heat_rates_gridkit.csv) uses different generator
IDs, so the rates were assigned to the coupled units as described in the case
header.
