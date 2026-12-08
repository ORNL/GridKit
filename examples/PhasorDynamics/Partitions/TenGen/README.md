# TenGen Partitioned

This example runs the ten bus, nine generator system of the `TenGenGenrou`
integration test. `TenGen.partition.json` splits it into two partitions that
meet at bus 6.

Both studies apply a fault at bus 10 from 1.0 s to 1.1 s and only check that
the run completes. `TenGen.solver.json` solves the partitioned system as one
system with IDA through `DynamicSimulation`. When SUNDIALS provides the
partitioned DAE integrator, `TenGen.integrator.solver.json` runs the same fault
through `PartitionedDynamicSimulation`, with one partition per subsystem.
