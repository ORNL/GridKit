# Partition file

```{contents} On this page
:local:
:depth: 1
```

A partition refers to buses in the [case](../INPUT_FORMAT.md) by number.
Set `partition_file` in the [solver settings](../../../../application/PhasorDynamics/solver.md)
to use it. See [TenGen](../../../../examples/PhasorDynamics/Partitions/TenGen/README.md)
and [WECC240](../../../../examples/PhasorDynamics/Partitions/WECC240/README.md).

{download}`TenGen.partition.json <../../../../../examples/PhasorDynamics/Partitions/TenGen/TenGen.partition.json>`

```{include} ../../../../../GridKit/Model/PhasorDynamics/Partition/README.md
:start-line: 1
:relative-images:
```

## C++ reader

{cpp:class}`~GridKit::PhasorDynamics::PartitionPlacement` assigns the buses and devices
to subsystems before the [system is built](../../../../api/systems.md#dynamic-simulation).

```{doxygenfunction} GridKit::PhasorDynamics::parsePartitionData(const std::filesystem::path&)
```

```{doxygenfunction} GridKit::PhasorDynamics::parsePartitionData(std::istream&)
```
