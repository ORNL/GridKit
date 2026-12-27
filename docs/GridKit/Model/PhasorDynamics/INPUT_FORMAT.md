# Case file

```{contents} On this page
:local:
:depth: 1
```

A `.case.json` file defines the network. The [three-bus example](../../../formats/index.md#three-bus-example)
pairs one case with a [state](STATE.md) and a [solver file](../../../application/PhasorDynamics/solver.md).

The device classes below are for Phasor Dynamics.
[Optimal Power Flow](../OptimalPowerFlow/README.md#data) uses its own set of classes and parameters.

```{include} ../../../../GridKit/Model/PhasorDynamics/INPUT_FORMAT.md
:start-line: 1
:relative-images:
```


## C++ readers

### Phasor Dynamics

```{doxygenfunction} GridKit::PhasorDynamics::parseSystemModelData(const std::filesystem::path&)
```

```{doxygenfunction} GridKit::PhasorDynamics::parseSystemModelData(std::istream&)
```

```{doxygenfunction} GridKit::PhasorDynamics::parseSystemModelData(std::istream&&)
```

### Optimal Power Flow

```{doxygenfunction} GridKit::OptimalPowerFlow::parseSystemModelData(const std::filesystem::path&)
```

```{doxygenfunction} GridKit::OptimalPowerFlow::parseSystemModelData(std::istream&)
```
