# State file

```{contents} On this page
:local:
:depth: 1
```

In the [three-bus example](../../../formats/index.md#three-bus-example),
`state_file` in the [solver settings](../../../application/PhasorDynamics/solver.md)
selects initial values for the [case](INPUT_FORMAT.md).

```{include} ../../../../GridKit/Model/PhasorDynamics/STATE.md
:start-line: 1
:relative-images:
```

## C++ reader

```{doxygenfunction} GridKit::PhasorDynamics::applyState(const std::filesystem::path&, SystemModelData<double, size_t>&)
```
