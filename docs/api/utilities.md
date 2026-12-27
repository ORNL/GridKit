# Utilities

```{toctree}
:maxdepth: 1
:titlesonly:

Math functions <math>
Math equations <../GridKit/CommonMath>
concepts
```

## Command-line arguments

The [dispatch example](../examples/OptimalPowerFlow/EconomicDispatch/README.md)
parses its arguments with {cpp:class}`GridKit::Utilities::CliArgs`.
Use `get` or read the {cpp:class}`~GridKit::Utilities::ArgVector` directly.

| Result | Through `CliArgs` | Through `ArgVector` |
| --- | --- | --- |
| One string | `args.get(key)` | `args[key]()` |
| One number | `args.get<double>(key)` | `args[key].as<double>()` |
| Two strings | `args.get<2>(key)` | `args[key].as<2>()` |
| Two numbers | `args.get<double, 2>(key)` | `args[key].as<double, 2>()` |

## Logging and tests

Use {cpp:class}`GridKit::Utilities::Logger` for messages and
{cpp:class}`GridKit::Testing::TestingResults` for test results.

## Enum keys

```{doxygenfunction} GridKit::Utilities::enum_name
```

```{doxygenfunction} GridKit::Utilities::enum_size
```

```{doxygenfunction} GridKit::Utilities::enum_values
```
