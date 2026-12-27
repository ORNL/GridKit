# Monitoring

The **Monitors** section of a component page lists the values it can report.
For example, see [GENROU](../GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/README.md#monitors).

The [case file](../GridKit/Model/PhasorDynamics/INPUT_FORMAT.md#monitors)
selects variables. In a [solver file](../application/PhasorDynamics/solver.md),
`dt_monitor` sets the sampling interval and `output_layout` selects wide
or long rows. The [PostgreSQL example](../examples/PhasorDynamics/DynamicSimulation/PostgreSQL/README.md)
uses long rows.

## Output

{cpp:class}`GridKit::Model::VariableMonitorController` collects the samples
from each {cpp:class}`~GridKit::Model::VariableMonitorBase`.

```{doxygenenum} GridKit::Model::VariableMonitorLayout
```

```{doxygenenum} GridKit::Model::VariableMonitorFormat
```

## Component monitor

```{doxygenclass} GridKit::Model::VariableMonitor< eval_type< scalar_type, index_type >, model_data_type >
:members:
```
