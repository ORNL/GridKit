# Controller Models

A controller model is the residuals of a controller in its own per unit. A
model family gives it the units and the connections of its signals.

## Contract

`<Name>.hpp` declares and `<Name>Impl.hpp` defines `struct <Name>` in
`GridKit::Model::Controller`:

Member | Description
------ | -----------
`Parameters`, `Inputs`, `InternalVariables` | Enumerations, whose names are those of the input files
Parameter members, `PARAMETERS` | Parameters with their defaults, and the member of each parameter
`setDerivedParameters()` | Sets the derived members
`verify(checks)` | Adds the failed checks of the parameters
`internalResidual(y, yp, u, f)` | Residuals `f` of the internal variables `y`, with derivatives `yp` and inputs `u`

A rotor speed input is the deviation from synchronous speed. Powers and
currents are on the rating of the controller.

## Models

Model | Description | Equations
----- | ----------- | ---------
`Esdc1a` | IEEE type DC1A excitation system | [ESDC1A](../PhasorDynamics/Exciter/ESDC1A/README.md)
`Esst1a` | IEEE type ST1A excitation system | [ESST1A](../PhasorDynamics/Exciter/ESST1A/README.md)
`Esst4b` | IEEE type ST4B excitation system | [ESST4B](../PhasorDynamics/Exciter/ESST4B/README.md)
`Exst1Pti` | Static excitation system | [EXST1-PTI](../PhasorDynamics/Exciter/EXST1-PTI/README.md)
`GastPti` | Gas turbine governor | [GASTPTI](../PhasorDynamics/Governor/GASTPTI/README.md)
`Ggov1` | General purpose turbine governor | [GGOV1](../PhasorDynamics/Governor/GGOV1/README.md)
`Hygov` | Hydro turbine governor | [HYGOV](../PhasorDynamics/Governor/HYGOV/README.md)
`Ieeeg1` | IEEE type 1 steam turbine governor | [IEEEG1](../PhasorDynamics/Governor/IEEEG1/README.md)
`Ieeest` | IEEE power system stabilizer | [IEEEST](../PhasorDynamics/Stabilizer/IEEEST/README.md)
`Ieeet1` | IEEE type 1 excitation system | [IEEET1](../PhasorDynamics/Exciter/IEEET1/README.md)
`Reeca` | Renewable energy electrical control with voltage-dependent current limits | [REECA](../PhasorDynamics/Controller/REECA/README.md)
`Reecb` | Renewable energy electrical control | [REECB](../PhasorDynamics/Controller/REECB/README.md)
`Repca` | Renewable energy plant control | [REPCA](../PhasorDynamics/Controller/REPCA/README.md)
`SexsPti` | Simplified excitation system | [SEXS-PTI](../PhasorDynamics/Exciter/SEXS-PTI/README.md)
`Tgov1` | Steam turbine governor | [Tgov1](../PhasorDynamics/Governor/Tgov1/README.md)

`Reecb` requires a positive `Vref0`, and `Esdc1a` and `Ieeet1` a nonzero
`Ke`. The `db2` of `Hygov` and the `Vcl`, `Vcu` and `Tdelay` of `Ieeest` must
be zero.
