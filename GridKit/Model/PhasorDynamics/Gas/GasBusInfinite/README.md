# GasBusInfinite

A fixed-pressure gas bus supplies whatever mass flow the connected devices
draw.

## Notes

None.

## Model Parameters

None.

### Parameter Validation

None.

### Model Derived Parameters

None.

## Model Ports

None.

## Model Variables

### Internal Variables

#### Differential

None.

#### Algebraic

None.

### External Variables

#### Differential

None.

#### Algebraic

None.

## Model Equations

### Internal Equations

#### Differential

None.

#### Algebraic

None.

### External Equations

None.

## Initialization

### Initial Values

Symbol | Units | JSON | Description          | Note
-------|-------|------|----------------------|---------------------------
$p$    | [Pa]  | `p`  | Initial bus pressure | Required; must be positive

A state file gives this entry for every gas bus, keyed by bus number.

## Monitors

Monitor | Units | Description  | Note
--------|-------|--------------|-----
`p`     | [Pa]  | Bus pressure |
