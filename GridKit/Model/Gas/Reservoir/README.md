# Reservoir

An ideal reservoir supplies or absorbs gas at constant pressure, a prescribed-pressure
boundary as in [Gyrya and Zlotnik, §4](https://arxiv.org/pdf/1803.00418#page=11).

## Block Diagram

![Device mass flows entering a reservoir at constant pressure p](../../../../docs/Figures/Gas/Reservoir/diagram.png)

Figure 1: Reservoir model.

## Model Parameters

None.

### Parameter Validation

None.

### Model Derived Parameters

None.

## Model Ports

Name | Port   | Description
-----|--------|-------------------------------------------------
`p`  | Output | Optional output of the reservoir pressure [p.u.]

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

### Coupling Terms

The reservoir sets $p$ at all connected terminals and reports it on the
optional `p` output.

## Initialization

### Initial Values

Symbol | Units  | JSON | Description        | Default Value | Note
-------|--------|------|--------------------|---------------|---------
$p$    | [p.u.] | `p`  | Reservoir pressure | -             | Positive

## Monitors

The reservoir connects to $n$ terminals.

Monitor | Units  | Description        | Note
--------|--------|--------------------|------------------------------
`p`     | [p.u.] | Reservoir pressure |
`m`     | [p.u.] | Supplied mass flow | $-\sum_{i=1}^{n} \Delta m_i$
