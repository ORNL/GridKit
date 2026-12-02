# Bus

Steady state of the PhasorDynamics [Bus](../../PhasorDynamics/Bus/README.md):
its voltage in Cartesian coordinates and its power balance. A port to the bus
reads its voltage and contributes to its balance.

## Model Parameters

None. The system gives a bus its voltage magnitude limits $V^{\min}$ and
$V^{\max}$, which are 0 and unbounded until then, and makes the first bus of
the case the angle reference.

### Parameter Validation

- $V^{\min} \ge 0$
- $V^{\max} \ge V^{\min}$

### Model Derived Parameters

None.

## Model Ports

None.

## Model Variables

### Internal Variables

Symbol         | Units  | Description       | Note
---------------|--------|-------------------|-----
$V_\mathrm{r}$ | [p.u.] | Real voltage      |
$V_\mathrm{i}$ | [p.u.] | Imaginary voltage |

### External Variables

None.

## Model Equations

### Objective

None.

### Internal Constraints

#### Equality

Power balance:

```math
\begin{aligned}
0 &= \Delta P^\mathrm{bus} \\
0 &= \Delta Q^\mathrm{bus}
\end{aligned}
```

At a reference bus:

```math
0 = V_\mathrm{i}
```

#### Inequality

```math
(V^{\min})^2 \le V_\mathrm{r}^2 + V_\mathrm{i}^2 \le (V^{\max})^2
```

### External Constraints

None.

## Initialization

With the angle $\theta$ that the system gives the bus, which is zero until
then:

```math
\begin{aligned}
V_\mathrm{r} &\leftarrow \cos\theta \\
V_\mathrm{i} &\leftarrow \sin\theta
\end{aligned}
```
