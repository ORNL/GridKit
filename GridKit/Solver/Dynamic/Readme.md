# Dynamic Solvers

A collection of GridKit's "dynamic solvers" - integrators that can be used to simulate model systems.

## Rosenbrock

Rosenbrock is a family of dynamic solvers/integrators, which live in the files `Rosenbrock.hpp` and `Rosenbrock.cpp`. They are a type of _one-step_ integrator, meaning that the only information they need to correctly advance the simulation forward in time is the current state of the simulation. This means that the simulation can be carried out at a high order (meaning with larger/fewer steps) immediately after starting the simulation or introducing events such as faults.

Rosenbrock solvers are designed for solving DAEs in the semi-explicit form
```math
M \dot{y} = f(t, y),
```
where $`M`$ is a singular _mass matrix_, and $`f`$ is the _right-hand-side function_. Together, these make up the _model_. GridKit is set up to model DAEs in fully-implicit form
```math
F(t, y, \dot{y}) = 0,
```
where $`F`$ is the _residual function_. However, most (if not all) models in GridKit have a residual function of the form
```math
F(t, y, \dot{y}) \doteq \tilde{f}(y) - M \dot{y},
```
for some model function $`\tilde{f}`$. When solved, a solution to this DAE will also be a solution to the DAE
```math
M \dot{y} = \tilde{f}(y),
```
so we can instead solve this alternate form of the DAE using Rosenbrock with
```math
f(t,y) = \tilde{f}(y) = F(t, y, 0).
```
If Rosenbrock solvers are applied to a system that contains components which are not modeled in this form, they will fail. A Rosenbrock method which is able to solve general fully implicit DAEs would have several compromises to make, so we instead apply the easier situation that applies to GridKit in its entirety for now.

Rosenbrock solvers are able to achieve their order by computing internal approximations called stages. Each stage is computed by solving
```math
\left(J - \frac{1}{h\gamma} M\right)u_i = -f \left(t_0 + \alpha_ih, y_0 + \sum_{j = 1}^{i - 1} a_{ij}u_j\right) - M \sum_{j=1}^{i-1} \left(\frac{c_{ij}}{h}\right)u_j,
```
for the stage $`u_i`$, where $`y_0`$ is the current/initial state of the simulation, $`h`$ is the step size (how far the simulation is attempting to move forward), $`J = \left.\frac{\mathrm{d} f}{\mathrm{d} y}\right|_{y = y_0}`$, and the coefficients $`\alpha, a, c`$ vary from method to method. After each stage is computed, the state of the simulation at the next step (forward in time by $`h`$) is computed as
```math
y_1 = y_0 + \sum_{j = 1}^sm_ju_j,
```
where the coefficients $`m`$ vary from method to method. The particular choice of the number of stages, along with the coefficients $`\alpha, a, c, m`$ decides the order of the method.

### Cost

The cost of computing a step of Rosenbrock is very straightforward (one of the benefits of Rosenbrock):

- one Jacobian evaluation and decomposition (can be alleviated if the method supports time-delay Jacobians, discussed later), and
- one right-hand-side function evaluation and Jacobian solve per stage.

The Jacobian evaluation is a double-edged sword: we know we will never need to evaluate the Jacobian multiple times during a step, but we also need to evaluate the Jacobian every single step. We also know we only need one Jacobian solve per stage, but these Jacobian solves need to be very accurate - inaccurate Jacobian solves can cause drops in order and stability, causing large errors in the solution.

### Embedded error estimator

To decide which step sizes $`h`$ we need to take to advance the simulation, we use an adaptive step size controller which predicts how much error is made by the integrator, and ask it to keep that error below a certain amount (called the tolerance). To do this, the controller needs the ability to estimate how much error is being made by the integrator. Some Rosenbrock methods come with an _embedded error estimator_, which allows the integrator to estimate this with no additional cost --- specifically, zero model evaluations and linear solves.

After a step is taken and the stages are computed, we can compute the error estimator
```math
\hat{e} = \sum_{i = 1}^s e_i u_i.
```

### Dense Output

Some Rosenbrock methods support a feature called dense output. The main advantage of using a high-order integrator is being able to take larger steps while still meeting accuracy constraints. However, if you require the integrator to produce solutions at the times at which you need to observe the state of the system (output times), this will constrain the size of the steps the integrator can take. Ideally, you'd like the integrator to continue to take large step sizes, reducing the overall number of steps, while still being able to generate the state of the simulation at your required output times. Dense output does exactly this --- an integrator with dense output not only produces the state of the simulation at the end of a given step, but it also produces a set of interpolation nodes throughout the step. It does this with little to no additional cost --- specifically, zero model evaluations and linear solves.

After a step is taken and the stages for that step are computed, we can compute a set of interpolation nodes as
```math
\hat{y}_i = \sum_{j = 1}^s h_{i,j} u_j,
```
where $`h`$ are coefficients given by the method. These nodes allow us to evaluate the state of the simulation at any point $`\theta \in [0,1]`$ (where 0 is the start of the step and 1 is the end of the step) as
```math
y(\theta) = (1-\theta) y_0 + \theta y_1 + (\theta)(1 - \theta) \left(\sum_{i = 0}^{p - 3} \hat{y}_i \theta^i \right).
```

The strategy for advancing the simulation then becomes:
- Step normally to meet accuracy constraints
- Check to see if we just stepped over any output times
- If we did step over any output times, evaluate the interpolation nodes
- For each output time we stepped over, use the interpolation nodes to generate the state of the simulation at that time

Note that low-order methods (3 or below) have a dense output using Hermite interpolation. This new type of interpolation is only need for higher-order methods.

### Time Delay Jacobians

For some simulations, the cost of evaluating and decomposing the Jacobian of the simulation dominates the overall simulation time. The property of Rosenbrock methods needing a Jacobian decomposition every step can help when we take very large steps (and may need to refresh the Jacobian more often), but can hurt us when taking small steps (where Newton-solver-based methods can afford to re-use Jacobians from previous steps).

Some Rosenbrock methods come with the additional property of being able to use Jacobians from previous steps (called time delay Jacobians) without losing order or stability. This property usually comes with the cost of requiring additional stages - meaning fewer Jacobians evaluations but more right-hand-side function evaluations. For that reason, you would only want to use these methods on simulations where the time to construct and decompose Jacobians dominates.

Since the actual matrix being decomposed is $`\left(J - \frac{1}{h\gamma} M\right)`$, using this feature requires that $`h`$ (the step size) stay constant. If $`h`$ would normally decrease, there is nothing we can do about that - we need to decrease $`h`$ to meet accuracy. So the only case where this feature is usable is when $`h`$ would _increase_ - in that case, we can prevent $`h`$ from increasing and over-meet accuracy constraints. But this comes at the cost of taking more steps. For that reason, we only employ this feature when $`h`$ would not increase that much.

### List of available Rosenbrock methods in GridKit

| Method Name             | Order | Additional Properties                  |
|-------------------------|-------|----------------------------------------|
| Linearly-Implicit Euler | 1     |                                        |
| RODAS5                  | 5     | Embedded Error Estimator, Dense Output |
