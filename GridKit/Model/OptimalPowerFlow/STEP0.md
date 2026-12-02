# Step 0: GENROU

Proposal. Nothing here is applied or compiled. The kernel arithmetic is the one
commit `2135a06a3` built and solved, with $X''_q$ written where the
PhasorDynamics model has it.

## As implemented

The code in the tree follows this proposal with these differences. Where the
snippets below disagree with the tree, the tree is right.

- The saturation coefficient is a fifth internal variable, `KSAT`, with its own
  equality `SATURATION`, as $k_\mathrm{sat}$ is a variable of the
  PhasorDynamics GENROU. Written inside the field equation, as below, the
  Hessian by Enzyme did not finish compiling in 14 minutes; as a variable the
  file compiles in 8 seconds.
- The constraints are `MECHANICAL`, `FIELD`, `SATURATION`, `IM2`, so the limit
  is still last.
- $S_A$ and $S_B$ are computed with the lines of the PhasorDynamics model, not
  `std::min`, which the formatter splits badly.
- README parameter wording and typical values are those of the PhasorDynamics
  GENROU README.
- The tests keep behavior checks only; no solved numbers are pinned.

One model, `Genrou`: the steady-state equations of the PhasorDynamics GENROU,
solved with `Bus`, `Branch` and `Load` as they are, in a three-bus case that
is made up for the purpose.

- `Genrou` follows `Generator` file for file: its own `GenrouData.hpp`, the
  family `ComponentData`, the parser and `addDevice` as they are.
- It owns its terminal current, its mechanical power and its field voltage.
  Two equalities are the steady-state equations.
- One limit, a current magnitude of 1 p.u. on the machine base. It is a
  placeholder, and section 7 lists the lines that remove it.
- No signals, no controllers, no PhasorDynamics case, no state file.

## 1. Files

```
GridKit/Constants.hpp                                  MEGA
GridKit/Model/OptimalPowerFlow/
  Component.hpp                                        power bases, qramp
  CMakeLists.txt                                       one subdirectory
  README.md                                            one class in the Data list
  SystemModelData.hpp                                  genrou list
  SystemModelDataJSONParser.hpp                        class Genrou
  SystemModel.hpp  SystemModelImpl.hpp                 add the machines, getGenrou
  SynchronousMachine/
    CMakeLists.txt
    GENROU/
      CMakeLists.txt  README.md  GenrouData.hpp  Genrou.hpp  GenrouImpl.hpp
      GenrouEnzyme.cpp  GenrouDependencyTracking.cpp
docs/GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENROU/README.md
tests/UnitTests/OptimalPowerFlow/
  SystemTestData.hpp                                   the case
  ComponentTests.hpp  runComponentTests.cpp
  IpoptTests.hpp  runIpoptTests.cpp
CHANGELOG.md                                           one line
```

## 2. Shared changes

### `GridKit/Constants.hpp`

```diff
   template <typename RealT>
   inline constexpr RealT MINUS_ONE = -1.0;
+
+  template <typename RealT>
+  inline constexpr RealT MEGA = 1.0e6;
 } // namespace GridKit
```

### `GridKit/Model/OptimalPowerFlow/Component.hpp`

The power bases have the PhasorDynamics names. The system sets the system base
after it constructs a device, and a model sets its own base in
`setDerivedParameters()`. `qramp` is the form `2135a06a3` needed for a Hessian
by Enzyme; the CommonMath `qramp` is not touched.

```diff
 #pragma once

+#include <cmath>
 #include <cstddef>
 #include <limits>
 #include <numeric>
 #include <string>
 #include <type_traits>
 #include <vector>

+#include <GridKit/CommonMath.hpp>
 #include <GridKit/Constants.hpp>
 #include <GridKit/LinearAlgebra/Vector/Vector.hpp>
```

```diff
     /// Limit of a variable or inequality without one
     template <typename RealT>
     inline constexpr RealT UNBOUNDED = std::numeric_limits<RealT>::infinity();

+    /// Argument beyond which `tanh` is one in double precision
+    template <typename RealT>
+    inline constexpr RealT TANH_SATURATED = 20.0;
+
+    /**
+     * @brief Quadratic ramp of CommonMath for a Hessian by Enzyme
+     *
+     * Written as a sum, so that the second derivative has a constant term,
+     * which Enzyme sparsification needs. The `tanh` argument is bounded where
+     * `tanh` is one, so that the second derivative is finite.
+     *
+     * @param[in] x - input signal
+     * @return value of the quadratic ramp
+     */
+    template <class ScalarT>
+    __attribute__((always_inline)) inline ScalarT qramp(const ScalarT x)
+    {
+      using RealT = typename GridKit::ScalarTraits<ScalarT>::RealT;
+
+      const ScalarT argument    = HALF<RealT> * Math::MU<RealT> * x;
+      const ScalarT bounded     = HALF<RealT> * (std::abs(argument + TANH_SATURATED<RealT>) - std::abs(argument - TANH_SATURATED<RealT>));
+      const ScalarT half_square = HALF<RealT> * x * x;
+      return half_square + half_square * std::tanh(bounded);
+    }
+
     template <typename scalar_type, typename index_type>
     class Component;
```

```diff
       /// Read and add to the blocks of `component` from `offset` at `port`
       int connect(IdxT port, Component& component, const Block& offset = {});

+      /// Set the system power base in VA
+      void setSystemBase(RealT va_system_base)
+      {
+        va_system_base_ = va_system_base;
+      }
+
       /// Nothing to allocate, since the system binds a component to its blocks
```

```diff
       /// Sizes from the enumerations of `ModelT`
       template <ComponentKernels<scalar_type, index_type> ModelT>
       Component(std::type_identity<ModelT>, std::string id);

+      /// Set the component power base in VA
+      void setComponentBase(RealT va_component_base)
+      {
+        va_component_base_ = va_component_base;
+      }
+
+      template <typename value_type>
+      value_type toComponentBase(value_type value) const
+      {
+        return value * (va_system_base_ / va_component_base_);
+      }
+
+      template <typename value_type>
+      value_type toSystemBase(value_type value) const
+      {
+        return value * (va_component_base_ / va_system_base_);
+      }
+
       // Enzyme derivatives of the derived model
```

```diff
       using EvaluatorT::x_;
       using EvaluatorT::x_lower_;
       using EvaluatorT::x_upper_;

+      RealT va_system_base_{100.0e6};
+      RealT va_component_base_{0};
+
     private:
```

### `GridKit/Model/OptimalPowerFlow/CMakeLists.txt`

```diff
   add_subdirectory(Generator)
   add_subdirectory(Load)
+  add_subdirectory(SynchronousMachine)
```

`SynchronousMachine/CMakeLists.txt`:

```cmake
add_subdirectory(GENROU)
```

## 3. GENROU, every file

### `SynchronousMachine/GENROU/README.md`

````markdown
# GENROU

Steady state of the PhasorDynamics
[GENROU](../../../PhasorDynamics/SynchronousMachine/GENROU/README.md): the
mechanical power and field voltage that its terminal current requires.

## Model Parameters

Symbol            | Units  | Data         | Description                       | Typical Value | Note
------------------|--------|--------------|-----------------------------------|---------------|-----
$R_\mathrm{a}$    | [p.u.] | `Ra`         | Winding resistance                | 0             | Default 0
$X_d$             | [p.u.] | `Xd`         | Direct axis synchronous reactance | 2.1           | Default 2.1
$X''_d$           | [p.u.] | `Xdpp`       | Direct axis subtransient reactance | 0.18         | Default 0.18
$X_q$             | [p.u.] | `Xq`         | Quadrature axis synchronous reactance | 2.0       | Default 0.5
$X''_q$           | [p.u.] | `Xqpp`       | Quadrature axis subtransient reactance | 0.18     | Default 0.18
$X_\ell$          | [p.u.] | `Xl`         | Stator leakage reactance          | 0.15          | Default 0.15
$S_{10}$          | [-]    | `S10`        | Saturation factor at 1.0 p.u. flux | 0.1          | Default 0
$S_{12}$          | [-]    | `S12`        | Saturation factor at 1.2 p.u. flux | 0.4          | Default 0
$S^\mathrm{base}$ | [MVA]  | `mva`        | Machine power base                | 100           | Default 100
$u$               | [-]    | `in_service` | Service status                    |               | Default true

Reactances and the resistance are on the machine base.

### Parameter Validation

- $S^\mathrm{base} > 0$

### Model Derived Parameters

```math
\begin{aligned}
S_A &= \min\left(\dfrac{1.2\sqrt{S_{10}/S_{12}} + 1}{\sqrt{S_{10}/S_{12}} + 1},
                 \dfrac{1.2\sqrt{S_{10}/S_{12}} - 1}{\sqrt{S_{10}/S_{12}} - 1}\right) \\
S_B &= \dfrac{S_{12}}{(S_A - 1.2)^2} \\
X_{qd} &= \dfrac{X_q - X_\ell}{X_d - X_\ell}
\end{aligned}
```

When $S_{12} = 0$, $S_A = S_B = 0$. The system gives $S^\mathrm{sys}$.

## Model Ports

Name  | Port | Description
------|------|------------
`bus` | Bus  | Port bus

## Model Variables

### Internal Variables

Symbol          | Units  | Description                    | Note
----------------|--------|--------------------------------|-------------
$I_\mathrm{r}$  | [p.u.] | Real current into the bus      | Machine base
$I_\mathrm{i}$  | [p.u.] | Imaginary current into the bus | Machine base
$P_\mathrm{m}$  | [p.u.] | Mechanical power               | System base
$E_\mathrm{fd}$ | [p.u.] | Field voltage                  | Machine base

### External Variables

Symbol         | Units  | Description       | Note
---------------|--------|-------------------|-----------------
$V_\mathrm{r}$ | [p.u.] | Real voltage      | Owned by the bus
$V_\mathrm{i}$ | [p.u.] | Imaginary voltage | Owned by the bus

## Model Equations

Smooth functions: [`qramp`](../../../../CommonMath.md#quadratic-ramp).

```math
\begin{aligned}
\psi_\mathrm{r} &= V_\mathrm{r} + R_\mathrm{a} I_\mathrm{r} - X''_q I_\mathrm{i} \\
\psi_\mathrm{i} &= V_\mathrm{i} + R_\mathrm{a} I_\mathrm{i} + X''_q I_\mathrm{r} \\
k_\mathrm{sat} &= S_B \text{qramp}\left(\sqrt{\psi_\mathrm{r}^2 + \psi_\mathrm{i}^2} - S_A\right) \\
k_q &= 1 + X_{qd} k_\mathrm{sat} \\
X_E &= k_q X''_d + X_q - X''_q \\
E_\mathrm{r} &= k_q (V_\mathrm{r} + R_\mathrm{a} I_\mathrm{r}) - X_E I_\mathrm{i} \\
E_\mathrm{i} &= k_q (V_\mathrm{i} + R_\mathrm{a} I_\mathrm{i}) + X_E I_\mathrm{r} \\
E &= \sqrt{E_\mathrm{r}^2 + E_\mathrm{i}^2} \\
I_d &= \dfrac{1}{E} (I_\mathrm{r} E_\mathrm{i} - I_\mathrm{i} E_\mathrm{r}) \\
\psi''_d &= \dfrac{1}{E} (\psi_\mathrm{r} E_\mathrm{r} + \psi_\mathrm{i} E_\mathrm{i})
\end{aligned}
```

### Objective

```math
\begin{aligned}
f &\mathrel{+}= u \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} (I_\mathrm{r}^2 + I_\mathrm{i}^2)
\end{aligned}
```

### Internal Constraints

#### Equality

```math
\begin{aligned}
0 &= -P_\mathrm{m} + \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} (V_\mathrm{r} I_\mathrm{r} + V_\mathrm{i} I_\mathrm{i} + R_\mathrm{a} (I_\mathrm{r}^2 + I_\mathrm{i}^2)) \\
0 &= -E_\mathrm{fd} + (1 + k_\mathrm{sat}) \psi''_d + (X_d - X''_d) I_d
\end{aligned}
```

Out of service:

```math
\begin{aligned}
0 &= I_\mathrm{r} \\
0 &= I_\mathrm{i}
\end{aligned}
```

#### Inequality

```math
\begin{aligned}
I_\mathrm{r}^2 + I_\mathrm{i}^2 &\le 1
\end{aligned}
```

### External Constraints

Power into the bus, added to its balance:

```math
\begin{aligned}
\Delta P^\mathrm{bus} &\mathrel{+}= \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} (V_\mathrm{r} I_\mathrm{r} + V_\mathrm{i} I_\mathrm{i}) \\
\Delta Q^\mathrm{bus} &\mathrel{+}= \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} (V_\mathrm{i} I_\mathrm{r} - V_\mathrm{r} I_\mathrm{i})
\end{aligned}
```

## Initialization

```math
\begin{aligned}
I_\mathrm{r} &\leftarrow 0 \\
I_\mathrm{i} &\leftarrow 0 \\
P_\mathrm{m} &\leftarrow 0 \\
E_\mathrm{fd} &\leftarrow 1
\end{aligned}
```
````

Where the equations come from: they are the `initialize()` of the
PhasorDynamics GENROU with the rotor angle eliminated.
$E_\mathrm{r} + jE_\mathrm{i}$ is the phasor whose angle is $\delta$ there, so
$\cos\delta = E_\mathrm{r}/E$ and $\sin\delta = E_\mathrm{i}/E$. The first
equality is its `pmech_set_` (the air-gap power, on the system base) and the
second its `efd_set_`, in which the $X_{d3}$ term is zero at steady state.

### `SynchronousMachine/GENROU/GenrouData.hpp`

```cpp
/**
 * @file GenrouData.hpp
 * @brief Modeling data for optimal power flow round-rotor machines.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Parameters for a round-rotor machine
    enum class GenrouParameters : size_t
    {
      Ra,         ///< \f$R_\mathrm{a}\f$ Winding resistance [p.u.]
      Xd,         ///< \f$X_d\f$ Direct axis synchronous reactance [p.u.]
      Xdpp,       ///< \f$X''_d\f$ Direct axis subtransient reactance [p.u.]
      Xq,         ///< \f$X_q\f$ Quadrature axis synchronous reactance [p.u.]
      Xqpp,       ///< \f$X''_q\f$ Quadrature axis subtransient reactance [p.u.]
      Xl,         ///< \f$X_\ell\f$ Stator leakage reactance [p.u.]
      S10,        ///< \f$S_{10}\f$ Saturation factor at 1.0 p.u. flux
      S12,        ///< \f$S_{12}\f$ Saturation factor at 1.2 p.u. flux
      mva,        ///< \f$S^\mathrm{base}\f$ Machine power base [MVA]
      in_service, ///< \f$u\f$ Service status
    };

    /// Ports of a round-rotor machine
    enum class GenrouPorts : size_t
    {
      bus, ///< Port bus
    };

    /// Data of a `Genrou`
    template <typename real_type, typename index_type>
    using GenrouData = ComponentData<real_type, index_type, GenrouParameters, GenrouPorts>;
  } // namespace OptimalPowerFlow
} // namespace GridKit
```

### `SynchronousMachine/GENROU/Genrou.hpp`

```cpp
/**
 * @file Genrou.hpp
 * @brief Declaration of an optimal power flow round-rotor machine.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENROU/GenrouData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Internal variables of a `Genrou`
    enum class GenrouInternalVariables : size_t
    {
      IR,  ///< \f$I_\mathrm{r}\f$ Real current into the bus on the machine base [p.u.]
      II,  ///< \f$I_\mathrm{i}\f$ Imaginary current into the bus on the machine base [p.u.]
      PM,  ///< \f$P_\mathrm{m}\f$ Mechanical power on the system base [p.u.]
      EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage [p.u.]
    };

    /// External variables of a `Genrou`, the voltage of its bus
    enum class GenrouExternalVariables : size_t
    {
      VR, ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
      VI, ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
    };

    /// Internal constraints of a `Genrou`, its steady-state equations first
    enum class GenrouInternalConstraints : size_t
    {
      MECHANICAL, ///< Mechanical power that the terminal current requires [p.u.]
      FIELD,      ///< Field voltage that the terminal current requires [p.u.]
      IM2,        ///< \f$I_\mathrm{r}^2 + I_\mathrm{i}^2\f$ Squared current magnitude [p.u.]
    };

    /// External constraint contributions of a `Genrou`, the power into its bus
    enum class GenrouExternalConstraints : size_t
    {
      DP, ///< \f$\Delta P^\mathrm{bus}\f$ Active power into the bus [p.u.]
      DQ, ///< \f$\Delta Q^\mathrm{bus}\f$ Reactive power into the bus [p.u.]
    };

    /**
     * @brief Round-rotor synchronous machine at steady state: the mechanical
     * power and field voltage that its terminal current requires
     */
    template <typename scalar_type, typename index_type>
    class Genrou final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using ModelDataT = GenrouData<RealT, IdxT>;
      using BusT       = Bus<scalar_type, index_type>;

      using ComponentT::g_upper_;
      using ComponentT::tag_;
      using ComponentT::x_;
      using ComponentT::x_lower_;
      using ComponentT::x_upper_;

    public:
      using InternalVariablesT   = GenrouInternalVariables;
      using ExternalVariablesT   = GenrouExternalVariables;
      using InternalConstraintsT = GenrouInternalConstraints;
      using ExternalConstraintsT = GenrouExternalConstraints;

      static constexpr std::array<IdxT, Utilities::enum_size<GenrouPorts>()> NUM_PORT_VARIABLES{
          BusT::NUM_SHARED_VARIABLES};
      static constexpr std::array<IdxT, Utilities::enum_size<GenrouPorts>()> NUM_PORT_CONSTRAINTS{
          BusT::NUM_SHARED_CONSTRAINTS};

      explicit Genrou(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        tagInequality() override;
      int                        initialize() override;

      int evaluateGradient() override;
      int evaluateJacobian() override;
      int evaluateHessian(RealT sigma) override;

      [[gnu::always_inline]] ScalarT objective(const ScalarT* x, const ScalarT* external) const override;
      [[gnu::always_inline]] void    internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;
      [[gnu::always_inline]] void    externalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

      /// Real current into the bus on the system base [p.u.]
      ScalarT Ir() const
      {
        return this->toSystemBase(x_.getData()[static_cast<size_t>(GenrouInternalVariables::IR)]);
      }

      /// Imaginary current into the bus on the system base [p.u.]
      ScalarT Ii() const
      {
        return this->toSystemBase(x_.getData()[static_cast<size_t>(GenrouInternalVariables::II)]);
      }

      /// Mechanical power on the system base [p.u.]
      const ScalarT& Pm() const
      {
        return x_.getData()[static_cast<size_t>(GenrouInternalVariables::PM)];
      }

      /// Field voltage [p.u.]
      const ScalarT& Efd() const
      {
        return x_.getData()[static_cast<size_t>(GenrouInternalVariables::EFD)];
      }

    private:
      void initializeParameters(const ModelDataT& data);
      void setDerivedParameters();

      /// Flux of the `S12` saturation factor [p.u.]
      static constexpr RealT S12_FLUX{1.2};

      /// Placeholder current magnitude limit on the machine base [p.u.]
      static constexpr RealT IMAX{1.0};

      RealT Ra_{0.0};
      RealT Xd_{2.1};
      RealT Xdpp_{0.18};
      RealT Xq_{0.5};
      RealT Xqpp_{0.18};
      RealT Xl_{0.15};
      RealT S10_{0.0};
      RealT S12_{0.0};
      RealT mva_{100.0};
      bool  in_service_{true};

      RealT SA_{ZERO<RealT>};
      RealT SB_{ZERO<RealT>};
      RealT Xqd_{ZERO<RealT>};
      RealT u_{ONE<RealT>}; ///< Service status as a factor
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
```

The parameter defaults are those of the PhasorDynamics `Genrou`.

### `SynchronousMachine/GENROU/GenrouImpl.hpp`

```cpp
/**
 * @file GenrouImpl.hpp
 * @brief Definition of an optimal power flow round-rotor machine.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENROU/Genrou.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type>
    Genrou<scalar_type, index_type>::Genrou(const ModelDataT& data)
      : ComponentT(std::type_identity<Genrou>{}, data.id)
    {
      initializeParameters(data);
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Genrou<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Genrou");
      checks.check(mva_ > ZERO<RealT>, "mva must be positive");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::tagInequality()
    {
      const auto MECHANICAL = static_cast<size_t>(GenrouInternalConstraints::MECHANICAL);
      const auto FIELD      = static_cast<size_t>(GenrouInternalConstraints::FIELD);
      const auto IM2        = static_cast<size_t>(GenrouInternalConstraints::IM2);

      tag_[MECHANICAL] = false;
      tag_[FIELD]      = false;
      tag_[IM2]        = true;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::initialize()
    {
      const auto IR  = static_cast<size_t>(GenrouInternalVariables::IR);
      const auto II  = static_cast<size_t>(GenrouInternalVariables::II);
      const auto EFD = static_cast<size_t>(GenrouInternalVariables::EFD);
      const auto IM2 = static_cast<size_t>(GenrouInternalConstraints::IM2);

      ScalarT* x       = x_.getData();
      RealT*   x_lower = x_lower_.getData();
      RealT*   x_upper = x_upper_.getData();
      RealT*   g_upper = g_upper_.getData();

      x[EFD] = ONE<RealT>;

      g_upper[IM2] = IMAX * IMAX;

      if (!in_service_)
      {
        x_lower[IR] = ZERO<RealT>;
        x_upper[IR] = ZERO<RealT>;
        x_lower[II] = ZERO<RealT>;
        x_upper[II] = ZERO<RealT>;
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] typename Genrou<scalar_type, index_type>::ScalarT
    Genrou<scalar_type, index_type>::objective(const ScalarT* x, [[maybe_unused]] const ScalarT* external) const
    {
      const auto IR = static_cast<size_t>(GenrouInternalVariables::IR);
      const auto II = static_cast<size_t>(GenrouInternalVariables::II);

      return u_ * this->toSystemBase(x[IR] * x[IR] + x[II] * x[II]);
    }

    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] void
    Genrou<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                         const ScalarT* external,
                                                         ScalarT*       g) const
    {
      const auto IR         = static_cast<size_t>(GenrouInternalVariables::IR);
      const auto II         = static_cast<size_t>(GenrouInternalVariables::II);
      const auto PM         = static_cast<size_t>(GenrouInternalVariables::PM);
      const auto EFD        = static_cast<size_t>(GenrouInternalVariables::EFD);
      const auto VR         = static_cast<size_t>(GenrouExternalVariables::VR);
      const auto VI         = static_cast<size_t>(GenrouExternalVariables::VI);
      const auto MECHANICAL = static_cast<size_t>(GenrouInternalConstraints::MECHANICAL);
      const auto FIELD      = static_cast<size_t>(GenrouInternalConstraints::FIELD);
      const auto IM2        = static_cast<size_t>(GenrouInternalConstraints::IM2);

      const ScalarT ir = x[IR];
      const ScalarT ii = x[II];
      const ScalarT vr = external[VR];
      const ScalarT vi = external[VI];

      const ScalarT im2    = ir * ir + ii * ii;
      const ScalarT psir   = vr + Ra_ * ir - Xqpp_ * ii;
      const ScalarT psii   = vi + Ra_ * ii + Xqpp_ * ir;
      const ScalarT ksat   = SB_ * qramp(std::sqrt(psir * psir + psii * psii) - SA_);
      const ScalarT kq     = ONE<RealT> + Xqd_ * ksat;
      const ScalarT xe     = kq * Xdpp_ + Xq_ - Xqpp_;
      const ScalarT er     = kq * (vr + Ra_ * ir) - xe * ii;
      const ScalarT ei     = kq * (vi + Ra_ * ii) + xe * ir;
      const ScalarT e      = std::sqrt(er * er + ei * ei);
      const ScalarT id     = (ir * ei - ii * er) / e;
      const ScalarT psidpp = (psir * er + psii * ei) / e;

      g[MECHANICAL] = -x[PM] + this->toSystemBase(vr * ir + vi * ii + Ra_ * im2);
      g[FIELD]      = -x[EFD] + (ONE<RealT> + ksat) * psidpp + (Xd_ - Xdpp_) * id;
      g[IM2]        = im2;
    }

    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] void
    Genrou<scalar_type, index_type>::externalConstraints(const ScalarT* x,
                                                         const ScalarT* external,
                                                         ScalarT*       g) const
    {
      const auto IR = static_cast<size_t>(GenrouInternalVariables::IR);
      const auto II = static_cast<size_t>(GenrouInternalVariables::II);
      const auto VR = static_cast<size_t>(GenrouExternalVariables::VR);
      const auto VI = static_cast<size_t>(GenrouExternalVariables::VI);
      const auto DP = static_cast<size_t>(GenrouExternalConstraints::DP);
      const auto DQ = static_cast<size_t>(GenrouExternalConstraints::DQ);

      g[DP] = this->toSystemBase(external[VR] * x[IR] + external[VI] * x[II]);
      g[DQ] = this->toSystemBase(external[VI] * x[IR] - external[VR] * x[II]);
    }

    template <typename scalar_type, typename index_type>
    void Genrou<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params = GenrouParameters;

      const Model::ParameterReader reader(data, "Genrou");

      Ra_         = reader.readReal(Params::Ra).value_or(Ra_);
      Xd_         = reader.readReal(Params::Xd).value_or(Xd_);
      Xdpp_       = reader.readReal(Params::Xdpp).value_or(Xdpp_);
      Xq_         = reader.readReal(Params::Xq).value_or(Xq_);
      Xqpp_       = reader.readReal(Params::Xqpp).value_or(Xqpp_);
      Xl_         = reader.readReal(Params::Xl).value_or(Xl_);
      S10_        = reader.readReal(Params::S10).value_or(S10_);
      S12_        = reader.readReal(Params::S12).value_or(S12_);
      mva_        = reader.readReal(Params::mva).value_or(mva_);
      in_service_ = reader.readBool(Params::in_service).value_or(in_service_);
      setDerivedParameters();
    }

    template <typename scalar_type, typename index_type>
    void Genrou<scalar_type, index_type>::setDerivedParameters()
    {
      u_ = ZERO<RealT>;
      if (in_service_)
      {
        u_ = ONE<RealT>;
      }

      SA_ = ZERO<RealT>;
      SB_ = ZERO<RealT>;
      if (S12_ != ZERO<RealT>)
      {
        const RealT s112 = std::sqrt(S10_ / S12_);

        SA_ = std::min((S12_FLUX * s112 + ONE<RealT>) / (s112 + ONE<RealT>),
                       (S12_FLUX * s112 - ONE<RealT>) / (s112 - ONE<RealT>));
        SB_ = S12_ / ((SA_ - S12_FLUX) * (SA_ - S12_FLUX));
      }
      Xqd_ = (Xq_ - Xl_) / (Xd_ - Xl_);

      this->setComponentBase(MEGA<RealT> * mva_);
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
```

What to know about these lines:

- At zero current $E = k_q \lvert V \rvert$, so the divisions and square roots
  are defined at the flat start and for an out-of-service machine.
- An out-of-service machine keeps its two equations. With its current fixed at
  zero they give $P_\mathrm{m} = 0$ and
  $E_\mathrm{fd} = (1 + k_\mathrm{sat}) \lvert V \rvert$, and the derivative
  entries stay structural, as the `Generator` test expects.
- $P_\mathrm{m}$ is on the system base because the `pmech` signal of the
  PhasorDynamics GENROU is.

### `SynchronousMachine/GENROU/GenrouEnzyme.cpp`

```cpp
/**
 * @file GenrouEnzyme.cpp
 * @brief Optimal power flow round-rotor machine instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/OptimalPowerFlow/ComponentEnzyme.hpp>

#include "GenrouImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::evaluateGradient()
    {
      return ComponentT::evaluateGradient(*this);
    }

    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::evaluateHessian(RealT sigma)
    {
      return ComponentT::evaluateHessian(*this, sigma);
    }

    // Available template instantiations
    template class Genrou<double, size_t>;
  } // namespace OptimalPowerFlow
} // namespace GridKit
```

### `SynchronousMachine/GENROU/GenrouDependencyTracking.cpp`

```cpp
/**
 * @file GenrouDependencyTracking.cpp
 * @brief Optimal power flow round-rotor machine instantiation for `DependencyTracking::Variable`.
 * Its derivatives come from the system model dependencies.
 */

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>

#include "GenrouImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::evaluateGradient()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::evaluateJacobian()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::evaluateHessian([[maybe_unused]] RealT sigma)
    {
      return 0;
    }

    // Available template instantiations
    template class Genrou<DependencyTracking::Variable, size_t>;
  } // namespace OptimalPowerFlow
} // namespace GridKit
```

### `SynchronousMachine/GENROU/CMakeLists.txt`

```cmake
set(_install_headers Genrou.hpp GenrouData.hpp)

gridkit_add_library(
  optimal_power_flow_genrou
  SOURCES GenrouEnzyme.cpp
  HEADERS ${_install_headers}
  LINK_LIBRARIES
    PRIVATE
    ClangEnzymeFlags
    PUBLIC
    GridKit::optimal_power_flow_core
  COMPILE_OPTIONS
    PRIVATE
    -mllvm
    -enzyme-auto-sparsity=1
    -fno-math-errno)

gridkit_add_library(
  optimal_power_flow_genrou_dependency_tracking
  SOURCES GenrouDependencyTracking.cpp
  LINK_LIBRARIES PUBLIC GridKit::optimal_power_flow_core)

# Link to interface target for all components
target_link_libraries(
  optimal_power_flow_components
  INTERFACE GridKit::optimal_power_flow_genrou)
target_link_libraries(
  optimal_power_flow_components_dependency_tracking
  INTERFACE GridKit::optimal_power_flow_genrou_dependency_tracking)
```

### `docs/GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENROU/README.md`

````markdown
# GENROU

```{include} ../../../../../../GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENROU/README.md
:start-line: 1
:relative-images:
```
````

## 4. System

`Bus`, `Branch`, `Load` and `addDevice`'s port loop are not changed. The system
learns one class and passes the system base on.

### `SystemModelData.hpp`

```diff
 #include <GridKit/Model/OptimalPowerFlow/Generator/GeneratorData.hpp>
 #include <GridKit/Model/OptimalPowerFlow/Load/LoadData.hpp>
+#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENROU/GenrouData.hpp>
```

```diff
       using GeneratorDataT = GeneratorData<RealT, IdxT>;
+      using GenrouDataT    = GenrouData<RealT, IdxT>;
       using LoadDataT      = LoadData<RealT, IdxT>;

       RealT va_base{100.0e6}; ///< System power base in VA

       std::vector<BusDataT>       bus;
       std::vector<BranchDataT>    branch;
       std::vector<GeneratorDataT> generator;
+      std::vector<GenrouDataT>    genrou;
       std::vector<LoadDataT>      load;
```

### `SystemModelDataJSONParser.hpp`

```diff
         else if (kind == "Generator")
         {
           data.generator.push_back(device.get<typename DataT::GeneratorDataT>());
         }
+        else if (kind == "Genrou")
+        {
+          data.genrou.push_back(device.get<typename DataT::GenrouDataT>());
+        }
         else if (kind == "Load")
```

### `SystemModel.hpp`

```diff
 #include <GridKit/Model/OptimalPowerFlow/Generator/Generator.hpp>
+#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENROU/Genrou.hpp>
 #include <GridKit/Model/OptimalPowerFlow/SystemModelData.hpp>
```

```diff
       using GeneratorT   = Generator<ScalarT, IdxT>;
+      using GenrouT      = Genrou<ScalarT, IdxT>;
```

```diff
       /// Generator by case-file `id`, which views its solution after `allocate()`
       GeneratorT* getGenerator(const std::string& id);

+      /// Round-rotor machine by case-file `id`, which views its solution after `allocate()`
+      GenrouT* getGenrou(const std::string& id);
+
     private:
```

```diff
       /// Generators by id
       std::map<std::string, GeneratorT*> generators_;

+      /// Round-rotor machines by id
+      std::map<std::string, GenrouT*> genrou_;
+
       Assembly jacobian_assembly_;
```

### `SystemModelImpl.hpp`

```diff
     template <typename scalar_type, typename index_type>
     SystemModel<scalar_type, index_type>::SystemModel(const SystemModelData<RealT, IdxT>& data)
     {
+      this->setSystemBase(data.va_base);
+
       for (const auto& bus : data.bus)
       {
         addBus(bus);
       }
```

```diff
       for (const auto& generator : data.generator)
       {
         generators_.emplace(generator.id, addDevice<GeneratorT>(generator));
       }

+      for (const auto& genrou : data.genrou)
+      {
+        genrou_.emplace(genrou.id, addDevice<GenrouT>(genrou));
+      }
+
       for (const auto& load : data.load)
```

```diff
       auto device = std::make_unique<ModelT>(data);
+      device->setSystemBase(this->va_system_base_);
       for (const Ports port : Utilities::enum_values<Ports>())
```

```diff
+    /// @throw std::out_of_range for an unknown machine
+    template <typename scalar_type, typename index_type>
+    typename SystemModel<scalar_type, index_type>::GenrouT*
+    SystemModel<scalar_type, index_type>::getGenrou(const std::string& id)
+    {
+      return genrou_.at(id);
+    }
+
     template <typename scalar_type, typename index_type>
     void SystemModel<scalar_type, index_type>::addBus(const BusData<RealT, IdxT>& data)
```

### `README.md` of the family

```diff
 [case format](../PhasorDynamics/INPUT_FORMAT.md) with the classes
 [`Bus`](Bus/README.md), [`Branch`](Branch/README.md),
-[`Generator`](Generator/README.md), and [`Load`](Load/README.md), in per unit
-on the system base `va_base`. It reads the `number` and `params` of each bus and
+[`Generator`](Generator/README.md), [`Genrou`](SynchronousMachine/GENROU/README.md),
+and [`Load`](Load/README.md), in per unit on the system base `va_base`, with a
+`Genrou` on its own base `mva`. It reads the `number` and `params` of each bus and
```

## 5. The case

Three buses in a triangle, a load at bus 2, a machine of 200 MVA at bus 1 and
one of 100 MVA at bus 3. It is the three-bus system the tests already have,
with a machine in place of each generator and no branch rating. As a case file
it reads:

```json
{
  "params": { "va_base": 100000000.0 },
  "buses": [
    { "number": 1, "params": { "Vmin": 0.95, "Vmax": 1.05, "reference": true } },
    { "number": 2, "params": { "Vmin": 0.95, "Vmax": 1.05 } },
    { "number": 3, "params": { "Vmin": 0.95, "Vmax": 1.05, "B": 0.1 } }
  ],
  "devices": [
    { "class": "Branch", "id": "branch_1_2", "ports": { "bus1": 1, "bus2": 2 }, "params": { "R": 0.01, "X": 0.1, "B": 0.02 } },
    { "class": "Branch", "id": "branch_2_3", "ports": { "bus1": 2, "bus2": 3 }, "params": { "R": 0.01, "X": 0.1 } },
    { "class": "Branch", "id": "branch_1_3", "ports": { "bus1": 1, "bus2": 3 }, "params": { "R": 0.02, "X": 0.2 } },
    { "class": "Load", "id": "load_2", "ports": { "bus": 2 }, "params": { "P": 1.2, "Q": 0.3 } },
    { "class": "Genrou", "id": "1_1_genrou", "ports": { "bus": 1 },
      "params": { "Ra": 0.0, "Xd": 1.8, "Xdpp": 0.2, "Xq": 1.7, "Xqpp": 0.2, "Xl": 0.15, "S10": 0.1, "S12": 0.4, "mva": 200.0 } },
    { "class": "Genrou", "id": "3_1_genrou", "ports": { "bus": 3 },
      "params": { "Ra": 0.0, "Xd": 1.8, "Xdpp": 0.2, "Xq": 1.7, "Xqpp": 0.2, "Xl": 0.15, "S10": 0.1, "S12": 0.4, "mva": 100.0 } }
  ]
}
```

The saturation factors are round on purpose: $\sqrt{S_{10}/S_{12}} = 0.5$
gives $S_A = 0.8$ and $S_B = 2.5$, so $k_\mathrm{sat} = 0.1$ at a flux of one.

The tests build it in code, as they build the existing one.
`SystemTestData.hpp`:

```cpp
      static constexpr RealT MVA_GENROU_1 = 200.0;
      static constexpr RealT MVA_GENROU_3 = 100.0;

      /// The buses, branches and load of `data()` with a round-rotor machine in place of each generator
      static OPF::SystemModelData<RealT, IdxT> machineData()
      {
        auto data = SystemTestData::data();

        data.generator.clear();
        data.branch[0].parameters.erase(OPF::BranchParameters::Smax);

        addGenrou(data, "1_1_genrou", 1, MVA_GENROU_1);
        addGenrou(data, "3_1_genrou", 3, MVA_GENROU_3);

        return data;
      }

      static void addGenrou(OPF::SystemModelData<RealT, IdxT>& data, const char* id, IdxT bus, RealT mva)
      {
        auto& genrou                                     = data.genrou.emplace_back();
        genrou.id                                        = id;
        genrou.ports[OPF::GenrouPorts::bus]              = bus;
        genrou.parameters[OPF::GenrouParameters::Ra]     = 0.0;
        genrou.parameters[OPF::GenrouParameters::Xd]     = 1.8;
        genrou.parameters[OPF::GenrouParameters::Xdpp]   = 0.2;
        genrou.parameters[OPF::GenrouParameters::Xq]     = 1.7;
        genrou.parameters[OPF::GenrouParameters::Xqpp]   = 0.2;
        genrou.parameters[OPF::GenrouParameters::Xl]     = 0.15;
        genrou.parameters[OPF::GenrouParameters::S10]    = 0.1;
        genrou.parameters[OPF::GenrouParameters::S12]    = 0.4;
        genrou.parameters[OPF::GenrouParameters::mva]    = mva;
      }
```

## 6. Tests

### `IpoptTests.hpp`: the case solves

```cpp
      /// Two round-rotor machines supply the load from the flat start
      TestOutcome genrou()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::machineData());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= optimize(system);
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT* g = system.g().getData();
        for (const IdxT i : SystemTestData::BALANCE_ROWS)
        {
          success *= isEqual(g[i], ZERO<RealT>, kTol);
        }

        const auto* bus1     = system.getBus(1);
        const auto* bus3     = system.getBus(3);
        const auto* machine1 = system.getGenrou("1_1_genrou");
        const auto* machine3 = system.getGenrou("3_1_genrou");

        // Without resistance the mechanical power is the power into the bus
        success *= isEqual(machine1->Pm(), bus1->Vr() * machine1->Ir() + bus1->Vi() * machine1->Ii(), kTol);
        success *= isEqual(machine3->Pm(), bus3->Vr() * machine3->Ir() + bus3->Vi() * machine3->Ii(), kTol);

        // The branches have losses, and the larger machine carries more
        success *= machine1->Pm() + machine3->Pm() > SystemTestData::LOAD_P;
        success *= machine1->Pm() > machine3->Pm();
        success *= machine3->Pm() > ZERO<RealT>;
        success *= machine1->Efd() > ZERO<RealT>;
        success *= machine3->Efd() > ZERO<RealT>;

        return success.report(__func__);
      }
```

After the first solve I would add the measured loading, mechanical powers and
field voltages as reference numbers, with the tolerance measured and
commented.

### `ComponentTests.hpp`: the equations by hand

With no resistance, no saturation and equal subtransient reactances the field
voltage is $\lvert V + jX_d I \rvert$. A 3-4-5 triangle keeps it round:
$\lvert 1 + j\,1.5 \cdot 0.5 \rvert = 1.25$. The mechanical power and field
voltage variables are set off the solution, so each equation has a residual to
check.

```cpp
      /// Steady-state equations, limit, loading and power into the bus at round numbers
      TestOutcome genrou()
      {
        TestStatus success = true;

        auto  bus_owner    = std::make_unique<OPF::Bus<RealT, IdxT>>(busData(1));
        auto& bus          = *bus_owner;
        auto  genrou_owner = std::make_unique<OPF::Genrou<RealT, IdxT>>(genrouData());
        auto& genrou       = *genrou_owner;
        genrou.setSystemBase(SYSTEM_BASE);
        success *= genrou.connect(0, bus) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        auto system  = makeSystem<RealT>(std::move(genrou_owner), std::move(bus_owner));
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT* x     = system.x().getData();
        const RealT* lower = system.gLower().getData();
        const RealT* upper = system.gUpper().getData();

        success *= isEqual(x[GENROU_EFD_VARIABLE], ONE<RealT>);
        success *= isEqual(lower[GENROU_MECHANICAL], ZERO<RealT>) && isEqual(upper[GENROU_MECHANICAL], ZERO<RealT>);
        success *= isEqual(lower[GENROU_FIELD], ZERO<RealT>) && isEqual(upper[GENROU_FIELD], ZERO<RealT>);
        success *= lower[GENROU_IM2] == -OPF::UNBOUNDED<RealT> && isEqual(upper[GENROU_IM2], ONE<RealT>);

        setVariables(system, GENROU_X);
        success *= system.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        success *= isEqual(g[GENROU_MECHANICAL], 0.1, kTol);
        success *= isEqual(g[GENROU_FIELD], 0.25, kTol);
        success *= isEqual(g[GENROU_IM2], 0.25, kTol);
        success *= isEqual(g[GENROU_BUS_P], 1.0, kTol);
        success *= isEqual(g[GENROU_BUS_Q], 0.0, kTol);

        success *= genrou.evaluateObjective() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= isEqual(genrou.f(), 0.5, kTol);

        return success.report(__func__);
      }
```

```cpp
      static OPF::GenrouData<RealT, IdxT> genrouData()
      {
        OPF::GenrouData<RealT, IdxT> data;
        data.id                                      = "1_1_genrou";
        data.ports[OPF::GenrouPorts::bus]            = 1;
        data.parameters[OPF::GenrouParameters::Ra]   = 0.0;
        data.parameters[OPF::GenrouParameters::Xd]   = 1.5;
        data.parameters[OPF::GenrouParameters::Xdpp] = 0.25;
        data.parameters[OPF::GenrouParameters::Xq]   = 1.5;
        data.parameters[OPF::GenrouParameters::Xqpp] = 0.25;
        data.parameters[OPF::GenrouParameters::Xl]   = 0.15;
        data.parameters[OPF::GenrouParameters::mva]  = 200.0;
        return data;
      }

      static constexpr RealT SYSTEM_BASE = 100.0e6;

      /// Current 0.5 in phase with a voltage of one; mechanical power 0.9 and field voltage 1.0
      static constexpr std::array<RealT, 6> GENROU_X{0.5, 0.0, 0.9, 1.0, 1.0, 0.0};

      // The machine is composed ahead of its bus
      static constexpr IdxT GENROU_EFD_VARIABLE = 3;
      static constexpr IdxT GENROU_MECHANICAL   = 0;
      static constexpr IdxT GENROU_FIELD        = 1;
      static constexpr IdxT GENROU_IM2          = 2;
      static constexpr IdxT GENROU_BUS_P        = 3;
      static constexpr IdxT GENROU_BUS_Q        = 4;
```

By hand, with the base ratio 2: the air-gap power is $2 \cdot 0.5 = 1$, so
the first residual is $-0.9 + 1 = 0.1$. $\psi_\mathrm{r} = 1$,
$\psi_\mathrm{i} = 0.125$, $X_E = 1.5$, $E_\mathrm{r} = 1$,
$E_\mathrm{i} = 0.75$, $E = 1.25$, $I_d = 0.3$, $\psi''_d = 0.875$, so the
field voltage is $0.875 + 1.25 \cdot 0.3 = 1.25$ and the second residual is
$-1 + 1.25 = 0.25$. The loading is $2 \cdot 0.25 = 0.5$.

The rest, each one function:

| Test                  | Checks                                                                                          |
|-----------------------|-------------------------------------------------------------------------------------------------|
| `genrouSaturation`    | `S10` 0.1, `S12` 0.4 at no load: the field equation is zero at $E_\mathrm{fd} = 1.1$            |
| `genrouJacobian`      | Enzyme entries against `DependencyTracking` at a point with all six variables nonzero            |
| `genrouHessian`       | The loading, `IM2`, mechanical and bus blocks in closed form, each picked by its multiplier      |
| `outOfServiceGenrou`  | Current bounds zero, loading zero, entry counts equal to the in-service counts                   |
| `genrouConfiguration` | `mva` of zero fails `verify()`                                                                   |

A parser check goes where the existing ones are: a `Genrou` entry is read, and
an unknown parameter of one is an error, as for every class.

### Evidence to report

```bash
cmake --build build --target test_opf_components test_opf_system test_opf_ipopt -j 10
ctest --test-dir build -R 'OptimalPowerFlow' --output-on-failure
ctest --test-dir build --output-on-failure
```

Also four compiles of `GenrouEnzyme.cpp` from clean, since the Hessian
sparsification failure that `qramp` fixes was intermittent, and the iteration
count of the case.

## 7. Removing the current limit later

The limit is one row. Taking it out is these lines and nothing else in the
model:

| File             | Lines                                                         |
|------------------|---------------------------------------------------------------|
| `Genrou.hpp`     | The `IM2` enumerator, the `IMAX` constant, `using ComponentT::g_upper_;` |
| `GenrouImpl.hpp` | `IM2` in `tagInequality()`, in `initialize()` and in `internalConstraints()`; the local `im2` stays, for the resistance term |
| `README.md`      | The Inequality block becomes `None.`                          |
| Tests            | The `IM2` checks                                              |

The two equations, the variables and the port are not affected, since `IM2` is
the last internal constraint.

## 8. Decisions for you

1. `Genrou` has its own `GenrouParameters`, like every class of the family
   today, with the GENROU names. A case entry is then the steady-state subset
   of a PhasorDynamics entry, and a full PhasorDynamics entry (with `H`, `D`,
   the time constants and signal ports) is rejected by the parser as it
   stands. Taking the PhasorDynamics data type here would need a second
   `addDevice` and its parser; I left that for the step that moves the whole
   family to one data type.
2. The mechanical power and field voltage are variables of the machine. That
   is what makes the two equations equations, and lets a test and a later
   governor or exciter read them.
3. The case lives in the test data. Adding it as
   `cases/OptimalPowerFlow/ThreeBusGenrou` with a `ctest` entry is small, but
   the only application that reads a case, `EconomicDispatch`, reports the
   objective as a cost in $/h.
4. `S12_FLUX` names the 1.2 that the PhasorDynamics model writes as a literal.
