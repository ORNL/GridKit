# Step 1: Injection Devices

Proposal. Nothing here is applied or compiled. The kernel arithmetic of the
four models is taken from commit `2135a06a3`, where it was built and solved.

`Genrou`, `Gensal`, `GenClassical` and `Converter::Regca` join the family in
the role `Generator` has today: a device that owns what it injects, is limited,
and adds its power to the balance of its bus.

|                    | `Generator`                    | Injection device of this step                      |
|--------------------|--------------------------------|----------------------------------------------------|
| Data               | `GeneratorData`                | The PhasorDynamics data of the class               |
| Internal variables | $P$, $Q$ on the system base    | $I_\mathrm{r}$, $I_\mathrm{i}$ on the device base  |
| External variables | None                           | $V_\mathrm{r}$, $V_\mathrm{i}$ of the bus          |
| Limits             | `Pmin`, `Pmax`, `Qmin`, `Qmax` | Steady-state limits of the class                   |
| Power into the bus | $P$, $Q$                       | $V I^*$ on the system base                         |
| Objective          | Quadratic cost                 | Loading, weighted by the device base               |
| Out of service     | Variables fixed at zero        | Variables fixed at zero                            |

Not in this step: signals, controllers, the PhasorDynamics case as input, the
state file. `SystemModel`, `SystemModelData` and the parser are not touched. A
system with these devices is composed in code, as the component tests compose
theirs. [OUTLINE.md](OUTLINE.md) has the later steps.

## 1. Files

```
GridKit/Constants.hpp                                  MEGA
GridKit/Model/OptimalPowerFlow/
  Component.hpp                                        power bases, qramp
  CMakeLists.txt                                       two subdirectories
  README.md                                            one section
  Converter/
    CMakeLists.txt
    README.md                                          index
    REGCA/
      CMakeLists.txt  README.md  Regca.hpp  RegcaImpl.hpp
      RegcaEnzyme.cpp  RegcaDependencyTracking.cpp
  SynchronousMachine/
    CMakeLists.txt
    README.md                                          index
    GENROU/
      CMakeLists.txt  README.md  Genrou.hpp  GenrouImpl.hpp
      GenrouEnzyme.cpp  GenrouDependencyTracking.cpp
    GENSAL/                                            same six files
    GenClassical/                                      same six files
docs/GridKit/Model/OptimalPowerFlow/                   one wrapper per README
tests/UnitTests/OptimalPowerFlow/
  ComponentTests.hpp  runComponentTests.cpp            tests per model
  IpoptTests.hpp  runIpoptTests.cpp                    one solve
CHANGELOG.md                                           one line
```

There is no `<Model>Data.hpp`. The model takes the data type of the
PhasorDynamics class, so a device entry of a case has one definition.

## 2. Steady-state limits

These are the limits I propose for this step. They are the part to review
first, since PhasorDynamics gives the machines no limits of their own.

| Class          | Limit                                                             | Source                               |
|----------------|-------------------------------------------------------------------|--------------------------------------|
| Machines       | $0 \le P_\mathrm{m}$                                              | The machine generates                |
| Machines       | $0 \le E_\mathrm{fd}$                                             | Field voltage of one sign            |
| Machines       | $I_\mathrm{r}^2 + I_\mathrm{i}^2 \le 1$                           | Rating `mva`                         |
| `Regca`        | $I_\mathrm{r}^2 + I_\mathrm{i}^2 \le 1$                           | Rating `mva`                         |
| `Regca`        | $\max(V_{A1}, s_L V_{L1})^2 \le V_T^2 \le V_\mathrm{hv}^{\max 2}$ | Voltage range with no current management |
| `Regca`        | $I_p \le I_{L1}$ with $s_L$                                       | LVPL ceiling                         |

$P_\mathrm{m}$ and $E_\mathrm{fd}$ are the mechanical power and field voltage
that the terminal current requires. In step 3 the same two expressions define
the `pmech` and `efd` signals, and the governor and exciter limits act there.

## 3. Shared changes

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

The power bases use the PhasorDynamics names. The system sets the system base
after it constructs a device (step 2), and a model sets its own base in
`setDerivedParameters()`. No constructor gains an argument.

`qramp` is the one that `2135a06a3` needed for a Hessian by Enzyme. The
CommonMath `qramp` stays as it is.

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
   add_subdirectory(Branch)
   add_subdirectory(Bus)
+  add_subdirectory(Converter)
   add_subdirectory(Generator)
   add_subdirectory(Load)
+  add_subdirectory(SynchronousMachine)
```

`SynchronousMachine/CMakeLists.txt`:

```cmake
add_subdirectory(GENROU)
add_subdirectory(GENSAL)
add_subdirectory(GenClassical)
```

`Converter/CMakeLists.txt`:

```cmake
add_subdirectory(REGCA)
```

### `GridKit/Model/OptimalPowerFlow/README.md`

One section after Data:

```markdown
## PhasorDynamics Steady State

A PhasorDynamics class has a model of the same name here, which is its steady
state and takes its data. A device that injects current owns its terminal
current on its own base, as in PhasorDynamics, and adds its power to the
balance of its bus. Its loading is $I_\mathrm{r}^2 + I_\mathrm{i}^2$, weighted
in the objective by its base, so the devices share the demand in proportion to
their ratings.

Classes: [`GENROU`](SynchronousMachine/GENROU/README.md),
[`GENSAL`](SynchronousMachine/GENSAL/README.md),
[`GenClassical`](SynchronousMachine/GenClassical/README.md),
[`REGCA`](Converter/REGCA/README.md).
```

## 4. GENROU, every file

### `SynchronousMachine/GENROU/README.md`

````markdown
# GENROU

Steady state of the PhasorDynamics
[GENROU](../../../PhasorDynamics/SynchronousMachine/GENROU/README.md), with its
parameters and symbols: the power into the bus within the limits of the
machine.

## Model Parameters

`Ra`, `Xd`, `Xq`, `Xdpp`, `Xqpp`, `Xl`, `S10`, `S12`, and `mva` of GENROU. The
state gives the service status $u$.

### Parameter Validation

- $S^\mathrm{base} > 0$

### Model Derived Parameters

$S_A$, $S_B$, and $X_{qd}$ of GENROU.

## Model Ports

Name  | Port | Description
------|------|------------
`bus` | Bus  | Port bus

## Model Variables

### Internal Variables

Symbol         | Units  | Description                    | Note
---------------|--------|--------------------------------|-------------
$I_\mathrm{r}$ | [p.u.] | Real current into the bus      | Machine base
$I_\mathrm{i}$ | [p.u.] | Imaginary current into the bus | Machine base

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
\psi''_d &= \dfrac{1}{E} (\psi_\mathrm{r} E_\mathrm{r} + \psi_\mathrm{i} E_\mathrm{i}) \\
P_\mathrm{m} &= \dfrac{S^\mathrm{base}}{S^\mathrm{sys}} (V_\mathrm{r} I_\mathrm{r} + V_\mathrm{i} I_\mathrm{i} + R_\mathrm{a} (I_\mathrm{r}^2 + I_\mathrm{i}^2)) \\
E_\mathrm{fd} &= (1 + k_\mathrm{sat}) \psi''_d + (X_d - X''_d) I_d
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
0 &\le P_\mathrm{m} \\
0 &\le E_\mathrm{fd} \\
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
I_\mathrm{i} &\leftarrow 0
\end{aligned}
```
````

Where the block comes from: it is the `initialize()` of the PhasorDynamics
GENROU with the rotor angle eliminated. $E_\mathrm{r} + jE_\mathrm{i}$ is the
phasor whose angle is $\delta$ there, so $\cos\delta = E_\mathrm{r}/E$ and
$\sin\delta = E_\mathrm{i}/E$, and $E_\mathrm{fd}$ is its `efd_set_`, in which
the $X_{d3}$ term is zero at steady state. With $X''_q = X''_d$ this is the
block that `2135a06a3` solved; I wrote $X''_q$ where the PhasorDynamics model
has it.

### `SynchronousMachine/GENROU/Genrou.hpp`

```cpp
/**
 * @file Genrou.hpp
 * @brief Declaration of an optimal power flow round-rotor machine.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Internal variables of a `Genrou`, its terminal current on the machine base
    enum class GenrouInternalVariables : size_t
    {
      IR, ///< \f$I_\mathrm{r}\f$ Real current into the bus [p.u.]
      II, ///< \f$I_\mathrm{i}\f$ Imaginary current into the bus [p.u.]
    };

    /// External variables of a `Genrou`, the voltage of its bus
    enum class GenrouExternalVariables : size_t
    {
      VR, ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
      VI, ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
    };

    /// Internal constraints of a `Genrou`, its limits
    enum class GenrouInternalConstraints : size_t
    {
      PM,  ///< \f$P_\mathrm{m}\f$ Mechanical power [p.u.]
      EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage [p.u.]
      IM2, ///< \f$I_\mathrm{r}^2 + I_\mathrm{i}^2\f$ Squared current magnitude [p.u.]
    };

    /// External constraint contributions of a `Genrou`, the power into its bus
    enum class GenrouExternalConstraints : size_t
    {
      DP, ///< \f$\Delta P^\mathrm{bus}\f$ Active power into the bus [p.u.]
      DQ, ///< \f$\Delta Q^\mathrm{bus}\f$ Reactive power into the bus [p.u.]
    };

    /**
     * @brief Round-rotor synchronous machine at steady state: its power into
     * the bus within the limits of the machine
     */
    template <typename scalar_type, typename index_type>
    class Genrou final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using ModelDataT = PhasorDynamics::GenrouData<RealT, IdxT>;
      using BusT       = Bus<scalar_type, index_type>;

      using ComponentT::g_lower_;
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

      /// Ports of the PhasorDynamics class that the model connects, in order
      static constexpr std::tuple PORTS{PhasorDynamics::GenrouBuses::bus};

      static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{
          BusT::NUM_SHARED_VARIABLES};
      static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{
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

    private:
      void initializeParameters(const ModelDataT& data);
      void setDerivedParameters();

      /// Flux of the `S12` saturation factor [p.u.]
      static constexpr RealT S12_FLUX{1.2};

      RealT Ra_{0.0};
      RealT Xd_{2.1};
      RealT Xdpp_{0.18};
      RealT Xq_{0.5};
      RealT Xqpp_{0.18};
      RealT Xl_{0.15};
      RealT S10_{0.0};
      RealT S12_{0.0};
      RealT mva_base_{100.0};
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
      : ComponentT(std::type_identity<Genrou>{}, data.disambiguation_string)
    {
      initializeParameters(data);
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Genrou<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Genrou");
      checks.check(mva_base_ > ZERO<RealT>, "mva must be positive");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::tagInequality()
    {
      const auto PM  = static_cast<size_t>(GenrouInternalConstraints::PM);
      const auto EFD = static_cast<size_t>(GenrouInternalConstraints::EFD);
      const auto IM2 = static_cast<size_t>(GenrouInternalConstraints::IM2);

      tag_[PM]  = true;
      tag_[EFD] = true;
      tag_[IM2] = true;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::initialize()
    {
      const auto IR  = static_cast<size_t>(GenrouInternalVariables::IR);
      const auto II  = static_cast<size_t>(GenrouInternalVariables::II);
      const auto PM  = static_cast<size_t>(GenrouInternalConstraints::PM);
      const auto EFD = static_cast<size_t>(GenrouInternalConstraints::EFD);
      const auto IM2 = static_cast<size_t>(GenrouInternalConstraints::IM2);

      RealT* x_lower = x_lower_.getData();
      RealT* x_upper = x_upper_.getData();
      RealT* g_lower = g_lower_.getData();
      RealT* g_upper = g_upper_.getData();

      g_lower[PM]  = ZERO<RealT>;
      g_lower[EFD] = ZERO<RealT>;
      g_upper[IM2] = ONE<RealT>;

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
      const auto IR  = static_cast<size_t>(GenrouInternalVariables::IR);
      const auto II  = static_cast<size_t>(GenrouInternalVariables::II);
      const auto VR  = static_cast<size_t>(GenrouExternalVariables::VR);
      const auto VI  = static_cast<size_t>(GenrouExternalVariables::VI);
      const auto PM  = static_cast<size_t>(GenrouInternalConstraints::PM);
      const auto EFD = static_cast<size_t>(GenrouInternalConstraints::EFD);
      const auto IM2 = static_cast<size_t>(GenrouInternalConstraints::IM2);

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

      g[PM]  = this->toSystemBase(vr * ir + vi * ii + Ra_ * im2);
      g[EFD] = (ONE<RealT> + ksat) * psidpp + (Xd_ - Xdpp_) * id;
      g[IM2] = im2;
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
      using Parameter    = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::ParameterReader    parameters(data, "Genrou");
      const Model::InitialValueReader initial_values(data, "Genrou");

      Ra_       = parameters.readReal(Parameter::Ra).value_or(Ra_);
      Xd_       = parameters.readReal(Parameter::Xd).value_or(Xd_);
      Xdpp_     = parameters.readReal(Parameter::Xdpp).value_or(Xdpp_);
      Xq_       = parameters.readReal(Parameter::Xq).value_or(Xq_);
      Xqpp_     = parameters.readReal(Parameter::Xqpp).value_or(Xqpp_);
      Xl_       = parameters.readReal(Parameter::Xl).value_or(Xl_);
      S10_      = parameters.readReal(Parameter::S10).value_or(S10_);
      S12_      = parameters.readReal(Parameter::S12).value_or(S12_);
      mva_base_ = parameters.readReal(Parameter::mva).value_or(mva_base_);

      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(in_service_);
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

      this->setComponentBase(MEGA<RealT> * mva_base_);
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
```

Notes on these lines:

- `in_service` follows the read, resolve, use convention of `Generator`: a
  `bool` read with `value_or(in_service_)`, `u_` resolved in
  `setDerivedParameters()`, and the kernel uses only `u_`. The first attempt
  kept a `RealT in_service_` and compared it with one.
- An out-of-service machine keeps its three limit rows. At zero current they
  read $0 \le 0$, $0 \le (1 + k_\mathrm{sat})\lvert V \rvert$ and $0 \le 1$, so
  no bound has to change, and the derivative entries stay structural as the
  `Generator` test expects.
- At zero current $E = k_q \lvert V \rvert$, so the two divisions and the
  square roots are defined at the flat start and for an out-of-service
  machine.
- The $P_\mathrm{m}$ row is on the system base because the `pmech` signal of
  the PhasorDynamics GENROU is. For the bound at zero the base does not
  matter; in step 3 it does.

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
set(_install_headers Genrou.hpp)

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

## 5. GENSAL, GenClassical, REGCA

Each has the same six files as GENROU with the class name changed. The enums,
ports, objective, `externalConstraints`, `tagInequality`, the out-of-service
block, both `.cpp` files and the CMake file are GENROU's line for line. What
differs is listed here in full.

### `Gensal`

Parameters read: `Ra`, `Xd`, `Xdp`, `Xq`, `S10`, `S12`, `mva`. Derived: `SA_`,
`SB_`, `u_`, the base.

```cpp
      const ScalarT im2  = ir * ir + ii * ii;
      const ScalarT er   = vr + Ra_ * ir - Xq_ * ii;
      const ScalarT ei   = vi + Ra_ * ii + Xq_ * ir;
      const ScalarT e    = std::sqrt(er * er + ei * ei);
      const ScalarT id   = (ir * ei - ii * er) / e;
      const ScalarT eqp  = e - (Xq_ - Xdp_) * id;
      const ScalarT ksat = SB_ * qramp(eqp - SA_);

      g[PM]  = this->toSystemBase(vr * ir + vi * ii + Ra_ * im2);
      g[EFD] = (ONE<RealT> + ksat) * eqp + (Xd_ - Xdp_) * id;
      g[IM2] = im2;
```

### `GenClassical`

Parameters read: `Ra`, `Xdp`, `mva`. Derived: `u_`, the base. Its `efd` is the
voltage behind the transient reactance, so the bound at zero never binds; the
row is there so the three machines have one layout.

```cpp
      const ScalarT im2 = ir * ir + ii * ii;
      const ScalarT er  = vr + Ra_ * ir - Xdp_ * ii;
      const ScalarT ei  = vi + Ra_ * ii + Xdp_ * ir;

      g[PM]  = this->toSystemBase(vr * ir + vi * ii + Ra_ * im2);
      g[EFD] = std::sqrt(er * er + ei * ei);
      g[IM2] = im2;
```

### `Converter::Regca`

Namespace `OptimalPowerFlow::Converter`, as in PhasorDynamics. Parameters
read: `mva`, `sL`, `IL1`, `VL1`, `VA1`, `Vhvmax`. Derived: `u_`, the base.

```cpp
      /// Internal constraints of a `Regca`, its limits
      enum class RegcaInternalConstraints : size_t
      {
        VT2, ///< \f$V_T^2\f$ Squared terminal voltage magnitude [p.u.]
        IP,  ///< \f$I_p\f$ Active current [p.u.]
        IM2, ///< \f$I_\mathrm{r}^2 + I_\mathrm{i}^2\f$ Squared current magnitude [p.u.]
      };
```

```cpp
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::initialize()
      {
        const auto IR  = static_cast<size_t>(RegcaInternalVariables::IR);
        const auto II  = static_cast<size_t>(RegcaInternalVariables::II);
        const auto VT2 = static_cast<size_t>(RegcaInternalConstraints::VT2);
        const auto IP  = static_cast<size_t>(RegcaInternalConstraints::IP);
        const auto IM2 = static_cast<size_t>(RegcaInternalConstraints::IM2);

        RealT* x_lower = x_lower_.getData();
        RealT* x_upper = x_upper_.getData();
        RealT* g_lower = g_lower_.getData();
        RealT* g_upper = g_upper_.getData();

        g_upper[IM2] = ONE<RealT>;

        if (!in_service_)
        {
          x_lower[IR] = ZERO<RealT>;
          x_upper[IR] = ZERO<RealT>;
          x_lower[II] = ZERO<RealT>;
          x_upper[II] = ZERO<RealT>;
          return 0;
        }

        RealT Vmin = VA1_;
        if (sL_)
        {
          Vmin        = std::max(VA1_, VL1_);
          g_upper[IP] = IL1_;
        }

        g_lower[VT2] = Vmin * Vmin;
        g_upper[VT2] = Vhvmax_ * Vhvmax_;
        return 0;
      }
```

```cpp
        const ScalarT vt2 = vr * vr + vi * vi;

        g[VT2] = vt2;
        g[IP]  = (vr * ir + vi * ii) / std::sqrt(vt2);
        g[IM2] = ir * ir + ii * ii;
```

An out-of-service converter drops its voltage range, as in `2135a06a3`: the
range is a condition on the converter and must not hold a bus whose converter
is out.

## 6. Tests

All in the existing suites, in their style: round numbers with values by hand,
Jacobians against `DependencyTracking`, structural entry counts, tolerances
measured and commented after the first build.

### `ComponentTests.hpp`

Data and one test of values, written out for GENROU. With no resistance, no
saturation and $X''_q = X''_d$ the field voltage is
$\lvert V + jX_d I \rvert$, and the numbers make a 3-4-5 triangle:
$\lvert 1 + j\,1.5 \cdot 0.5 \rvert = 1.25$.

```cpp
      /// Limits, loading and power into the bus at round numbers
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

        const RealT* lower = system.gLower().getData();
        const RealT* upper = system.gUpper().getData();

        success *= isEqual(lower[GENROU_PM], ZERO<RealT>) && upper[GENROU_PM] == OPF::UNBOUNDED<RealT>;
        success *= isEqual(lower[GENROU_EFD], ZERO<RealT>) && upper[GENROU_EFD] == OPF::UNBOUNDED<RealT>;
        success *= lower[GENROU_IM2] == -OPF::UNBOUNDED<RealT> && isEqual(upper[GENROU_IM2], ONE<RealT>);

        setVariables(system, GENROU_X);
        success *= system.evaluateConstraints() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g = system.g().getData();

        success *= isEqual(g[GENROU_PM], 1.0, kTol);
        success *= isEqual(g[GENROU_EFD], 1.25, kTol);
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
      static PhasorDynamics::GenrouData<RealT, IdxT> genrouData()
      {
        using Parameter = PhasorDynamics::GenrouParameters;

        PhasorDynamics::GenrouData<RealT, IdxT> data;
        data.device_class               = "Genrou";
        data.disambiguation_string      = "1_1_genrou";
        data.parameters[Parameter::Ra]   = 0.0;
        data.parameters[Parameter::Xd]   = 1.5;
        data.parameters[Parameter::Xq]   = 1.5;
        data.parameters[Parameter::Xdpp] = 0.25;
        data.parameters[Parameter::Xqpp] = 0.25;
        data.parameters[Parameter::Xl]   = 0.15;
        data.parameters[Parameter::mva]  = 200.0;
        data.buses[PhasorDynamics::GenrouBuses::bus] = 1;
        return data;
      }

      static constexpr RealT SYSTEM_BASE = 100.0e6;

      /// Current 0.5 on the machine base in phase with a voltage of one
      static constexpr std::array<RealT, 4> GENROU_X{0.5, 0.0, 1.0, 0.0};

      // The machine is composed ahead of its bus
      static constexpr IdxT GENROU_PM    = 0;
      static constexpr IdxT GENROU_EFD   = 1;
      static constexpr IdxT GENROU_IM2   = 2;
      static constexpr IdxT GENROU_BUS_P = 3;
      static constexpr IdxT GENROU_BUS_Q = 4;
```

By hand, with the base ratio 2: $P_\mathrm{m} = 2 \cdot 0.5 = 1$,
$\psi_\mathrm{r} = 1$, $\psi_\mathrm{i} = 0.125$, $X_E = 1.5$,
$E_\mathrm{r} = 1$, $E_\mathrm{i} = 0.75$, $E = 1.25$, $I_d = 0.3$,
$\psi''_d = 0.875$, $E_\mathrm{fd} = 0.875 + 1.25 \cdot 0.3 = 1.25$, loading
$2 \cdot 0.25 = 0.5$.

The other tests, each per model:

| Test                    | Checks                                                                                     |
|-------------------------|--------------------------------------------------------------------------------------------|
| `genrouSaturation`      | `S10`, `S12` nonzero: $E_\mathrm{fd}$ against the value by hand at one point               |
| `genrouJacobian`        | Enzyme entries against `DependencyTracking` at a point with all four variables nonzero     |
| `genrouHessian`         | The $P_\mathrm{m}$, `IM2`, bus and objective blocks in closed form, each picked by its multiplier |
| `outOfServiceGenrou`    | Bounds zero, objective zero, entry counts equal to the in-service counts                   |
| `genrouConfiguration`   | `mva` of zero fails `verify()`                                                             |
| `gensal`, `genClassical`, `regca` and their four companions | The same, with each model's values by hand             |
| `regcaLimits`           | `sL` on and off, and the voltage range dropped out of service                              |

### `IpoptTests.hpp`

`proportionalLoading`: two buses, one `Branch`, one `Load`, a `Genrou` of
200 MVA at bus 1 and a `Gensal` of 100 MVA at bus 2, composed in code. Checks
that the solve succeeds from the flat start, that both currents on their own
bases agree within the tolerance the losses allow (measured, with a comment),
and that no limit is violated.

### Evidence to report

```bash
cmake --build build --target test_opf_components test_opf_system test_opf_ipopt -j 10
ctest --test-dir build -R 'OptimalPowerFlow' --output-on-failure
ctest --test-dir build --output-on-failure
```

Also: four compiles of each `*Enzyme.cpp` from clean, because the Hessian
sparsification failure that `qramp` fixes was intermittent.

## 7. Decisions for you

1. The limits of section 2. In particular whether the machines take the rating
   as a current limit, and whether `Regca` takes it too.
2. The models take the PhasorDynamics data types, so OptimalPowerFlow includes
   PhasorDynamics data headers until the case format is common.
3. Nothing reads a case in this step. Step 2 does, from the PhasorDynamics
   case.
4. `S12_FLUX` names the 1.2 that the PhasorDynamics models write as a literal.
