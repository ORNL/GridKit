# Steady State of a PhasorDynamics Case: Outline

Proposal. Nothing here is applied. Step 1 is written out in
[STEP1.md](STEP1.md); the later steps are sketched here with the API they add.

## Goal

OptimalPowerFlow solves the steady state of a PhasorDynamics case and writes
the state file that `DynamicSimulation` reads. The operating point is new: it
comes from the case, the demand and the limits of the models, not from a given
dispatch.

```bash
build/examples/OptimalPowerFlow/SteadyState/SteadyState --case-file case.json --state-file demand.state.json --output-file state.json
build/application/PhasorDynamics/DynamicSimulation solver.json
```

## Architecture

One rule: each item of a PhasorDynamics case has one component here, found the
same way.

| PhasorDynamics case | OptimalPowerFlow component                   | Owns                               |
|---------------------|----------------------------------------------|------------------------------------|
| Bus                 | `Bus`, `BusInfinite`                         | $V_\mathrm{r}$, $V_\mathrm{i}$, the power balance |
| Signal              | `Signal`                                     | One value                          |
| Injection device    | `Genrou`, `Gensal`, `GenClassical`, `Regca`  | Its terminal current, its limits   |
| Load                | `LoadZ`, `LoadZIP`                           | Nothing                            |
| Branch              | `Branch`                                     | Nothing                            |
| Controller          | `Tgov1`, `Ieeet1`, `Reecb`, ...              | Nothing, limits on the signals it connects |

A component reads the variables of the component at each port and adds to its
constraints. That is the existing port mechanism, and nothing in it changes: a
device at a bus reads the voltage and adds power, a device at a signal reads
the value.

```
                 Bus (Vr, Vi | P, Q balance, VM2)
                  ^                 ^
      reads V,    |                 |   reads V,
      adds P, Q   |                 |   adds P, Q
                  |                 |
   Genrou (Ir, Ii | PM, EFD, IM2)   LoadZIP
        |              |
        | defines      | defines            step 3
        v              v
   Signal pmech    Signal efd
        ^              ^
        | limits       | limits             step 4
      Tgov1          Ieeet1
```

## Conventions

Model:

- One model per PhasorDynamics class, with its class name, its folder path
  under `OptimalPowerFlow/` and its namespace
  (`OptimalPowerFlow::Converter::Regca`).
- `explicit Model(const ModelDataT& data)`, where `ModelDataT` is the
  PhasorDynamics data type. No `<Model>Data.hpp`. Parameters come through
  `Model::ParameterReader`, the service status through
  `Model::InitialValueReader`.
- Files: `<Model>.hpp`, `<Model>Impl.hpp`, `<Model>Enzyme.cpp`,
  `<Model>DependencyTracking.cpp`, `CMakeLists.txt`, `README.md`.
- Enums in the model header: `<Model>InternalVariables`,
  `<Model>ExternalVariables`, `<Model>InternalConstraints`,
  `<Model>ExternalConstraints`. A limit row is named for its quantity, as
  `VM2` of `Bus` is.
- `static constexpr std::tuple PORTS{...}` names the PhasorDynamics ports the
  model connects, in order. The system connects a bus port to the bus of that
  number and a signal port to the signal of that id.
- Bases: the system calls `setSystemBase` after construction, and the model
  calls `setComponentBase` in `setDerivedParameters()`. Kernels use
  `toSystemBase` and `toComponentBase`.
- Service status: `bool in_service_` read with `value_or(in_service_)`, `u_`
  resolved in `setDerivedParameters()`. Out of service, `initialize()` fixes
  the variables at zero.
- A limit is an internal constraint tagged in `tagInequality()` with its
  bounds set in `initialize()`. A model does not widen a limit.
- An injection device owns $I_\mathrm{r}$, $I_\mathrm{i}$ on its own base and
  starts at zero. A controller owns nothing.
- No second derivative by hand. A model whose constraints are all linear does
  not override `evaluateHessian`.

README:

- The family layout, every heading present.
- Parameters and symbols are those of the PhasorDynamics README, linked, not
  repeated.
- Base factors are written $\dfrac{S^\mathrm{base}}{S^\mathrm{sys}}$, and
  `qramp` is written `\text{qramp}`.

Tests:

- In the existing suites. Round numbers by hand, Jacobians against
  `DependencyTracking`, structural entry counts, measured tolerances.

## Steps

| Step | Adds                                        | Solves after it                                  |
|------|---------------------------------------------|--------------------------------------------------|
| 1    | Injection devices                           | A system composed in code                        |
| 2    | The PhasorDynamics case as input            | A case of buses, branches, loads and machines    |
| 3    | Signals                                     | The same, with `pmech` and `efd` as values       |
| 4    | Controllers                                 | Hawaii, WECC240, ACTIVSg2000                     |
| 5    | State file and application                  | `SteadyState` then `DynamicSimulation`           |

Each step is one pull request and leaves the earlier files as they are, with
one exception that step 3 names.

### Step 1: injection devices

[STEP1.md](STEP1.md). `Genrou`, `Gensal`, `GenClassical`, `Converter::Regca`
in the role of `Generator`, the power bases and `qramp` on `Component`.

### Step 2: the PhasorDynamics case as input

The PhasorDynamics parser and `applyState` read the files. The system gains a
constructor from that data and one voltage option, because a PhasorDynamics
case has no voltage limits.

```cpp
      /// Steady state of a PhasorDynamics case with its state applied
      explicit SystemModel(const PhasorDynamics::SystemModelData<RealT, IdxT>& data);

      /// Set the voltage magnitude limits of every bus in p.u., before `allocate()`
      void setVoltageLimits(RealT Vmin, RealT Vmax);
```

Usage, which step 5 turns into the application:

```cpp
  auto data = PhasorDynamics::parseSystemModelData(case_file);
  PhasorDynamics::applyState(state_file, data);

  OptimalPowerFlow::SystemModel<double, size_t> model(data);
  model.setVoltageLimits(0.95, 1.05);
  model.allocate();
  model.initialize();
```

The constructor, one line per class. A class with no model here is an error
that names it, so no device is skipped in silence:

```cpp
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addSystem(const PhasorDataT& data)
    {
      for (const auto& bus : data.bus)
      {
        addBus(bus);
      }

      addDevices<Branch<ScalarT, IdxT>>(data.branch);
      addDevices<LoadZ<ScalarT, IdxT>>(data.loadz);
      addDevices<LoadZIP<ScalarT, IdxT>>(data.loadzip);
      addDevices<Genrou<ScalarT, IdxT>>(data.genrou);
      addDevices<Gensal<ScalarT, IdxT>>(data.gensal);
      addDevices<GenClassical<ScalarT, IdxT>>(data.genclassical);
      addDevices<Converter::Regca<ScalarT, IdxT>>(data.regca);

      rejectDevices(data.gov, "Tgov1");
      rejectDevices(data.exciter, "Ieeet1");
      // ... one line per class that later steps replace with addDevices

      for (const auto& subsystem : data.subsystems)
      {
        addSystem(subsystem);
      }
    }
```

A device of PhasorDynamics data connects by its `PORTS`. `bus(data, key)` is
the bus that `data` names at `key`; it throws, in the words `addDevice` uses
today, when the port has no bus or names an unknown one:

```cpp
    /// Device of a PhasorDynamics case, connected at each of its `PORTS` to the bus it names
    template <typename scalar_type, typename index_type>
    template <typename ModelT, typename DataT>
      requires requires { typename DataT::Buses; }
    ModelT* SystemModel<scalar_type, index_type>::addDevice(const DataT& data)
    {
      static_assert(ModelT::NUM_PORT_VARIABLES.size() == std::tuple_size_v<decltype(ModelT::PORTS)>);

      auto device = std::make_unique<ModelT>(data);
      device->setSystemBase(this->va_system_base_);

      IdxT       port    = 0;
      const auto connect = [&](const typename DataT::Buses key)
      {
        if (device->connect(port, bus(data, key)) != 0)
        {
          throw std::invalid_argument(
              std::format("{}: port '{}' does not fit its bus", data.disambiguation_string, Utilities::enum_name(key)));
        }
        ++port;
      };
      std::apply([&](const auto... key)
                 { (connect(key), ...); },
                 ModelT::PORTS);

      ModelT* const added = device.get();
      components_.push_back(std::move(device));
      return added;
    }
```

Network classes:

- `Bus` and `Branch` gain a constructor from the PhasorDynamics data. For
  `Branch` it is a change of reader only: the PhasorDynamics parameters `R`,
  `X`, `G`, `B`, `Gmag`, `Bmag` and initial values `tap`, `phase`,
  `in_service` already have the names of `BranchParameters`. `Smax` stays
  unbounded.
- `Bus` takes its limits from `setVoltageLimits`. Without a `BusInfinite` the
  first bus is the angle reference.
- `BusInfinite`: its voltage is fixed by bounds at the state value. It has no
  balance rows; a port to it reads the voltage and its power goes nowhere.
- `LoadZ`: its admittance from `R`, `X`.
- `LoadZIP`: the power of its state current at its state voltage, held
  constant. This is the demand.

```cpp
    /// Power that the state current draws at the state voltage [p.u.]
    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::setDerivedParameters()
    {
      u_ = ZERO<RealT>;
      if (in_service_)
      {
        u_ = ONE<RealT>;
      }

      P_ = u_ * (Vr_ * ir_ + Vi_ * ii_);
      Q_ = u_ * (Vi_ * ir_ - Vr_ * ii_);
    }
```

`LoadZIP` needs the state voltage of its bus, which is not in its own data.
The system gives it before `allocate()`, as it gives the system base. This is
the one place a device needs a value of another data entry, and it is a point
to settle in this step's review.

Tests: the PhasorDynamics toy cases that have no controllers solve from the
flat start; a class with no model is rejected by name.

### Step 3: signals

`Signal` is to a PhasorDynamics signal what `Bus` is to a bus, with one
variable and no constraints:

```cpp
    /// Internal variables of a `Signal`
    enum class SignalInternalVariables : size_t
    {
      S, ///< \f$s\f$ Value
    };

    /// Value of a PhasorDynamics signal, which the devices at its ports share
    template <typename scalar_type, typename index_type>
    class Signal final : public Component<scalar_type, index_type>
    {
      // ...
    public:
      using InternalVariablesT   = SignalInternalVariables;
      using ExternalVariablesT   = Utilities::EmptyEnum;
      using InternalConstraintsT = Utilities::EmptyEnum;
      using ExternalConstraintsT = Utilities::EmptyEnum;

      static constexpr std::array<IdxT, 0> NUM_PORT_VARIABLES{};
      static constexpr std::array<IdxT, 0> NUM_PORT_CONSTRAINTS{};

      /// A port to the signal reads its value
      static constexpr IdxT NUM_SHARED_VARIABLES = Utilities::enum_size<SignalInternalVariables>();

      explicit Signal(const PhasorDynamics::SignalNodeData<RealT, IdxT>& data);
    };
```

The system keeps `signals_` by id beside `buses_`. The `connect` of step 2
takes the two signal key types as well, and a port that the case leaves out
gets a signal of its own, so a machine with no governor needs no special case:

```cpp
      const auto connect = [&](const auto key)
      {
        using KeyT = std::remove_const_t<decltype(key)>;

        ComponentT* component = nullptr;
        if constexpr (std::is_same_v<KeyT, typename DataT::Buses>)
        {
          component = &bus(data, key);
        }
        else if constexpr (std::is_same_v<KeyT, typename DataT::SignalInputs>)
        {
          component = &signal(data.signal_inputs, key, data.disambiguation_string);
        }
        else
        {
          component = &signal(data.signal_outputs, key, data.disambiguation_string);
        }
        // connect and count the port as in step 2
      };
```

The step 1 models gain ports and the rows that define their signals. This is
the one edit to earlier files, and it only appends: the limit rows stay.

```diff
     enum class GenrouExternalVariables : size_t
     {
       VR, ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
       VI, ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
+      PMECH, ///< Mechanical power signal [p.u.]
+      EFDS,  ///< Field voltage signal [p.u.]
     };

     enum class GenrouInternalConstraints : size_t
     {
       PM,  ///< \f$P_\mathrm{m}\f$ Mechanical power [p.u.]
       EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage [p.u.]
       IM2, ///< \f$I_\mathrm{r}^2 + I_\mathrm{i}^2\f$ Squared current magnitude [p.u.]
+      PMECH, ///< Mechanical power that the `pmech` signal carries [p.u.]
+      EFDS,  ///< Field voltage that the `efd` signal carries [p.u.]
     };
```

```diff
-      static constexpr std::tuple PORTS{PhasorDynamics::GenrouBuses::bus};
+      static constexpr std::tuple PORTS{PhasorDynamics::GenrouBuses::bus,
+                                        PhasorDynamics::GenrouSignalInputs::pmech,
+                                        PhasorDynamics::GenrouSignalInputs::efd};
```

```diff
-      g[PM]  = this->toSystemBase(vr * ir + vi * ii + Ra_ * im2);
-      g[EFD] = (ONE<RealT> + ksat) * psidpp + (Xd_ - Xdpp_) * id;
-      g[IM2] = im2;
+      const ScalarT pm  = this->toSystemBase(vr * ir + vi * ii + Ra_ * im2);
+      const ScalarT efd = (ONE<RealT> + ksat) * psidpp + (Xd_ - Xdpp_) * id;
+
+      g[PM]    = pm;
+      g[EFD]   = efd;
+      g[IM2]   = im2;
+      g[PMECH] = -external[PMECH] + pm;
+      g[EFDS]  = -external[EFDS] + efd;
```

The enumerator names for the two signal rows are placeholders; they need names
that do not collide with the limit rows.

`Regca` gains `ipcmd`, `iqcmd` and `qbranch` the same way: three equality rows
that give the active current, the reactive current and the reactive power of
its terminal current to those signals. `ConstantSignalSource` fixes its signals
by bounds at `Sr`, `Si`. A `FunctionSignalSource` has no steady state and is
rejected.

### Step 4: controllers

A controller owns nothing. It connects the signals (and the bus, if it has
one) that its limits are written in, and adds inequality rows. A governor as
the smallest case:

```cpp
      /// Internal constraints of a `Tgov1`, its limits
      enum class Tgov1InternalConstraints : size_t
      {
        PV, ///< \f$P_v\f$ Valve position [p.u.]
      };

      /// Ports of the PhasorDynamics class that the model connects, in order
      static constexpr std::tuple PORTS{PhasorDynamics::Governor::Tgov1SignalOutputs::pmech};
```

```cpp
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::initialize()
      {
        const auto PV = static_cast<size_t>(Tgov1InternalConstraints::PV);

        g_lower_.getData()[PV] = Pvmin_;
        g_upper_.getData()[PV] = Pvmax_;
        return 0;
      }

      /// At zero speed deviation the valve position is the mechanical power on the turbine base
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Tgov1<scalar_type, index_type>::internalConstraints([[maybe_unused]] const ScalarT* x,
                                                          const ScalarT*                  external,
                                                          ScalarT*                        g) const
      {
        const auto PMECH = static_cast<size_t>(Tgov1ExternalVariables::PMECH);
        const auto PV    = static_cast<size_t>(Tgov1InternalConstraints::PV);

        g[PV] = this->toComponentBase(external[PMECH]);
      }
```

Order, each class with its README first:

1. Governors: `Tgov1`, `GastPti`, `Hygov`.
2. Exciters: `SexsPti`, `Ieeet1`, `Esdc1a`.
3. Renewable controls: `Reecb`, `Repca`.
4. `Ieeest`: at rest with zero output, so its output signal is fixed at zero.

The references (`pref`, `vref`, `qext`) are not variables here. A limit is
written on the signal the controller drives, and PhasorDynamics finds the
reference at its own initialization.

### Step 5: state file and application

The solution goes back into the data by device id, and one writer turns the
data into a state file. The system keeps each injection class by id, as
`generators_` is kept today:

```cpp
      /// Set the initial values of `data`, the case this system was built from, to the solution
      void setInitialValues(PhasorDataT& data) const;
```

```cpp
    template <typename scalar_type, typename index_type>
    template <typename ModelT, typename DataT>
    void SystemModel<scalar_type, index_type>::setTerminalCurrent(const std::map<std::string, ModelT*>& devices,
                                                                  std::vector<DataT>&                   list)
    {
      using InitialValue = typename DataT::InitialValues;

      for (auto& entry : list)
      {
        const ModelT* device                   = devices.at(entry.disambiguation_string);
        entry.initial_values[InitialValue::ir] = static_cast<RealT>(device->Ir());
        entry.initial_values[InitialValue::ii] = static_cast<RealT>(device->Ii());
      }
    }
```

```cpp
    /// Write the initial values of system model data to a JSON state file
    void writeState(const std::filesystem::path& filePath, const SystemModelData<double, size_t>& data);
```

`writeState` and its `writeDeviceState` are those of `2135a06a3`, in
`PhasorDynamics/SystemModelData`. The application
`examples/OptimalPowerFlow/SteadyState` is parse, apply state, construct,
`setVoltageLimits`, solve with `bound_relax_factor` zero,
`setInitialValues`, `writeState`.

Tests: Hawaii, WECC240 and ACTIVSg2000 as `ctest` cases with a reference
loading, and for each the PhasorDynamics simulation from the written state
stays at rest.

## What changes against `2135a06a3`

- The steps are separate, and the first is four models with no system change.
- `in_service` follows the `Generator` convention.
- The solution is written back by device id, not by case order.
- A class with no model is an error by name. `Ieeest` gets a model.
- The machines keep limits of their own, so a machine with no governor or
  exciter is still bounded.
- GENROU uses $X''_q$ where the PhasorDynamics model does.

## Open points

1. The limits of step 1, [STEP1.md](STEP1.md) section 2.
2. Where `LoadZIP` gets its state voltage, step 2.
3. Whether the demand should be given as power on the load, with the state
   current only a result. Step 2 keeps the earlier rule.
4. `BusInfinite` supplies power at no loading, so machines beside one go to
   zero output. A limit or a loading term for it is not designed.
5. Models here repeat the steady state of the PhasorDynamics models. Step 5
   checks the pair on whole cases; a check per model, the PhasorDynamics
   residual at the solved point, is possible in each step if you want the tie
   earlier.
