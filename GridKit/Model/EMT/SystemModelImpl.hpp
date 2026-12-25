/**
 * @file SystemModelImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EMT system model.
 *
 * The local variables and indices of a component are defined in
 * `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <exception>
#include <format>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/ComponentLibrary.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct the buses, then the devices, and the monitor sinks of `data`.
     *
     * @throws std::invalid_argument for a device among the buses or a bus
     *         among the devices, an unknown bus or name, a duplicate id, a bus
     *         port that the case leaves out, a missing initial value, or a
     *         signal without exactly one source.
     *
     * @post Every bus port and signal input is connected.
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel(const SystemModelData<RealT, IdxT>& data)
      : has_state_(data.has_state),
        monitor_(std::make_unique<MonitorT>(this->time()))
    {
      this->id_ = "SystemModel";
      this->setSystemBase(data.freq_base, data.va_base);

      for (const auto& bus : data.buses)
      {
        const auto* bus_data = std::get_if<typename BusT::ModelDataT>(&bus.model);
        if (bus_data == nullptr)
        {
          throw std::invalid_argument(std::format("EMT::SystemModel: entry {} is not a bus", bus.id));
        }
        if (!system_buses_.emplace(bus.id, &addDevice<BusT>(bus, *bus_data)).second)
        {
          throw std::invalid_argument(std::format("EMT::SystemModel: duplicate bus {}", bus.id));
        }
      }
      for (const auto& device : data.devices)
      {
        if (!devices_.emplace(device.id, &add(device)).second)
        {
          throw std::invalid_argument(std::format("EMT::SystemModel: duplicate device {}", device.id));
        }
      }

      connectSignals();

      for (const auto& sink : data.monitor_sink)
      {
        monitor_->addSink(sink);
      }
    }

    /**
     * @brief Add the library model of `device`.
     *
     * @param[in] device Case entry of a device.
     *
     * @throws std::invalid_argument if the model is not a device.
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::ComponentT&
    SystemModel<scalar_type, index_type>::add(const DeviceDataT& device)
    {
      ComponentT* added = nullptr;
      ComponentLibrary<ScalarT, IdxT>::forEach(
          [&]<typename ModelT>(std::type_identity<ModelT>, const auto&)
          {
            if (const auto* data = std::get_if<typename ModelT::ModelDataT>(&device.model); data && !std::is_same_v<ModelT, BusT>)
            {
              added = &addDevice<ModelT>(device, *data);
            }
          });
      if (added == nullptr)
      {
        throw std::invalid_argument(std::format("{}: expected an EMT device", device.id));
      }
      return *added;
    }

    /// Add `component`, whose variables follow those of the components before it
    template <typename scalar_type, typename index_type>
    template <typename ModelT>
    ModelT& SystemModel<scalar_type, index_type>::addComponent(std::unique_ptr<ModelT> component)
    {
      ComponentT& added  = *component;
      added.offset_      = this->size_;
      this->size_       += added.size_;

      if (added.hasHistory())
      {
        histories_.push_back(&added);
      }

      ModelT& model = *component;
      components_.push_back(std::move(component));
      return model;
    }

    /**
     * @brief Construct a `ModelT` from `device`, connected to its buses, with
     *        its signal outputs and monitors.
     *
     * @tparam ModelT Model of the entry.
     * @param[in] device Case entry of a bus or a device.
     * @param[in] data Model parameters and initial values.
     *
     * @throws std::invalid_argument if a parameter, port or monitor is
     *         invalid, a bus port is left out, or a signal has a source.
     */
    template <typename scalar_type, typename index_type>
    template <typename ModelT, typename DataT>
    ModelT& SystemModel<scalar_type, index_type>::addDevice(const DeviceData<RealT, IdxT, DataT>& device, const typename ModelT::ModelDataT& data)
    {
      using BusesT         = typename ModelT::BusesT;
      using SignalInputsT  = typename ModelT::SignalInputsT;
      using SignalOutputsT = typename ModelT::SignalOutputsT;
      using MonitorsT      = typename ModelT::MonitorableVariablesT;
      using InitialValuesT = typename ModelT::ModelDataT::InitialValues;
      static_assert(Utilities::enum_names_distinct<BusesT, SignalInputsT>()
                        && Utilities::enum_names_distinct<BusesT, SignalOutputsT>()
                        && Utilities::enum_names_distinct<SignalInputsT, SignalOutputsT>(),
                    "each port of a model needs its own name");

      std::unique_ptr<ModelT> constructed;
      try
      {
        constructed = std::make_unique<ModelT>(data);
      }
      catch (const std::exception& error)
      {
        throw std::invalid_argument(std::format("{}: {}: {}", device.id, ModelT::CLASS_NAME, error.what()));
      }

      ModelT&     model     = addComponent(std::move(constructed));
      ComponentT& component = model;
      component.id_         = device.id;

      for (const auto& [name, number] : device.ports)
      {
        if (Utilities::enum_cast<SignalInputsT>(name) || Utilities::enum_cast<SignalOutputsT>(name))
        {
          continue;
        }

        const auto port = Utilities::enumKey<BusesT>(name, "port", device.id);
        if (component.connect(static_cast<IdxT>(port), bus(std::to_string(number))) != 0)
        {
          throw std::invalid_argument(std::format("{}: port '{}' and bus {} differ in number of phases", device.id, name, number));
        }
      }
      for (const auto port : Utilities::enum_values<BusesT>())
      {
        if (component.bus_ports_[static_cast<IdxT>(port)] == nullptr)
        {
          throw std::invalid_argument(std::format("{}: port '{}' has no bus", device.id, Utilities::enum_name(port)));
        }
      }

      for (const auto& name : device.mon)
      {
        monitored_.add(model, Utilities::enumKey<MonitorsT>(name, "monitor", device.id));
      }

      if constexpr (Utilities::enum_size<SignalOutputsT>() > 0)
      {
        static_assert(ModelT::SIGNAL_OUTPUTS.size() == Utilities::enum_size<SignalOutputsT>());
        for (const auto output : Utilities::enum_values<SignalOutputsT>())
        {
          const std::string name{Utilities::enum_name(output)};
          const auto        signal = component.internalSignal(ModelT::SIGNAL_OUTPUTS[static_cast<size_t>(output)]);
          if (const auto port = device.ports.find(name); port != device.ports.end())
          {
            signals_.add(port->second, signal);
          }
          if (has_state_)
          {
            const auto  key           = Utilities::enumKey<InitialValuesT>(name, "initial value", device.id);
            const auto& value         = requireInitialValue(data, key, signal.size());
            const auto  derivative    = ModelT::initialDerivative(output);
            const auto [it, inserted] = outputs_.emplace(signal.variableIndex(), SignalOutput{&component, Utilities::enum_name(output), value, derivative});
            if (!inserted && (!value.matches(it->second.value) || derivative != it->second.derivative))
            {
              throw std::invalid_argument(std::format("{}: inconsistent initial values for outputs '{}' and '{}'", device.id, name, it->second.name));
            }
          }
        }
      }

      for (const auto input : Utilities::enum_values<SignalInputsT>())
      {
        const std::string name{Utilities::enum_name(input)};
        SignalInput       entry{.component = &component, .input = static_cast<IdxT>(input), .name = Utilities::enum_name(input), .size = component.inputSize(input)};
        if (const auto port = device.ports.find(name); port != device.ports.end())
        {
          if constexpr (requires { ModelT::ZERO_CROSSING; })
          {
            if (input == ModelT::ZERO_CROSSING.input)
            {
              throw std::invalid_argument(std::format("{}: signal input '{}' cannot be connected, since it changes at a zero crossing", device.id, name));
            }
          }
          entry.source = port->second;
        }
        if (has_state_)
        {
          const auto key = Utilities::enumKey<InitialValuesT>(name, "initial value", device.id);
          entry.value    = requireInitialValue(data, key, entry.size);
        }
        inputs_.push_back(std::move(entry));
      }
      return model;
    }

    /// All outputs are registered before any input is connected.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::connectSignals()
    {
      num_inputs_ = 0;
      for (auto& entry : inputs_)
      {
        if (entry.source)
        {
          entry.component->connect(entry.input, signals_.get(*entry.source, entry.size));
        }
        else
        {
          entry.first = num_inputs_;
          entry.component->connect(entry.input, SignalT::input(num_inputs_, entry.size));
          num_inputs_ += entry.size;
        }
      }
    }

    /**
     * @brief Check the system bases, components and connections.
     *
     * Each bus port is connected to a bus of this system, and each signal
     * input is connected.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks SystemModel<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks;
      checks.check(std::isfinite(this->freq_system_base_) && this->freq_system_base_ > ZERO<RealT>, "freq_base must be finite and positive");
      checks.check(std::isfinite(this->va_system_base_) && this->va_system_base_ > ZERO<RealT>, "va_base must be finite and positive");

      for (const auto& component : components_)
      {
        const auto component_checks = component->verify();
        for (const auto& error : component_checks.errors())
        {
          checks.fail(std::format("{}: {}", component->id(), error));
        }

        for (IdxT port = 0; port < component->bus_ports_.size(); ++port)
        {
          const BusT* bus   = component->bus_ports_[port];
          bool        owned = false;
          if (bus != nullptr)
          {
            const auto found = system_buses_.find(bus->id());
            owned            = found != system_buses_.end() && found->second == bus;
          }
          checks.check(owned, std::format("{}: bus port {} is not connected to a bus of this system", component->id(), port));
        }
        for (IdxT input = 0; input < component->signal_inputs_.size(); ++input)
        {
          checks.check(component->signal_inputs_[input].has_value(), std::format("{}: signal input {} is not connected", component->id(), input));
        }
      }

      return checks;
    }

    /**
     * @brief Verify the system, compose the system vectors, allocate the
     *        Jacobian and start the monitor.
     *
     * @return 0 on success, 1 if a check fails or an allocation fails.
     *
     * @post Each component views its block of the system vectors.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::allocate()
    {
      const auto checks = verify();
      for (const auto& error : checks.errors())
      {
        Log::error() << error << '\n';
      }
      if (!checks.passed())
      {
        return 1;
      }

      if (compose() != 0 || allocateDerivatives() != 0)
      {
        Log::error() << "EMT::SystemModel: failed to allocate the system vectors and derivatives\n";
        return 1;
      }

      monitor_->addMonitor(&monitored_);
      monitor_->start();
      return 0;
    }

    /**
     * @brief Set the system inputs, then initialize the buses and the devices,
     *        and check that the state is consistent.
     *
     * @return 0 on success, 1 if the state is missing or inconsistent.
     *
     * @pre `allocate` has succeeded.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::initialize()
    {
      if (!has_state_)
      {
        Log::error() << "EMT::SystemModel: missing initial values\n";
        return 1;
      }
      this->updateTime(ZERO<RealT>, ZERO<RealT>);
      waiting_.clear();
      if (y_.setToZero() != 0 || yp_.setToZero() != 0 || initializeInputs() != 0)
      {
        return 1;
      }
      for (const auto& component : components_)
      {
        if (component->initialize() != 0)
        {
          Log::error() << "Failed to initialize " << component->id() << '\n';
          return 1;
        }
      }
      y_.setDataUpdated();
      yp_.setDataUpdated();

      if (checkOutputs() != 0)
      {
        return 1;
      }
      std::vector<InitialState> state(size());
      for (const auto& component : components_)
      {
        if (component->checkInitialState(state) != 0)
        {
          return 1;
        }
      }
      return checkInitialResidual(state);
    }

    /// Check both ends of each signal before any model initializes and set the open inputs.
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::initializeInputs()
    {
      for (const SignalInput& input : inputs_)
      {
        if (input.source)
        {
          const auto& signal = *input.component->signal_inputs_[input.input];
          if (!input.value.matches(outputs_.at(signal.variableIndex()).value))
          {
            Log::error() << input.component->id() << ": initial value of '" << input.name << "' disagrees with signal " << *input.source << '\n';
            return 1;
          }
          continue;
        }
        if (input.value.omega != ZERO<RealT>)
        {
          Log::error() << input.component->id() << ": open signal input '" << input.name << "' requires " << input.size << " constants\n";
          return 1;
        }
        for (IdxT entry = 0; entry < input.size; ++entry)
        {
          u_.getData()[input.first + entry] = input.value.values[entry].real();
        }
      }
      u_.setDataUpdated();
      return 0;
    }

    /// Check the initialized source variables against the state.
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::checkOutputs() const
    {
      for (const auto& [first, output] : outputs_)
      {
        const size_t size = output.value.values.size();
        if (!output.value.matches({y_.getData() + first, size}, {yp_.getData() + first, size}, output.derivative))
        {
          Log::error() << output.component->id() << ": signal output '" << output.name << "' is inconsistent with the state\n";
          return 1;
        }
      }
      return 0;
    }

    /// Check constant and sinusoidal injections separately, then the assembled DAE at the initial time.
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::checkInitialResidual(std::span<const InitialState> state)
    {
      for (const auto& [number, bus] : system_buses_)
      {
        for (IdxT phase = 0; phase < bus->size_; ++phase)
        {
          const auto& row = state[bus->balance() + phase];
          for (const auto& balance : {row.dc, row.ac})
          {
            if (!std::isfinite(balance.scale) || !(std::abs(balance.sum) <= INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, balance.scale)))
            {
              Log::error() << "Inconsistent current balance at bus " << number << ", phase " << phase << '\n';
              return 1;
            }
          }
        }
      }
      if (evaluateResidual() != 0)
      {
        return 1;
      }
      for (IdxT row = 0; row < size(); ++row)
      {
        const auto residual = f_.getData()[row];
        if (!std::isfinite(state[row].scale) || !(std::abs(residual) <= INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, state[row].scale)))
        {
          Log::error() << "Inconsistent initial state at row " << row << ", residual " << residual << '\n';
          return 1;
        }
      }
      return 0;
    }

    /**
     * @brief Set the tolerances of the buses, then of the devices.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0 on success, or the status of the first component that fails.
     *
     * @pre `allocate` has succeeded.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      if (abs_tol_.setToConst(static_cast<ScalarT>(rel_tol)) != 0)
      {
        return 1;
      }
      for (const auto& component : components_)
      {
        const int status = component->setAbsoluteTolerance(rel_tol);
        if (status != 0)
        {
          return status;
        }
      }
      abs_tol_.setDataUpdated();
      return 0;
    }

    /**
     * @brief Zero the system residual, then add the residual of every component.
     *
     * @return 0 on success, or the status of the first component that fails.
     *
     * @pre `allocate` has succeeded.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateResidual()
    {
      f_.setToZero();
      for (const auto& component : components_)
      {
        const int status = component->evaluateResidual();
        if (status != 0)
        {
          return status;
        }
      }
      f_.setDataUpdated();
      return 0;
    }

    /**
     * @brief Set `entry` to `value` when system variable `variable` is zero:
     *        now if it is, and otherwise when it crosses zero.
     *
     * The model keeps the variable at zero where the entry is one, so the
     * solution there is zero only to round-off and is not compared.
     *
     * @param[in,out] entry System input, zero or one.
     * @param[in] value Zero or one.
     * @param[in] variable System variable.
     * @return Whether the entry changes from one to zero, which requires
     *         consistent initial conditions.
     */
    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::setAtZero(ScalarT& entry, RealT value, IdxT variable)
    {
      std::erase_if(waiting_, [&](const Waiting& waiting)
                    { return waiting.entry == &entry; });

      const bool was_open = entry != ZERO<RealT>;
      if (was_open || y_.getData()[variable] == ZERO<RealT>)
      {
        entry = value;
        return was_open && value == ZERO<RealT>;
      }
      if (value != ZERO<RealT>)
      {
        waiting_.push_back({&entry, value, variable});
      }
      return false;
    }

    /// Whether a component has delays
    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::hasHistory() const
    {
      return !histories_.empty();
    }

    /// Add the current solution to the delays
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::acceptStep(RealT t, bool restart)
    {
      for (ComponentT* component : histories_)
      {
        component->acceptStep(t, restart);
      }
    }

    /// Next time at which a delayed value jumps or turns
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::RealT SystemModel<scalar_type, index_type>::nextArrival() const
    {
      RealT t = std::numeric_limits<RealT>::infinity();
      for (const ComponentT* component : histories_)
      {
        t = std::min(t, component->nextArrival());
      }
      return t;
    }

    /// Move every delay past its arrivals at `t`, and return whether a value jumps
    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::applyArrival(RealT t)
    {
      bool jump = false;
      for (ComponentT* component : histories_)
      {
        jump = component->applyArrival(t) || jump;
      }
      return jump;
    }

    /// Number of variables that the waiting system inputs wait for
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT SystemModel<scalar_type, index_type>::sizeRoots()
    {
      return waiting_.size();
    }

    /// Write the variables that the waiting system inputs wait for to `roots`
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateRoots(const ScalarT* y, RealT* roots)
    {
      for (IdxT root = 0; root < waiting_.size(); ++root)
      {
        roots[root] = y[waiting_[root].variable];
      }
      return 0;
    }

    /// Set the waiting system inputs whose variables crossed zero. Such a variable is at its root, so it is zero.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::applyRoots(const std::vector<bool>& crossed)
    {
      std::vector<Waiting> remaining;
      for (IdxT root = 0; root < waiting_.size(); ++root)
      {
        const Waiting& waiting = waiting_[root];
        if (crossed[root])
        {
          *waiting.entry                 = waiting.value;
          y_.getData()[waiting.variable] = ZERO<RealT>;
        }
        else
        {
          remaining.push_back(waiting);
        }
      }
      waiting_ = std::move(remaining);
    }

    /**
     * @brief Number of system variables, zero before `allocate`.
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT SystemModel<scalar_type, index_type>::size()
    {
      return y_.getSize();
    }

    /**
     * @brief Number of nonzeros of the system Jacobian, zero before `allocate`.
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::IdxT SystemModel<scalar_type, index_type>::nnz()
    {
      IdxT nnz = 0;
      if (jacobian_)
      {
        nnz = jacobian_->getNnz();
      }
      return nnz;
    }

    /**
     * @brief System Jacobian in CSR format, null before `allocate`.
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::CsrMatrixT* SystemModel<scalar_type, index_type>::getCsrJacobian() const
    {
      return jacobian_.get();
    }

    /**
     * @brief True if the monitor has entries to write.
     */
    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::monitoring() const
    {
      return !monitor_->empty();
    }

    /**
     * @brief Write the monitored variables to the monitor sinks.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::printMonitoredVariables() const
    {
      monitor_->print();
    }

    /**
     * @brief Start the monitor output.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::startMonitor()
    {
      monitor_->start();
    }

    /**
     * @brief Stop the monitor output.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::stopMonitor()
    {
      monitor_->stop();
    }

    /**
     * @brief Bus of case number `number`.
     *
     * @throws std::invalid_argument if the system has no such bus.
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::BusT&
    SystemModel<scalar_type, index_type>::bus(const std::string& number) const
    {
      const auto found = system_buses_.find(number);
      if (found == system_buses_.end())
      {
        throw std::invalid_argument(std::format("EMT::SystemModel: unknown bus {}", number));
      }
      return *found->second;
    }

    /**
     * @brief Device of case id `id`.
     *
     * @throws std::invalid_argument if the system has no such device.
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::ComponentT&
    SystemModel<scalar_type, index_type>::device(const std::string& id) const
    {
      const auto found = devices_.find(id);
      if (found == devices_.end())
      {
        throw std::invalid_argument(std::format("EMT::SystemModel: unknown device {}", id));
      }
      return *found->second;
    }

    /**
     * @brief Size the system vectors and bind each component to its block.
     *
     * @return 0 on success, 1 if a vector cannot be sized or bound.
     *
     * @pre `verify` has passed.
     * @post The system values, derivatives and inputs are zero, and every
     *       component has its indices.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::compose()
    {
      const IdxT size = this->size_;
      if (y_.resize(size) != 0
          || yp_.resize(size) != 0
          || f_.resize(size) != 0
          || abs_tol_.resize(size) != 0
          || u_.resize(num_inputs_) != 0
          || y_.setToZero() != 0
          || yp_.setToZero() != 0
          || u_.setToZero() != 0)
      {
        return 1;
      }
      tag_.assign(size, false);

      for (const auto& component : components_)
      {
        if (component->bind(y_, yp_, f_, abs_tol_, u_) != 0)
        {
          return 1;
        }
        component->setSystemBase(this->freq_system_base_, this->va_system_base_);
        component->clock_ = this->clock_;
      }
      return 0;
    }
  } // namespace EMT
} // namespace GridKit
