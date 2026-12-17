/**
 * @file SystemModelImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EMT system model.
 *
 * The local variables, connections and indices of a component are defined in
 * `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <concepts>
#include <exception>
#include <format>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include <GridKit/Model/EMT/ComponentDataJSONParser.hpp>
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
     * @throws std::invalid_argument for an unknown class, bus, device or name, or a duplicate id.
     *
     * @post Every device is connected to its buses and every device
     *       input to what it reads, and `blocks_` lists each component before
     *       its submodels.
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
        if (!system_buses_.emplace(bus.id, &add(bus)).second)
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

      // An input may read a device that the case lists later
      for (const auto& device : data.devices)
      {
        connect(device);
      }
      addSignals();

      for (const auto& sink : data.monitor_sink)
      {
        monitor_->addSink(sink);
      }
    }

    /**
     * @brief Add the library model of the class that `device` names.
     *
     * @param[in] device Case entry of a bus or a device.
     *
     * @throws std::invalid_argument if no library model has that class.
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::ComponentT&
    SystemModel<scalar_type, index_type>::add(const DeviceDataT& device)
    {
      ComponentT* added = nullptr;
      ComponentLibrary<ScalarT, IdxT>::forEach(
          [&]<typename ModelT>(std::type_identity<ModelT>, const auto& manifest)
          {
            if (manifest.class_name == device.device_class)
            {
              added = &addDevice<ModelT>(device);
            }
          });
      if (added == nullptr)
      {
        throw std::invalid_argument(std::format("{}: unknown class '{}'", device.id, device.device_class));
      }
      return *added;
    }

    /**
     * @brief Construct a `ModelT` from `device`, with its monitors.
     *
     * @tparam ModelT Library model of the entry.
     * @param[in] device Case entry of a bus or a device.
     *
     * @throws std::invalid_argument if the parameters are invalid or a
     *         monitor is unknown.
     */
    template <typename scalar_type, typename index_type>
    template <typename ModelT>
    ModelT& SystemModel<scalar_type, index_type>::addDevice(const DeviceDataT& device)
    {
      std::unique_ptr<ModelT> model;
      try
      {
        using ModelDataT = typename ModelT::ModelDataT;
        auto data        = device.params.template get<ModelDataT>();
        for (const auto& [name, value] : device.initial_values)
        {
          const auto key = Utilities::enumKey<typename ModelDataT::InitialValues>(name, "initial value", device.id);
          data.initial_values.emplace(key, value);
        }
        model = std::make_unique<ModelT>(data);
      }
      catch (const std::exception& error)
      {
        throw std::invalid_argument(std::format("{}: {}: {}", device.id, device.device_class, error.what()));
      }
      ComponentT& component = *model;
      component.id_         = device.id;

      ModelT& added = *model;
      addBlocks(component);
      for (const auto& name : device.mon)
      {
        addMonitor(ModelT::CLASS_NAME, added, name);
      }
      components_.push_back(std::move(model));
      return added;
    }

    /**
     * @brief Add the columns of monitor `name` of `model`.
     *
     * The name is an internal variable or an output of the model, or
     * `symbol.name` for one of its submodel `symbol`.
     *
     * @tparam ModelT Model of the device or of one of its submodels.
     * @param[in] device_class Class of the device.
     * @param[in] model Device, or submodel, that owns the monitor.
     * @param[in] name Monitor as the case names it.
     *
     * @throws std::invalid_argument if the name is unknown.
     */
    template <typename scalar_type, typename index_type>
    template <typename ModelT>
    void SystemModel<scalar_type, index_type>::addMonitor(std::string_view device_class, ModelT& model, const std::string& name)
    {
      if constexpr (requires { typename ModelT::SubmodelsT; })
      {
        const auto dot = name.find('.');
        if (dot != std::string::npos)
        {
          const auto symbol = Utilities::enumKey<typename ModelT::SubmodelsT>(name.substr(0, dot), "submodel", model.id());
          addMonitor(device_class, model.submodel(symbol), name.substr(dot + 1));
          return;
        }
      }

      if constexpr (!std::same_as<typename ModelT::OutputsT, Utilities::EmptyEnum>)
      {
        const auto output = Utilities::enum_cast<typename ModelT::OutputsT>(name);
        if (output.has_value())
        {
          monitored_.add(device_class, model, output.value());
          return;
        }
      }
      monitored_.add(device_class, model, Utilities::enumKey<typename ModelT::InternalVariablesT>(name, "monitor", model.id()));
    }

    /**
     * @brief Connect the buses, inputs and outputs of `device` to what the case names.
     *
     * A bus is required. An input that the case leaves out reads a constant
     * signal, unless the model has connected it, and an output that it
     * leaves out stays unconnected.
     *
     * @param[in] device Case entry of a device that `add` has constructed.
     *
     * @throws std::invalid_argument if a name, bus or device is unknown, a
     *         bus is left out, or a connection does not fit what it names.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::connect(const DeviceDataT& device)
    {
      ComponentLibrary<ScalarT, IdxT>::visit(
          this->device(device.id),
          [&](auto& model)
          {
            using ModelT = std::remove_reference_t<decltype(model)>;

            // Connects each enumerator of `EnumT`, a `kind` of the model, to what the case names, and calls `absent` for one it leaves out
            const auto wire = [&]<typename EnumT>(std::type_identity<EnumT>,
                                                  std::string_view                          kind,
                                                  std::vector<Connection>&                  connections,
                                                  const std::map<std::string, std::string>& entries,
                                                  int (SystemModel::*resolve)(Connection&, const std::string&),
                                                  auto absent)
            {
              std::map<EnumT, std::string> references;
              for (const auto& [name, reference] : entries)
              {
                references[Utilities::enumKey<EnumT>(name, kind, device.id)] = reference;
              }
              for (const EnumT symbol : Utilities::enum_values<EnumT>())
              {
                Connection& connection = connections[static_cast<IdxT>(symbol)];
                const auto  reference  = references.find(symbol);
                if (reference == references.end())
                {
                  absent(connection, Utilities::enum_name(symbol));
                  continue;
                }
                if (connection.component != nullptr)
                {
                  throw std::invalid_argument(std::format("{}: {} '{}' is connected by the model", device.id, kind, Utilities::enum_name(symbol)));
                }
                if ((this->*resolve)(connection, reference->second) != 0)
                {
                  throw std::invalid_argument(
                      std::format("{}: {} '{}' does not fit '{}'", device.id, kind, Utilities::enum_name(symbol), reference->second));
                }
              }
            };

            ComponentT& component = model;
            wire(std::type_identity<typename ModelT::BusesT>{}, "bus", component.buses_, device.buses, &SystemModel::connectBus, [&device](Connection&, std::string_view name)
                 { throw std::invalid_argument(std::format("{}: bus '{}' is not connected", device.id, name)); });

            // An input with a `ZERO_CROSSING` reads constant signals of its own, which take the command that the case names
            std::map<std::string, std::string> inputs = device.inputs;
            if constexpr (requires { ModelT::ZERO_CROSSING; })
            {
              auto& input          = component.inputs_[static_cast<IdxT>(ModelT::ZERO_CROSSING.input)];
              input.fixed          = true;
              const auto name      = Utilities::enum_name(ModelT::ZERO_CROSSING.input);
              const auto reference = inputs.extract(std::string{name});
              if (!reference.empty())
              {
                Command command{{}, &input, &component, component.offset(ModelT::ZERO_CROSSING.variable)};
                command.source.indices.resize(command.input->indices.size());
                if (connect(command.source, reference.mapped()) != 0)
                {
                  throw std::invalid_argument(
                      std::format("{}: input '{}' does not fit '{}'", device.id, name, reference.mapped()));
                }

                const auto* signal = modelCast<Signal<ScalarT, IdxT>>(command.source.component);
                if (signal == nullptr || !signal->constant())
                {
                  throw std::invalid_argument(
                      std::format("{}: input '{}' needs a constant signal", device.id, name));
                }
                commands_.push_back(std::move(command));
              }
            }

            wire(std::type_identity<typename ModelT::InputsT>{}, "input", component.inputs_, inputs, &SystemModel::connect, [this](Connection& input, std::string_view)
                 {
                   if (input.component == nullptr)
                   {
                     unconnected_inputs_.push_back(&input);
                   } });
            wire(std::type_identity<typename ModelT::OutputsT>{}, "output", component.outputs_, device.outputs, &SystemModel::connectBus, [](Connection&, std::string_view) {});
          });
    }

    /**
     * @brief Connect `connection` to the voltages of bus `number`.
     *
     * @param[in,out] connection Bus or output of a device.
     * @param[in] number Bus that the case names.
     * @return 0 on success, 1 if the connection does not fit the bus.
     *
     * @throws std::invalid_argument if the bus is unknown.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::connectBus(Connection& connection, const std::string& number)
    {
      ComponentT& target = bus(number);
      if (target.size_ != connection.indices.size())
      {
        return 1;
      }
      connection.component = &target;
      std::iota(connection.indices.begin(), connection.indices.end(), 0);
      return 0;
    }

    /**
     * @brief Connect input `connection` to what `reference` names.
     *
     * A bus number names the voltages of the bus, and `owner.name` an
     * internal variable of device or bus `owner`: the connection is to those
     * variables. `owner.name` may instead name an output, which the input
     * reads through a signal that `addSignals` adds.
     *
     * @param[in,out] connection Input of a device.
     * @param[in] reference What the case names.
     * @return 0 on success, 1 if the connection does not fit what it names.
     *
     * @throws std::invalid_argument if the owner or the name is unknown.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::connect(Connection& connection, const std::string& reference)
    {
      // Connects to the `size` local variables of `component` from `first`
      const auto variables = [&connection](ComponentT& component, IdxT first, IdxT size)
      {
        if (size != connection.indices.size())
        {
          return 1;
        }
        connection.component = &component;
        std::iota(connection.indices.begin(), connection.indices.end(), first);
        return 0;
      };

      const auto dot = reference.rfind('.');
      if (dot == std::string::npos)
      {
        return connectBus(connection, reference);
      }

      const std::string name   = reference.substr(dot + 1);
      ComponentT&       target = owner(reference.substr(0, dot));

      int status = 0;
      ComponentLibrary<ScalarT, IdxT>::visit(
          target,
          [&](auto& model)
          {
            using ModelT = std::remove_reference_t<decltype(model)>;

            if constexpr (!std::same_as<typename ModelT::OutputsT, Utilities::EmptyEnum>)
            {
              const auto named = Utilities::enum_cast<typename ModelT::OutputsT>(name);
              if (named.has_value())
              {
                Connection& output = target.outputs_[static_cast<IdxT>(named.value())];
                if (output.indices.size() != connection.indices.size())
                {
                  status = 1;
                  return;
                }
                auto& [read, inputs] = signal_inputs_[reference];
                read                 = &output;
                inputs.push_back(&connection);
                return;
              }
            }

            const auto variable = Utilities::enumKey<typename ModelT::InternalVariablesT>(name, "variable", target.id());
            status              = variables(target, target.offset(variable), model.size(variable));
          });
      return status;
    }

    /**
     * @brief Device `id`, or bus `id` when no device has that id.
     *
     * @throws std::invalid_argument if neither exists.
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::ComponentT& SystemModel<scalar_type, index_type>::owner(const std::string& id) const
    {
      const auto device = devices_.find(id);
      if (device != devices_.end())
      {
        return *device->second;
      }
      const auto bus = system_buses_.find(id);
      if (bus != system_buses_.end())
      {
        return *bus->second;
      }
      throw std::invalid_argument(std::format("EMT::SystemModel: unknown device or bus {}", id));
    }

    /**
     * @brief Add one `Signal` of constant signals for the inputs that the
     *        case leaves out, and one for the outputs that inputs read.
     *
     * @throws std::invalid_argument if an output that an input reads is
     *         already connected.
     *
     * @post Every input of a device is connected.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addSignals()
    {
      // Adds `size` signals, constant or not, as component `id`
      const auto block = [this](std::string_view id, IdxT size, bool constant)
      {
        DeviceDataT data;
        data.device_class       = Signal<ScalarT, IdxT>::CLASS_NAME;
        data.id                 = id;
        data.params["N"]        = size;
        data.params["constant"] = constant;
        return &add(data);
      };

      // Connects `connection` to the signals of `component` from `first`
      const auto assign = [](Connection& connection, ComponentT* component, IdxT first)
      {
        connection.component = component;
        std::iota(connection.indices.begin(), connection.indices.end(), first);
      };

      IdxT constants = 0;
      for (const Connection* input : unconnected_inputs_)
      {
        constants += input->indices.size();
      }
      if (constants > 0)
      {
        constants_ = block("constant", constants, true);
        IdxT first = 0;
        for (Connection* input : unconnected_inputs_)
        {
          assign(*input, constants_, first);
          first += input->indices.size();
        }
      }

      IdxT signals = 0;
      for (const auto& [reference, read] : signal_inputs_)
      {
        signals += read.first->indices.size();
      }
      if (signals > 0)
      {
        signals_   = block("signal", signals, false);
        IdxT first = 0;
        for (const auto& [reference, read] : signal_inputs_)
        {
          const auto& [output, inputs] = read;
          if (output->component != nullptr)
          {
            throw std::invalid_argument(std::format("{}: output is already connected", reference));
          }

          assign(*output, signals_, first);
          for (Connection* input : inputs)
          {
            assign(*input, signals_, first);
          }
          first += output->indices.size();
        }
      }
    }

    /**
     * @brief Append `component`, then the submodels it has, to `blocks_`.
     *
     * Parents precede the submodels that read their variables. The id of a
     * submodel is `id.symbol`.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addBlocks(ComponentT& component)
    {
      blocks_.push_back(&component);
      if (component.hasHistory())
      {
        histories_.push_back(&component);
      }
      for (const auto& submodel : component.submodels_)
      {
        if (submodel)
        {
          submodel->id_ = std::format("{}.{}", component.id_, submodel->id_);
          addBlocks(*submodel);
        }
      }
    }

    /**
     * @brief Check the system bases, components and connections.
     *
     * A bus and an input are connected, and an output may be. A
     * connection to an external variable of another component requires that
     * component earlier in `blocks_`.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks SystemModel<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks;
      checks.check(std::isfinite(this->freq_system_base_) && this->freq_system_base_ > ZERO<RealT>, "freq_base must be finite and positive");
      checks.check(std::isfinite(this->va_system_base_) && this->va_system_base_ > ZERO<RealT>, "va_base must be finite and positive");

      std::map<const ComponentT*, IdxT> position;
      for (IdxT block = 0; block < blocks_.size(); ++block)
      {
        position.emplace(blocks_[block], block);
      }

      for (IdxT block = 0; block < blocks_.size(); ++block)
      {
        const ComponentT* component        = blocks_[block];
        const auto        component_checks = component->verify();
        for (const auto& error : component_checks.errors())
        {
          checks.fail(std::format("{}: {}", component->id(), error));
        }

        const auto connected = [&](const std::vector<Connection>& connections, std::string_view kind, bool required)
        {
          for (IdxT symbol = 0; symbol < connections.size(); ++symbol)
          {
            const Connection& connection = connections[symbol];
            if (connection.component == nullptr && !required)
            {
              continue;
            }

            const auto found = position.find(connection.component);
            if (found == position.end())
            {
              checks.fail(std::format("{}: {} {} is not connected to this system", component->id(), kind, symbol));
              continue;
            }

            // An external variable of another component resolves through that component first
            const bool forwarded = std::ranges::any_of(connection.indices, [&connection](IdxT local)
                                                       { return local >= connection.component->size_; });
            checks.check(!forwarded || found->second < block,
                         std::format("{}: {} {} is connected to a later component", component->id(), kind, symbol));
          }
        };
        connected(component->buses_, "bus", true);
        connected(component->inputs_, "input", true);
        connected(component->outputs_, "output", false);
      }

      return checks;
    }

    /**
     * @brief Verify the system, compose the system vectors, allocate the
     *        Jacobian and start the monitor.
     *
     * @return 0 on success, 1 if a check fails or an allocation fails.
     *
     * @post Each component views its block of the system vectors and has
     *       resolved its indices.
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

    /// Buses precede devices. Each device initializes its own submodels.
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::initialize()
    {
      if (!has_state_)
      {
        Log::error() << "EMT::SystemModel: missing initial values\n";
        return 1;
      }
      this->updateTime(ZERO<RealT>, ZERO<RealT>);
      if (y_.setToZero() != 0 || yp_.setToZero() != 0)
      {
        return 1;
      }
      waiting_.clear();
      std::vector<InitialState> state(size());
      for (const auto* block : {constants_, signals_})
      {
        if (block != nullptr)
        {
          for (IdxT index : block->variable_indices_)
          {
            state[index].kind = block == constants_ ? InitialState::Kind::constant : InitialState::Kind::signal;
          }
        }
      }
      for (const auto& component : components_)
      {
        if (component.get() == constants_ || component.get() == signals_)
        {
          continue;
        }
        if (component->initialize() != 0 || component->initializeSignals(state) != 0)
        {
          Log::error() << "Failed to initialize " << component->id() << '\n';
          return 1;
        }
      }
      for (const auto* block : {constants_, signals_})
      {
        if (block != nullptr)
        {
          for (IdxT index : block->variable_indices_)
          {
            y_.getData()[index]  = state[index].value.real();
            yp_.getData()[index] = state[index].rate - state[index].omega * state[index].value.imag();
            if (!std::isfinite(yp_.getData()[index]))
            {
              Log::error() << "Nonfinite initial signal derivative at row " << index << '\n';
              return 1;
            }
          }
        }
      }
      y_.setDataUpdated();
      yp_.setDataUpdated();

      // A shared command and the contact positions must agree before any event.
      for (const auto& command : commands_)
      {
        for (IdxT k = 0; k < command.source.indices.size(); ++k)
        {
          if (command.source.component->y_.getData()[command.source.indices[k]] != constants_->y_.getData()[command.input->indices[k]])
          {
            Log::error() << command.model->id() << ": initial contact position disagrees with its command\n";
            return 1;
          }
        }
      }

      // An input may read a variable initialized by a later component.
      for (auto* component : blocks_)
      {
        if (component->checkInitialState(state) != 0)
        {
          return 1;
        }
      }
      return checkInitialResidual(state);
    }

    /// Check constant and sinusoidal injections separately, then the assembled DAE at the initial time.
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::checkInitialResidual(std::span<const InitialState> state)
    {
      for (const auto& [number, bus] : system_buses_)
      {
        for (IdxT phase = 0; phase < bus->size_; ++phase)
        {
          const auto& row = state[bus->residual_indices_[phase]];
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
     * @brief Set model and output tolerances, copy output tolerances to the
     *        signals, then scale input-dependent states in source order.
     *
     * States without an independent scale keep the relative tolerance.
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
      for (ComponentT* component : blocks_)
      {
        if (component->output_tol_.setToConst(static_cast<ScalarT>(rel_tol)) != 0)
        {
          return 1;
        }
        if (component->uses_input_tolerances_)
        {
          continue;
        }
        const int status = component->setAbsoluteTolerance(rel_tol);
        if (status != 0)
        {
          return status;
        }
      }

      // A signal takes the tolerance of the output it follows
      for (const ComponentT* component : blocks_)
      {
        const ScalarT* output_tol = component->output_tol_.getData();
        IdxT           first      = 0;
        for (const Connection& output : component->outputs_)
        {
          if (signals_ != nullptr && output.component == signals_)
          {
            ScalarT* tolerance = signals_->abs_tol_.getData();
            for (IdxT entry = 0; entry < output.indices.size(); ++entry)
            {
              tolerance[output.indices[entry]] = output_tol[first + entry];
            }
          }
          first += output.indices.size();
        }
      }

      // A source is marked false while visiting its inputs and stays false on a cycle.
      std::map<ComponentT*, bool> scaled;
      const auto                  scale = [&](auto& self, ComponentT* component) -> int
      {
        if (!component->uses_input_tolerances_)
        {
          return 0;
        }
        const auto [entry, inserted] = scaled.try_emplace(component, false);
        if (!inserted)
        {
          return 0;
        }
        for (const auto& input : component->inputs_)
        {
          const int status = self(self, input.component);
          if (status != 0)
          {
            return status;
          }
          if (input.component->uses_input_tolerances_ && !scaled.at(input.component))
          {
            Log::warning() << component->id() << ": cyclic tolerance dependency, keeping relative tolerance\n";
            return 0;
          }
        }
        entry->second = true;
        return component->setAbsoluteTolerance(rel_tol);
      };
      for (ComponentT* component : blocks_)
      {
        const int status = scale(scale, component);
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
      for (ComponentT* component : blocks_)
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
      monitored_.evaluateOutputs();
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
    typename SystemModel<scalar_type, index_type>::ComponentT&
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
     * @brief Size the system vectors, bind each component to its block, then
     *        resolve the external variables.
     *
     * @return 0 on success, 1 if a vector cannot be sized or bound.
     *
     * @pre `verify` has passed, so each component follows the components
     *      whose external variables it is connected to.
     * @post The system values and derivatives are zero, and every component
     *       has resolved its indices.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::compose()
    {
      IdxT size = 0;
      for (const ComponentT* component : blocks_)
      {
        size += component->size_;
      }

      if (y_.resize(size) != 0
          || yp_.resize(size) != 0
          || f_.resize(size) != 0
          || abs_tol_.resize(size) != 0
          || y_.setToZero() != 0
          || yp_.setToZero() != 0)
      {
        return 1;
      }
      tag_.assign(size, false);

      IdxT offset = 0;
      for (ComponentT* component : blocks_)
      {
        if (component->bind(y_, yp_, f_, abs_tol_, offset) != 0)
        {
          return 1;
        }
        component->setSystemBase(this->freq_system_base_, this->va_system_base_);
        component->clock_  = this->clock_;
        offset            += component->size_;
      }

      // An external variable of a parent resolves through the parent, which comes first
      for (ComponentT* component : blocks_)
      {
        component->setIndices();
      }
      return 0;
    }
  } // namespace EMT
} // namespace GridKit
