/**
 * @file SystemModelImpl.hpp
 * @brief Definition of the optimal power flow system model.
 */

#pragma once

#include <cmath>
#include <format>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_set>
#include <utility>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Model/OptimalPowerFlow/Branch/Branch.hpp>
#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Generator/Generator.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/Load.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GENROU/Genrou.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /**
     * @throw std::invalid_argument for a duplicate bus, an invalid parameter,
     * a port without a bus of this system, a signal with more than one source,
     * or a connected signal input whose signal has no source
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel(const SystemModelData<RealT, IdxT>& data)
    {
      for (const auto& bus : data.bus)
      {
        addBus(bus);
      }

      for (const auto& branch : data.branch)
      {
        addDevice<Branch<ScalarT, IdxT>>(branch);
      }

      for (const auto& generator : data.generator)
      {
        generators_.emplace(generator.id, addDevice<GeneratorT>(generator));
      }

      for (const auto& load : data.load)
      {
        loads_.emplace(load.id, addDevice<LoadT>(load));
      }

      for (const auto& machine : data.genrou)
      {
        genrous_.emplace(machine.id, addDevice<GenrouT>(machine));
      }

      // The source of each signal is known once every device is added
      for (const auto& machine : data.genrou)
      {
        connectSignals(*genrous_.at(machine.id), machine);
      }
      setSystemBase(data.va_base);
    }

    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel(std::vector<std::unique_ptr<ComponentT>> components)
    {
      for (auto& component : components)
      {
        if (!component)
        {
          throw std::invalid_argument("OptimalPowerFlow::SystemModel: null component");
        }
        ComponentT* const added = addComponent(std::move(component));
        if (auto* bus = dynamic_cast<BusT*>(added))
        {
          buses_.emplace(bus->number(), bus);
        }
        else if (auto* generator = dynamic_cast<GeneratorT*>(added))
        {
          generators_.emplace(generator->id(), generator);
        }
        else if (auto* load = dynamic_cast<LoadT*>(added))
        {
          loads_.emplace(load->id(), load);
        }
        else if (auto* machine = dynamic_cast<GenrouT*>(added))
        {
          genrous_.emplace(machine->id(), machine);
        }
      }
      setSystemBase(this->va_system_base_);
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setSystemBase(RealT va_system_base)
    {
      ComponentT::setSystemBase(va_system_base);
      for (const auto& component : components_)
      {
        component->setSystemBase(va_system_base);
      }
    }

    /// Every problem with the data
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks SystemModel<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks;
      checks.check(std::isfinite(this->va_system_base_) && this->va_system_base_ > ZERO<RealT>,
                   "va_base must be finite and positive");
      checks.check(generators_.empty() || genrous_.empty(), "Cannot combine generation cost and machine current objectives");

      std::unordered_set<const ComponentT*> components;
      for (const auto& component : components_)
      {
        components.insert(component.get());
      }

      for (const auto& [number, bus] : buses_)
      {
        checks.check(number != INVALID_INDEX<IdxT>,
                     std::format("{}: invalid bus number", bus->id()));
      }

      std::set<std::string> ids;
      for (const auto& component : components_)
      {
        checks.check(ids.insert(component->id()).second, std::format("{}: duplicate id", component->id()));

        const auto component_checks = component->verify();
        for (const auto& error : component_checks.errors())
        {
          checks.fail(std::format("{}: {}", component->id(), error));
        }

        for (const BusT* bus : component->bus_ports_)
        {
          checks.check(components.contains(bus),
                       std::format("{}: each bus port must connect to a bus of this system", component->id()));
        }

        // A system input has no variable index
        for (const auto& signal : component->signal_inputs_)
        {
          checks.check(signal && signal->variableIndex() < this->size_.variables,
                       std::format("{}: each signal input must connect to a variable of this system", component->id()));
        }
      }

      return checks;
    }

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

      if (compose() != 0 || tagInequality() != 0)
      {
        return 1;
      }

      // Evaluating the derivative structure requires a nonzero terminal voltage.
      for (const auto& [number, bus] : buses_)
      {
        bus->setFlatStart();
      }
      return allocateDerivatives();
    }

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::tagInequality()
    {
      for (auto& component : components_)
      {
        const int status = component->tagInequality();
        if (status != 0)
        {
          return status;
        }

        const auto& tag = component->tag();
        for (IdxT i = 0; i < tag.size(); ++i)
        {
          tag_[component->offset_.constraints + i] = tag[i];
        }
      }

      return 0;
    }

    /// Equalities at zero and inequalities unbounded until the components set their limits
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::initialize()
    {
      if (x_.setToZero() != 0
          || x_lower_.setToConst(-UNBOUNDED<RealT>) != 0
          || x_upper_.setToConst(UNBOUNDED<RealT>) != 0
          || g_lower_.setToZero() != 0
          || g_upper_.setToZero() != 0
          || lambda_.setToZero() != 0
          || z_lower_.setToZero() != 0
          || z_upper_.setToZero() != 0)
      {
        return 1;
      }

      RealT* g_lower = g_lower_.getData();
      RealT* g_upper = g_upper_.getData();
      for (IdxT i = 0; i < g_.getSize(); ++i)
      {
        if (tag_[i])
        {
          g_lower[i] = -UNBOUNDED<RealT>;
          g_upper[i] = UNBOUNDED<RealT>;
        }
      }

      for (auto& component : components_)
      {
        const int status = component->initialize();
        if (status != 0)
        {
          return status;
        }
      }

      // For DependencyTracking::Variable, set variable numbers
      if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
      {
        ScalarT* x = x_.getData();
        for (IdxT j = 0; j < x_.getSize(); ++j)
        {
          x[j].setVariableNumber(j);
        }
      }

      x_.setDataUpdated();

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateObjective()
    {
      f_ = ZERO<RealT>;
      for (auto& component : components_)
      {
        const int status = component->evaluateObjective();
        if (status != 0)
        {
          return status;
        }
        f_ += component->f();
      }

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateConstraints()
    {
      g_.setToZero();
      for (auto& component : components_)
      {
        const int status = component->evaluateConstraints();
        if (status != 0)
        {
          return status;
        }
      }
      g_.setDataUpdated();

      return 0;
    }

    /// @throw std::out_of_range for an unknown bus
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::BusT* SystemModel<scalar_type, index_type>::getBus(IdxT number)
    {
      return buses_.at(number);
    }

    /// @throw std::out_of_range for an unknown generator
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::GeneratorT*
    SystemModel<scalar_type, index_type>::getGenerator(const std::string& id)
    {
      return generators_.at(id);
    }

    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::LoadT*
    SystemModel<scalar_type, index_type>::getLoad(const std::string& id)
    {
      return loads_.at(id);
    }

    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::GenrouT*
    SystemModel<scalar_type, index_type>::getGenrou(const std::string& id)
    {
      return genrous_.at(id);
    }

    /// Add `component`, whose blocks follow those of the components before it
    template <typename scalar_type, typename index_type>
    template <typename ModelT>
    ModelT* SystemModel<scalar_type, index_type>::addComponent(std::unique_ptr<ModelT> component)
    {
      component->offset_  = this->size_;
      this->size_        += component->size_;

      ModelT* const added = component.get();
      components_.push_back(std::move(component));
      return added;
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addBus(const BusData<RealT, IdxT>& data)
    {
      if (!buses_.emplace(data.number, addComponent(std::make_unique<BusT>(data))).second)
      {
        throw std::invalid_argument(std::format("OptimalPowerFlow::SystemModel: duplicate bus {}", data.number));
      }
    }

    /// Device from `data`, connected to its buses, and the source of its signal outputs
    template <typename scalar_type, typename index_type>
    template <typename ModelT, typename DataT>
    ModelT* SystemModel<scalar_type, index_type>::addDevice(const DataT& data)
    {
      using Buses         = typename DataT::Buses;
      using SignalOutputs = typename DataT::SignalOutputs;

      ModelT* const device = addComponent(std::make_unique<ModelT>(data));
      for (const Buses port : Utilities::enum_values<Buses>())
      {
        const auto number = data.buses.find(port);
        if (number == data.buses.end())
        {
          throw std::invalid_argument(std::format("{}: port '{}' has no bus", data.id, Utilities::enum_name(port)));
        }

        const auto bus = buses_.find(number->second);
        if (bus == buses_.end())
        {
          throw std::invalid_argument(
              std::format("{}: port '{}' names unknown bus {}", data.id, Utilities::enum_name(port), number->second));
        }
        device->connect(static_cast<IdxT>(port), *bus->second);
      }

      if constexpr (Utilities::enum_size<SignalOutputs>() > 0)
      {
        for (const auto& [output, number] : data.signal_outputs)
        {
          signals_.add(number, device->signal(output));
        }
      }

      return device;
    }

    /// Connect each signal input of `device` to its source, or to a variable of its own when it is open
    template <typename scalar_type, typename index_type>
    template <typename ModelT, typename DataT>
    void SystemModel<scalar_type, index_type>::connectSignals(ModelT& device, const DataT& data)
    {
      using SignalInputs = typename DataT::SignalInputs;

      for (const SignalInputs input : Utilities::enum_values<SignalInputs>())
      {
        const auto number = data.signal_inputs.find(input);
        if (number == data.signal_inputs.end())
        {
          device.connect(static_cast<IdxT>(input), SignalT::variable(this->size_.variables++));
        }
        else
        {
          device.connect(static_cast<IdxT>(input), signals_.get(number->second));
        }
      }
    }

    /// Size the system vectors and bind each component to its blocks
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::compose()
    {
      const Block& size = this->size_;
      if (x_.resize(size.variables) != 0
          || x_lower_.resize(size.variables) != 0
          || x_upper_.resize(size.variables) != 0
          || gradient_.resize(size.variables) != 0
          || z_lower_.resize(size.variables) != 0
          || z_upper_.resize(size.variables) != 0
          || g_.resize(size.constraints) != 0
          || g_lower_.resize(size.constraints) != 0
          || g_upper_.resize(size.constraints) != 0
          || lambda_.resize(size.constraints) != 0)
      {
        return 1;
      }
      tag_.assign(size.constraints, false);

      for (const auto& component : components_)
      {
        if (bind(*component) != 0)
        {
          return 1;
        }
        component->setIndices();
      }
      return 0;
    }

    /// View the internal blocks of the system vectors
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::bind(ComponentT& component)
    {
      const Block& offset = component.offset_;
      const Block& size   = component.size_;

      const auto view = [](auto& local, auto& global, IdxT start, IdxT count)
      { return local.setData(global.getData() + start, count) != 0; };

      if (view(component.x_, x_, offset.variables, size.variables)
          || view(component.x_lower_, x_lower_, offset.variables, size.variables)
          || view(component.x_upper_, x_upper_, offset.variables, size.variables)
          || view(component.gradient_, gradient_, offset.variables, size.variables)
          || view(component.g_, g_, offset.constraints, size.constraints)
          || view(component.g_lower_, g_lower_, offset.constraints, size.constraints)
          || view(component.g_upper_, g_upper_, offset.constraints, size.constraints)
          || view(component.lambda_, lambda_, offset.constraints, size.constraints))
      {
        return 1;
      }
      component.system_ = this;
      return 0;
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
