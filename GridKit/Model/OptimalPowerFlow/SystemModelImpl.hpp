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

      const auto visit_devices = [&data](auto visit)
      {
        visit(std::type_identity<Branch<ScalarT, IdxT>>{}, data.branch);
        visit(std::type_identity<Generator<ScalarT, IdxT>>{}, data.generator);
        visit(std::type_identity<Load<ScalarT, IdxT>>{}, data.load);
        visit(std::type_identity<PhasorSteadyState::Genrou<ScalarT, IdxT>>{},
              data.genrou);
      };

      const auto add_outputs = [this](auto, const auto& devices)
      {
        for (const auto& device : devices)
        {
          this->addSignalOutputs(device);
        }
      };
      const auto add_devices =
          [this]<typename model_type>(std::type_identity<model_type>, const auto& devices)
      {
        for (const auto& device : devices)
        {
          this->addDevice<model_type>(device);
        }
      };

      // Declare every signal before connecting devices, regardless of their order.
      visit_devices(add_outputs);
      visit_devices(add_devices);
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
        else
        {
          devices_.emplace(added->id(), added);
        }
      }
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setSystemBase(RealT va_system_base)
    {
      this->va_system_base_ = va_system_base;
      for (const auto& component : components_)
      {
        component->va_system_base_ = va_system_base;
      }
    }

    /// Every problem with the data
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks SystemModel<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks;
      checks.check(std::isfinite(this->va_system_base_)
                       && this->va_system_base_ > ZERO<RealT>,
                   "va_base must be finite and positive");

      bool                                  has_cost    = false;
      bool                                  has_current = false;
      std::unordered_set<const ComponentT*> components;
      for (const auto& component : components_)
      {
        components.insert(component.get());
        has_cost =
            has_cost || dynamic_cast<const Generator<ScalarT, IdxT>*>(component.get());
        has_current = has_current
                      || dynamic_cast<const PhasorSteadyState::Genrou<ScalarT, IdxT>*>(
                          component.get());
      }
      checks.check(!has_cost || !has_current,
                   "Cannot combine generation cost and machine current objectives");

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

        const auto& ports = component->ports();
        for (IdxT port = 0; port < ports.size(); ++port)
        {
          checks.check(components.contains(ports[port].component),
                       std::format("{}: port {} must connect to a component in this system", component->id(), port));
        }

        for (const auto* inlet : component->signal_inputs_)
        {
          checks.check(inlet != nullptr,
                       std::format("{}: missing signal inlet", component->id()));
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

    /// Take ownership of the component and return it for port connections.
    template <typename scalar_type, typename index_type>
    template <typename model_type>
    model_type* SystemModel<scalar_type, index_type>::addComponent(
        std::unique_ptr<model_type> component)
    {
      model_type* const added = component.get();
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

    /// Each named signal has exactly one source.
    template <typename scalar_type, typename index_type>
    template <typename data_type>
    void SystemModel<scalar_type, index_type>::addSignalOutputs(const data_type& data)
    {
      for (const auto& [output, number] : data.signal_outputs)
      {
        if (signal_connectors_.find(number))
        {
          throw std::invalid_argument(
              std::format("{}: signal {} has more than one source", data.id, number));
        }
        signal_connectors_.add(
            {.name      = std::format("{}.{}", data.id, Utilities::enum_name(output)),
             .signal_id = number});
      }
    }

    /// Device from `data`, connected to its buses and named signals
    template <typename scalar_type, typename index_type>
    template <typename model_type, typename data_type>
    void SystemModel<scalar_type, index_type>::addDevice(const data_type& data)
    {
      using PortsT = typename data_type::Ports;
      static_assert(model_type::NUM_PORT_VARIABLES.size()
                    == Utilities::enum_size<PortsT>());

      model_type* const device = addComponent(std::make_unique<model_type>(data));
      devices_.emplace(data.id, device);
      for (const PortsT port : Utilities::enum_values<PortsT>())
      {
        const auto number = data.ports.find(port);
        if (number == data.ports.end())
        {
          throw std::invalid_argument(std::format("{}: port '{}' has no bus", data.id, Utilities::enum_name(port)));
        }

        const auto bus = buses_.find(number->second);
        if (bus == buses_.end())
        {
          throw std::invalid_argument(
              std::format("{}: port '{}' names unknown bus {}", data.id, Utilities::enum_name(port), number->second));
        }

        if (device->connect(static_cast<IdxT>(port), *bus->second) != 0)
        {
          throw std::invalid_argument(
              std::format("{}: port '{}' does not fit bus {}", data.id, Utilities::enum_name(port), number->second));
        }
      }

      if constexpr (Utilities::enum_size<typename data_type::SignalInputs>() > 0
                    || Utilities::enum_size<typename data_type::SignalOutputs>() > 0)
      {
        auto& ports = device->getPorts();
        for (const auto& [input, number] : data.signal_inputs)
        {
          if (!signal_connectors_.find(number))
          {
            throw std::invalid_argument(
                std::format("{}: input '{}' names signal {} without a source",
                            data.id,
                            Utilities::enum_name(input),
                            number));
          }
        }
        ports.connect(data, signal_connectors_);
      }
    }

    /// Size the system vectors and bind each component to its blocks
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::compose()
    {
      Block size;
      IdxT  open_inputs = 0;
      for (const auto& component : components_)
      {
        component->offset_  = size;
        size               += component->size_;
        for (const auto* inlet : component->signal_inputs_)
        {
          if (!inlet->connected())
          {
            ++open_inputs;
          }
        }
      }
      IdxT next_open  = size.variables;
      size.variables += open_inputs;
      this->size_     = size;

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
        if (component->allocate() != 0)
        {
          return 1;
        }
      }

      // All producers must be linked before a consumer can read its columns.
      for (const auto& component : components_)
      {
        if (component->setSignalIndices(next_open) != 0)
        {
          return 1;
        }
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
