/**
 * @file SystemModelImpl.hpp
 * @brief Definition of the optimal power flow system model.
 */

#pragma once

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
#include <GridKit/Model/OptimalPowerFlow/Controller/REECB/Reecb.hpp>
#include <GridKit/Model/OptimalPowerFlow/Controller/REPCA/Repca.hpp>
#include <GridKit/Model/OptimalPowerFlow/Converter/REGCA/Regca.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/ESDC1A/Esdc1a.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/IEEET1/Ieeet1.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/SEXS-PTI/SexsPti.hpp>
#include <GridKit/Model/OptimalPowerFlow/Generator/Generator.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/GASTPTI/GastPti.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/HYGOV/Hygov.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/Load.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENSAL/Gensal.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GenClassical/GenClassical.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /**
     * @throw std::invalid_argument for a duplicate bus, an invalid parameter,
     * or a port without a bus of this system
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel(const SystemModelData<RealT, IdxT>& data)
    {
      this->setSystemBase(data.va_base);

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

      for (const auto& genclassical : data.genclassical)
      {
        GenClassicalT* const machine = addDevice<GenClassicalT>(genclassical);
        addSignals(*machine, genclassical);
        genclassical_.emplace(genclassical.id, machine);
      }

      for (const auto& genrou : data.genrou)
      {
        GenrouT* const machine = addDevice<GenrouT>(genrou);
        addSignals(*machine, genrou);
        genrou_.emplace(genrou.id, machine);
      }

      for (const auto& gensal : data.gensal)
      {
        GensalT* const machine = addDevice<GensalT>(gensal);
        addSignals(*machine, gensal);
        gensal_.emplace(gensal.id, machine);
      }

      for (const auto& regca : data.regca)
      {
        RegcaT* const converter = addDevice<RegcaT>(regca);
        addSignals(*converter, regca);
        regca_.emplace(regca.id, converter);
      }

      // An electrical control reads its converter, and a plant control reads both
      for (const auto& reecb : data.reecb)
      {
        ReecbT* const control = addDevice<ReecbT>(reecb);
        addSignals(*control, reecb);
        reecb_.emplace(reecb.id, control);
      }

      for (const auto& repca : data.repca)
      {
        repca_.emplace(repca.id, addDevice<RepcaT>(repca));
      }

      for (const auto& exciter : data.esdc1a)
      {
        esdc1a_.emplace(exciter.id, addDevice<Esdc1aT>(exciter));
      }

      for (const auto& exciter : data.ieeet1)
      {
        ieeet1_.emplace(exciter.id, addDevice<Ieeet1T>(exciter));
      }

      for (const auto& exciter : data.sexspti)
      {
        sexspti_.emplace(exciter.id, addDevice<SexsPtiT>(exciter));
      }

      for (const auto& governor : data.gastpti)
      {
        gastpti_.emplace(governor.id, addDevice<GastPtiT>(governor));
      }

      for (const auto& governor : data.hygov)
      {
        hygov_.emplace(governor.id, addDevice<HygovT>(governor));
      }

      for (const auto& governor : data.tgov1)
      {
        tgov1_.emplace(governor.id, addDevice<Tgov1T>(governor));
      }

      for (const auto& load : data.load)
      {
        addDevice<Load<ScalarT, IdxT>>(load);
      }
    }

    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel(std::vector<std::unique_ptr<ComponentT>> components)
      : components_(std::move(components))
    {
      for (const auto& component : components_)
      {
        if (!component)
        {
          throw std::invalid_argument("OptimalPowerFlow::SystemModel: null component");
        }
      }
    }

    /// Every problem with the data
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks SystemModel<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks;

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

        const auto& ports = component->ports();
        for (IdxT port = 0; port < ports.size(); ++port)
        {
          checks.check(components.contains(ports[port].component),
                       std::format("{}: port {} must connect to a component in this system", component->id(), port));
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

    /// @throw std::out_of_range for an unknown generator
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::GeneratorT*
    SystemModel<scalar_type, index_type>::getGenerator(const std::string& id)
    {
      return generators_.at(id);
    }

    /// @throw std::out_of_range for an unknown machine
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::GenrouT*
    SystemModel<scalar_type, index_type>::getGenrou(const std::string& id)
    {
      return genrou_.at(id);
    }

    /// @throw std::out_of_range for an unknown machine
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::GenClassicalT*
    SystemModel<scalar_type, index_type>::getGenClassical(const std::string& id)
    {
      return genclassical_.at(id);
    }

    /// @throw std::out_of_range for an unknown machine
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::GensalT*
    SystemModel<scalar_type, index_type>::getGensal(const std::string& id)
    {
      return gensal_.at(id);
    }

    /// @throw std::out_of_range for an unknown converter
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::RegcaT*
    SystemModel<scalar_type, index_type>::getRegca(const std::string& id)
    {
      return regca_.at(id);
    }

    /// @throw std::out_of_range for an unknown exciter
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::SexsPtiT*
    SystemModel<scalar_type, index_type>::getSexsPti(const std::string& id)
    {
      return sexspti_.at(id);
    }

    /// @throw std::out_of_range for an unknown exciter
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::Ieeet1T*
    SystemModel<scalar_type, index_type>::getIeeet1(const std::string& id)
    {
      return ieeet1_.at(id);
    }

    /// @throw std::out_of_range for an unknown governor
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::Tgov1T*
    SystemModel<scalar_type, index_type>::getTgov1(const std::string& id)
    {
      return tgov1_.at(id);
    }

    /// @throw std::out_of_range for an unknown exciter
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::Esdc1aT*
    SystemModel<scalar_type, index_type>::getEsdc1a(const std::string& id)
    {
      return esdc1a_.at(id);
    }

    /// @throw std::out_of_range for an unknown governor
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::GastPtiT*
    SystemModel<scalar_type, index_type>::getGastPti(const std::string& id)
    {
      return gastpti_.at(id);
    }

    /// @throw std::out_of_range for an unknown governor
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::HygovT*
    SystemModel<scalar_type, index_type>::getHygov(const std::string& id)
    {
      return hygov_.at(id);
    }

    /// @throw std::out_of_range for an unknown electrical control
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::ReecbT*
    SystemModel<scalar_type, index_type>::getReecb(const std::string& id)
    {
      return reecb_.at(id);
    }

    /// @throw std::out_of_range for an unknown plant control
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::RepcaT*
    SystemModel<scalar_type, index_type>::getRepca(const std::string& id)
    {
      return repca_.at(id);
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addBus(const BusData<RealT, IdxT>& data)
    {
      auto bus = std::make_unique<BusT>(data);
      if (!buses_.emplace(data.number, bus.get()).second)
      {
        throw std::invalid_argument(std::format("OptimalPowerFlow::SystemModel: duplicate bus {}", data.number));
      }
      components_.push_back(std::move(bus));
    }

    /// Device from `data`, connected at each port to the bus it names, then at
    /// each signal port to the variable that gives the signal
    template <typename scalar_type, typename index_type>
    template <typename ModelT, typename DataT>
    ModelT* SystemModel<scalar_type, index_type>::addDevice(const DataT& data)
    {
      using Ports   = typename DataT::Ports;
      using Signals = typename DataT::Signals;

      constexpr auto num_buses = Utilities::enum_size<Ports>();
      constexpr auto num_read  = ModelT::NUM_PORT_VARIABLES.size() - num_buses;
      static_assert(num_read <= Utilities::enum_size<Signals>());

      auto device = std::make_unique<ModelT>(data);
      device->setSystemBase(this->va_system_base_);
      for (const Ports port : Utilities::enum_values<Ports>())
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

      // A device reads the first signals of its enumeration and gives the rest
      if constexpr (num_read > 0)
      {
        for (size_t index = 0; index < num_read; ++index)
        {
          const auto signal = static_cast<Signals>(index);
          const auto id     = data.signals.find(signal);
          if (id == data.signals.end())
          {
            throw std::invalid_argument(std::format("{}: port '{}' has no signal", data.id, Utilities::enum_name(signal)));
          }

          const auto given = signals_.find(id->second);
          if (given == signals_.end())
          {
            throw std::invalid_argument(
                std::format("{}: port '{}' names unknown signal {}", data.id, Utilities::enum_name(signal), id->second));
          }

          const IdxT port = static_cast<IdxT>(num_buses + index);
          if (device->connect(port, *given->second.component, given->second.offset) != 0)
          {
            throw std::invalid_argument(
                std::format("{}: port '{}' does not fit signal {}", data.id, Utilities::enum_name(signal), id->second));
          }
        }
      }

      ModelT* const added = device.get();
      components_.push_back(std::move(device));
      return added;
    }

    /// @throw std::invalid_argument for a signal that another device gives
    template <typename scalar_type, typename index_type>
    template <typename ModelT, typename DataT>
    void SystemModel<scalar_type, index_type>::addSignals(ModelT& device, const DataT& data)
    {
      constexpr auto num_given = ModelT::SIGNAL_VARIABLES.size();
      constexpr auto num_read  = ModelT::NUM_PORT_VARIABLES.size() - Utilities::enum_size<typename DataT::Ports>();
      static_assert(num_read + num_given == Utilities::enum_size<typename DataT::Signals>());

      for (const auto& [signal, id] : data.signals)
      {
        const auto index = static_cast<size_t>(signal);
        if (index < num_read)
        {
          continue;
        }

        const Block offset{static_cast<IdxT>(ModelT::SIGNAL_VARIABLES[index - num_read]), 0};
        if (!signals_.emplace(id, Signal{&device, offset}).second)
        {
          throw std::invalid_argument(
              std::format("{}: port '{}' names signal {} of another device", data.id, Utilities::enum_name(signal), id));
        }
      }
    }

    /// Size the system vectors and bind each component to its blocks
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::compose()
    {
      Block size;
      for (const auto& component : components_)
      {
        size += component->size_;
      }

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

      Block offset;
      for (const auto& component : components_)
      {
        if (bind(*component, offset) != 0)
        {
          return 1;
        }
        offset += component->size_;
      }

      // Port indices need the offsets of every component
      for (const auto& component : components_)
      {
        component->setIndices();
      }
      return 0;
    }

    /// View the internal blocks of the system vectors from `offset`
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::bind(ComponentT& component, const Block& offset)
    {
      component.offset_ = offset;
      const Block& size = component.size_;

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
      component.bound_ = true;
      return 0;
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
