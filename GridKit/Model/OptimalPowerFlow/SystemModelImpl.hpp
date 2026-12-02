/**
 * @file SystemModelImpl.hpp
 * @brief Definition of the optimal power flow system model.
 */

#pragma once

#include <concepts>
#include <format>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <unordered_set>
#include <utility>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/Branch/Branch.hpp>
#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Controller/REECB/Reecb.hpp>
#include <GridKit/Model/OptimalPowerFlow/Controller/REPCA/Repca.hpp>
#include <GridKit/Model/OptimalPowerFlow/Converter/REGCA/Regca.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/ESDC1A/Esdc1a.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/IEEET1/Ieeet1.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/SEXS-PTI/SexsPti.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/GASTPTI/GastPti.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/HYGOV/Hygov.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/LoadZIP/LoadZIP.hpp>
#include <GridKit/Model/OptimalPowerFlow/NoLoadAngles.hpp>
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
     * a port without a bus or signal of this system, or a class with no
     * steady-state model
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel(const PhasorDynamics::SystemModelData<RealT, IdxT>& data)
    {
      using BusInitialValue = PhasorDynamics::BusInitialValues;

      if (!data.constant_source.empty() || !data.function_source.empty() || !data.subsystems.empty())
      {
        throw std::invalid_argument("OptimalPowerFlow::SystemModel: signal sources and subsystems have no steady-state model");
      }

      this->setSystemBase(data.va_base);

      /// Bus voltage of the state by bus number
      std::map<IdxT, std::pair<RealT, RealT>> state_voltage;
      for (const auto& bus : data.bus)
      {
        addBus(bus);

        const Model::InitialValueReader initial_values(bus, "Bus");
        state_voltage.emplace(bus.bus_id,
                              std::pair{initial_values.readReal(BusInitialValue::Vr).value_or(ONE<RealT>),
                                        initial_values.readReal(BusInitialValue::Vi).value_or(ZERO<RealT>)});
      }

      // The first bus is the angle reference
      if (!data.bus.empty())
      {
        buses_.at(data.bus.front().bus_id)->setReference();
      }

      // Each bus starts at magnitude one and its angle at no load, zero without a phase shift
      const std::vector<RealT> angles = noLoadAngles(data);
      for (size_t k = 0; k < data.bus.size(); ++k)
      {
        buses_.at(data.bus[k].bus_id)->setStartAngle(angles[k]);
      }

      for (const auto& branch : data.branch)
      {
        addDevice<Branch<ScalarT, IdxT>>(branch);
      }

      for (const auto& genclassical : data.genclassical)
      {
        GenClassicalT* const machine = addDevice<GenClassicalT>(genclassical);
        addSignals(*machine, genclassical);
        genclassical_.emplace(genclassical.disambiguation_string, machine);
      }

      for (const auto& genrou : data.genrou)
      {
        GenrouT* const machine = addDevice<GenrouT>(genrou);
        addSignals(*machine, genrou);
        genrou_.emplace(genrou.disambiguation_string, machine);
      }

      for (const auto& gensal : data.gensal)
      {
        GensalT* const machine = addDevice<GensalT>(gensal);
        addSignals(*machine, gensal);
        gensal_.emplace(gensal.disambiguation_string, machine);
      }

      for (const auto& regca : data.regca)
      {
        RegcaT* const converter = addDevice<RegcaT>(regca);
        addSignals(*converter, regca);
        regca_.emplace(regca.disambiguation_string, converter);
      }

      // An electrical control reads its converter, and a plant control reads both
      for (const auto& reecb : data.reecb)
      {
        ReecbT* const control = addDevice<ReecbT>(reecb);
        addSignals(*control, reecb);
        reecb_.emplace(reecb.disambiguation_string, control);
      }

      for (const auto& repca : data.repca)
      {
        repca_.emplace(repca.disambiguation_string, addDevice<RepcaT>(repca));
      }

      for (const auto& exciter : data.esdc1a)
      {
        esdc1a_.emplace(exciter.disambiguation_string, addDevice<Esdc1aT>(exciter));
      }

      for (const auto& exciter : data.exciter)
      {
        ieeet1_.emplace(exciter.disambiguation_string, addDevice<Ieeet1T>(exciter));
      }

      for (const auto& exciter : data.sexspti)
      {
        sexspti_.emplace(exciter.disambiguation_string, addDevice<SexsPtiT>(exciter));
      }

      for (const auto& governor : data.gastpti)
      {
        gastpti_.emplace(governor.disambiguation_string, addDevice<GastPtiT>(governor));
      }

      for (const auto& governor : data.hygov)
      {
        hygov_.emplace(governor.disambiguation_string, addDevice<HygovT>(governor));
      }

      for (const auto& governor : data.gov)
      {
        tgov1_.emplace(governor.disambiguation_string, addDevice<Tgov1T>(governor));
      }

      for (const auto& loadz : data.loadz)
      {
        loadz_.emplace(loadz.disambiguation_string, addDevice<LoadZT>(loadz));
      }

      // The demand of a ZIP load is the power of its state current at the state voltage of its bus
      for (const auto& loadzip : data.loadzip)
      {
        LoadZIPT* const load    = addDevice<LoadZIPT>(loadzip);
        const auto&     voltage = state_voltage.at(loadzip.buses.at(PhasorDynamics::LoadZIPBuses::bus));
        load->setStateVoltage(voltage.first, voltage.second);
        loadzip_.emplace(loadzip.disambiguation_string, load);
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

    /// @throw std::out_of_range for an unknown load
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::LoadZT*
    SystemModel<scalar_type, index_type>::getLoadZ(const std::string& id)
    {
      return loadz_.at(id);
    }

    /// @throw std::out_of_range for an unknown load
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::LoadZIPT*
    SystemModel<scalar_type, index_type>::getLoadZIP(const std::string& id)
    {
      return loadzip_.at(id);
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setVoltageLimits(RealT Vmin, RealT Vmax)
    {
      for (const auto& [number, bus] : buses_)
      {
        bus->setVoltageLimits(Vmin, Vmax);
      }
    }

    /// @throw std::invalid_argument for a duplicate bus or a bus class with no steady-state model
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::BusT*
    SystemModel<scalar_type, index_type>::addBus(const PhasorDynamics::BusData<RealT, IdxT>& data)
    {
      using BusType = typename PhasorDynamics::BusData<RealT, IdxT>::BusType;

      if (data.bus_type != BusType::DEFAULT)
      {
        throw std::invalid_argument(
            std::format("OptimalPowerFlow::SystemModel: the class of bus {} has no steady-state model", data.bus_id));
      }

      auto bus = std::make_unique<BusT>(data);
      if (!buses_.emplace(data.bus_id, bus.get()).second)
      {
        throw std::invalid_argument(std::format("OptimalPowerFlow::SystemModel: duplicate bus {}", data.bus_id));
      }

      BusT* const added = bus.get();
      components_.push_back(std::move(bus));
      return added;
    }

    template <typename scalar_type, typename index_type>
    template <typename DataT, typename KeyT>
    const index_type* SystemModel<scalar_type, index_type>::find(const DataT& data, KeyT key)
    {
      const auto entry = [key](const auto& map) -> const IdxT*
      {
        const auto found = map.find(key);
        if (found == map.end())
        {
          return nullptr;
        }
        return &found->second;
      };

      if constexpr (std::same_as<KeyT, typename DataT::Buses>)
      {
        return entry(data.buses);
      }
      else if constexpr (std::same_as<KeyT, typename DataT::SignalInputs>)
      {
        return entry(data.signal_inputs);
      }
      else
      {
        return entry(data.signal_outputs);
      }
    }

    /// @throw std::invalid_argument for a port without a bus or signal of this system
    template <typename scalar_type, typename index_type>
    template <typename ModelT, typename DataT, typename KeyT>
    void SystemModel<scalar_type, index_type>::connect(ModelT& device, const DataT& data, IdxT port, KeyT key)
    {
      const std::string& id   = data.disambiguation_string;
      const auto         name = Utilities::enum_name(key);

      const IdxT* const number = find(data, key);
      if (number == nullptr)
      {
        throw std::invalid_argument(std::format("{}: port '{}' is not connected", id, name));
      }

      if constexpr (std::same_as<KeyT, typename DataT::Buses>)
      {
        const auto bus = buses_.find(*number);
        if (bus == buses_.end())
        {
          throw std::invalid_argument(std::format("{}: port '{}' names unknown bus {}", id, name, *number));
        }

        if (device.connect(port, *bus->second) != 0)
        {
          throw std::invalid_argument(std::format("{}: port '{}' does not fit bus {}", id, name, *number));
        }
      }
      else
      {
        const auto given = signals_.find(*number);
        if (given == signals_.end())
        {
          throw std::invalid_argument(std::format("{}: port '{}' names unknown signal {}", id, name, *number));
        }

        if (device.connect(port, *given->second.component, given->second.offset) != 0)
        {
          throw std::invalid_argument(std::format("{}: port '{}' does not fit signal {}", id, name, *number));
        }
      }
    }

    /// Construct a device on the system base and connect each port of `ModelT::PORTS`
    template <typename scalar_type, typename index_type>
    template <typename ModelT, typename DataT>
    ModelT* SystemModel<scalar_type, index_type>::addDevice(const DataT& data)
    {
      auto device = std::make_unique<ModelT>(data);
      device->setSystemBase(this->va_system_base_);

      IdxT port = 0;
      std::apply([&](const auto... key)
                 { (connect(*device, data, port++, key), ...); },
                 ModelT::PORTS);

      ModelT* const added = device.get();
      components_.push_back(std::move(device));
      return added;
    }

    /// @throw std::invalid_argument for a signal that another device gives
    template <typename scalar_type, typename index_type>
    template <typename ModelT, typename DataT, typename KeyT>
    void SystemModel<scalar_type, index_type>::give(ModelT&                             device,
                                                    const DataT&                        data,
                                                    KeyT                                key,
                                                    typename ModelT::InternalVariablesT variable)
    {
      const IdxT* const id = find(data, key);
      if (id == nullptr)
      {
        return;
      }

      const Block offset{static_cast<IdxT>(variable), 0};
      if (!signals_.emplace(*id, Signal{&device, offset}).second)
      {
        throw std::invalid_argument(std::format("{}: port '{}' names signal {} of another device",
                                                data.disambiguation_string,
                                                Utilities::enum_name(key),
                                                *id));
      }
    }

    template <typename scalar_type, typename index_type>
    template <typename ModelT, typename DataT>
    void SystemModel<scalar_type, index_type>::addSignals(ModelT& device, const DataT& data)
    {
      std::apply([&](const auto&... signal)
                 { (give(device, data, signal.first, signal.second), ...); },
                 ModelT::SIGNALS);
    }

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
