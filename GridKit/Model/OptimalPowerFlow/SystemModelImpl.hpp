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
#include <GridKit/Model/OptimalPowerFlow/BusBaseImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Generator/Generator.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/Load.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GENROU/Genrou.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @throw std::invalid_argument for a duplicate bus, an invalid parameter,
     * a port without a bus of this system, a signal with more than one source,
     * or a connected signal input whose signal has no source
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel(const SystemModelData<RealT, IdxT>& data)
    {
      setSystemBase(data.va_base);
      for (const auto& bus : data.bus)
      {
        addBus(std::make_unique<BusT>(bus));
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
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setSystemBase(RealT va_system_base)
    {
      ComponentT::setSystemBase(va_system_base);
      for (const auto& device : devices_)
      {
        device->setSystemBase(va_system_base);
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

      std::set<std::string> ids;
      const auto            verify_model = [&checks, &ids](const auto& model)
      {
        checks.check(ids.insert(model.id()).second,
                     std::format("{}: duplicate id", model.id()));

        const auto model_checks = model.verify();
        for (const auto& error : model_checks.errors())
        {
          checks.fail(std::format("{}: {}", model.id(), error));
        }
      };

      std::unordered_set<const BusBaseT*> buses;
      for (const auto& bus : buses_)
      {
        buses.insert(bus.get());
        checks.check(bus->number() != INVALID_INDEX<IdxT>,
                     std::format("{}: invalid bus number", bus->id()));
        verify_model(*bus);
      }

      bool has_cost    = false;
      bool has_current = false;
      for (const auto& device : devices_)
      {
        verify_model(*device);
        has_cost =
            has_cost || dynamic_cast<const Generator<ScalarT, IdxT>*>(device.get());
        has_current = has_current
                      || dynamic_cast<const PhasorSteadyState::Genrou<ScalarT, IdxT>*>(
                          device.get());

        const auto& ports = device->ports();
        for (IdxT port = 0; port < ports.size(); ++port)
        {
          checks.check(buses.contains(ports[port].bus),
                       std::format("{}: port {} must connect to a bus of this system",
                                   device->id(),
                                   port));
        }

        device->checkSignalInputs(checks);
      }
      checks.check(!has_cost || !has_current,
                   "Cannot combine generation cost and machine current objectives");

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
      for (const auto& bus : buses_)
      {
        const int status = bus->tagInequality();
        if (status != 0)
        {
          return status;
        }
        IdxT row = bus->blockOffset().constraints;
        for (bool inequality : bus->tag())
        {
          tag_[row++] = inequality;
        }
      }

      for (const auto& device : devices_)
      {
        const int status = device->tagInequality();
        if (status != 0)
        {
          return status;
        }
        IdxT row = device->blockOffset().constraints;
        for (bool inequality : device->tag())
        {
          tag_[row++] = inequality;
        }
      }

      return 0;
    }

    /// Set equality bounds to zero and leave inequalities unbounded.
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

      for (const auto& bus : buses_)
      {
        const int status = bus->initialize();
        if (status != 0)
        {
          return status;
        }
      }

      for (const auto& device : devices_)
      {
        const int status = device->initialize();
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
      x_lower_.setDataUpdated();
      x_upper_.setDataUpdated();
      g_lower_.setDataUpdated();
      g_upper_.setDataUpdated();

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateObjective()
    {
      f_ = ZERO<RealT>;
      for (const auto& bus : buses_)
      {
        const int status = bus->evaluateObjective();
        if (status != 0)
        {
          return status;
        }
        f_ += bus->f();
      }

      for (const auto& device : devices_)
      {
        const int status = device->evaluateObjective();
        if (status != 0)
        {
          return status;
        }
        f_ += device->f();
      }

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateConstraints()
    {
      g_.setToZero();
      for (const auto& bus : buses_)
      {
        const int status = bus->evaluateConstraints();
        if (status != 0)
        {
          return status;
        }
      }

      for (const auto& device : devices_)
      {
        const int status = device->evaluateConstraints();
        if (status != 0)
        {
          return status;
        }
      }
      return g_.setDataUpdated();
    }

    /**
     * @param[in] number Bus number in the case.
     * @return The bus owned by this system.
     * @throw std::out_of_range for an unknown bus number.
     */
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::BusBaseT*
    SystemModel<scalar_type, index_type>::getBus(IdxT number)
    {
      return buses_by_number_.at(number);
    }

    /**
     * @brief Take ownership of a bus. Bus blocks follow insertion order.
     *
     * @param[in] bus Bus with a unique number in this system.
     * @pre `allocate()` has not been called.
     * @post On failure the system is unchanged.
     * @throw std::invalid_argument for a null bus or a duplicate bus number
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addBus(std::unique_ptr<BusBaseT> bus)
    {
      if (!bus)
      {
        throw std::invalid_argument("OptimalPowerFlow::SystemModel: null bus");
      }

      const IdxT number = bus->number();
      if (buses_by_number_.contains(number))
      {
        throw std::invalid_argument(
            std::format("OptimalPowerFlow::SystemModel: duplicate bus {}", number));
      }

      buses_.push_back(std::move(bus));
      try
      {
        buses_by_number_.emplace(number, buses_.back().get());
      }
      catch (...)
      {
        buses_.pop_back();
        throw;
      }
    }

    /**
     * @brief Take ownership of a device. Device blocks follow insertion order.
     *
     * @param[in] device Device whose ports connect to buses of this system.
     * @pre `allocate()` has not been called.
     * @post On failure the system is unchanged.
     * @throw std::invalid_argument for a null device
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addDevice(
        std::unique_ptr<ComponentT> device)
    {
      if (!device)
      {
        throw std::invalid_argument("OptimalPowerFlow::SystemModel: null device");
      }

      device->setSystemBase(this->va_system_base_);
      devices_.push_back(std::move(device));
      try
      {
        auto* added = devices_.back().get();
        devices_by_id_.emplace(added->id(), added);
      }
      catch (...)
      {
        devices_.pop_back();
        throw;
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

    /**
     * @brief Add a device and connect it to its buses and named signals.
     * @tparam model_type Concrete device type.
     * @tparam data_type Case data for this device type.
     * @param[in] data Device parameters and connections.
     * @pre All buses and signal sources have been registered.
     * @throw std::invalid_argument for an invalid connection.
     */
    template <typename scalar_type, typename index_type>
    template <typename model_type, typename data_type>
    void SystemModel<scalar_type, index_type>::addDevice(const data_type& data)
    {
      using PortsT = typename data_type::Ports;
      static_assert(model_type::NUM_PORT_VARIABLES.size()
                    == Utilities::enum_size<PortsT>());

      auto              owner  = std::make_unique<model_type>(data);
      model_type* const device = owner.get();
      addDevice(std::move(owner));
      for (const PortsT port : Utilities::enum_values<PortsT>())
      {
        const auto number = data.ports.find(port);
        if (number == data.ports.end())
        {
          throw std::invalid_argument(std::format("{}: port '{}' has no bus", data.id, Utilities::enum_name(port)));
        }

        const auto bus = buses_by_number_.find(number->second);
        if (bus == buses_by_number_.end())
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

    /**
     * @brief Size the system vectors and bind each model to its blocks.
     *
     * Blocks go to the devices, then the open signal inputs, then the buses,
     * so that the bus variables and constraints end the system vectors.
     *
     * @pre The system configuration has passed `verify()`.
     * @return 0 on success, 1 on allocation or connection failure.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::compose()
    {
      BlockT size;
      IdxT   open_inputs = 0;
      for (const auto& device : devices_)
      {
        size        += device->blockSize();
        open_inputs += device->numOpenInputs();
      }

      IdxT next_open  = size.variables;
      size.variables += open_inputs;

      BlockT bus_offset = size;
      for (const auto& bus : buses_)
      {
        size += bus->blockSize();
      }
      this->size_ = size;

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

      // Each port needs the offset of its bus before it can be mapped.
      for (const auto& bus : buses_)
      {
        if (bus->bind(x_, x_lower_, x_upper_, gradient_, g_, g_lower_, g_upper_, lambda_, bus_offset) != 0
            || bus->allocate() != 0)
        {
          return 1;
        }
        bus_offset += bus->blockSize();
      }

      BlockT device_offset;
      for (const auto& device : devices_)
      {
        if (device->bind(*this, device_offset) != 0 || device->allocate() != 0)
        {
          return 1;
        }
        device_offset += device->blockSize();
      }

      // All producers must be linked before a consumer can read its columns.
      for (const auto& device : devices_)
      {
        if (device->setSignalIndices(next_open) != 0)
        {
          return 1;
        }
      }
      return 0;
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
