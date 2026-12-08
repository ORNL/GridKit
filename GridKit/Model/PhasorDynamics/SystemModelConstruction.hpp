#pragma once

#include <span>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Bus/BusFactory.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentRegistry.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>

namespace GridKit::PhasorDynamics
{
  template <typename scalar_type, typename index_type>
  template <class Visit>
  SystemModel<scalar_type, index_type>::SystemModel(const SystemModelData<RealT, IdxT>& data,
                                                    const std::vector<BusT*>&           external_buses,
                                                    Visit&&                             visit)
    : SystemModel()
  {
    owns_components_ = true;
    id_              = data.id;
    monitor_         = std::make_unique<MonitorT>(time_);

    // Store parsed system bases before constructing data-driven components.
    this->setSystemBase(data.freq_base, data.va_base);

    visit(data);

    // Add signal nodes
    for (const auto& signaldata : data.signal)
    {
      signal_nodes_.add(signaldata);
    }

    // Add electrical buses
    for (const auto& busdata : data.bus)
    {
      std::unique_ptr<BusT> bus(BusFactory<ScalarT, IdxT>::create(busdata, signal_nodes_));
      if (!bus)
      {
        throw std::runtime_error("Unrecognized bus type");
      }
      addBus(bus.get());
      visit(*bus.release(), busdata);
    }

    // A repeated ID keeps the first bus. verify() reports the duplicate.
    for (auto* bus : external_buses)
    {
      if (external_buses_.emplace(bus->busID(), bus).second)
      {
        ordered_external_buses_.push_back(bus);
      }
    }

    // Add devices in case order
    const auto& registry = ComponentRegistry<ScalarT, IdxT>::instance();
    for (const auto& device : data.devices)
    {
      const auto& entry = registry.at(device.device_class);

      // Terminal buses in manifest order
      std::vector<BusT*> buses(entry.buses.size(), nullptr);
      for (std::size_t terminal = 0; terminal < buses.size(); ++terminal)
      {
        if (const auto it = device.buses.find(entry.buses[terminal]); it != device.buses.end())
        {
          buses[terminal] = getBus(it->second);
        }
        else if (entry.default_bus)
        {
          buses[terminal] = getBus(static_cast<IdxT>(*entry.default_bus));
        }
      }

      auto component = entry.create(device, buses, signal_nodes_);
      addComponent(component.get(), device.label());
      visit(*component.release(), device, std::span<BusT* const>(buses));
    }

    // Add subsystems; they may use this system's buses and its external
    // buses. Added after devices, so devices above cannot use subsystem buses.
    if (!data.subsystems.empty())
    {
      std::vector<BusT*> visible_buses(external_buses);
      visible_buses.insert(visible_buses.end(), buses_.begin(), buses_.end());
      for (const auto& subsystem_data : data.subsystems)
      {
        auto subsystem = std::unique_ptr<SystemModel>(new SystemModel(subsystem_data, visible_buses, visit));
        addSubsystem(subsystem.get());
        subsystem.release();
      }
    }

    for (const auto& sink : data.monitor_sink)
    {
      monitor_->addSink(sink);
    }
  }

} // namespace GridKit::PhasorDynamics
