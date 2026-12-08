#pragma once

#include <GridKit/Model/PhasorDynamics/Bus/BusFactory.hpp>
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

    visitConnectedDevices<ScalarT>(
        data, [this](IdxT id)
        { return getBus(id); },
        [&]<typename Device, typename Data>(std::type_identity<Device>, const Data& device, const auto& buses)
        {
          auto component = std::make_unique<Device>(device);
          if constexpr (Utilities::enum_size<typename Data::Buses>() != 0)
          {
            for (auto terminal : Utilities::enum_values<typename Data::Buses>())
            {
              if (auto* bus = buses[static_cast<std::size_t>(terminal)])
              {
                component->getBusPorts()[terminal].connect(bus);
              }
            }
          }
          if constexpr (Utilities::enum_size<typename Data::SignalInputs>() != 0
                        || Utilities::enum_size<typename Data::SignalOutputs>() != 0)
          {
            component->getPorts().connect(device, signal_nodes_);
          }
          addComponent(component.get(), device.label());
          visit(*component.release(), device, buses);
        });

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
