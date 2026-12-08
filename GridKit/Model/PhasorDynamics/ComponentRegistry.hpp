#pragma once

#include <cstddef>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/ScalarTraits.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Model data of a device; every name must be in the model's manifest
    template <class Data>
    Data componentData(const DeviceData<typename Data::RealT, typename Data::IdxT>& device)
    {
      auto key = [&]<typename Enum>(std::type_identity<Enum>, const std::string& name)
      {
        const auto value = Utilities::enum_cast<Enum>(name);
        if (!value.has_value())
        {
          Utilities::Logger::error() << device.label() << ": unknown entry " << name << "\n";
          throw std::runtime_error("Component data conversion failed");
        }
        return value.value();
      };

      auto copy = [&](const auto& named, auto& keyed)
      {
        using Enum = typename std::decay_t<decltype(keyed)>::key_type;
        for (const auto& [name, value] : named)
        {
          keyed[key(std::type_identity<Enum>{}, name)] = value;
        }
      };

      Data data;
      data.device_class          = device.device_class;
      data.disambiguation_string = device.disambiguation_string;
      copy(device.parameters, data.parameters);
      copy(device.buses, data.buses);
      copy(device.signal_inputs, data.signal_inputs);
      copy(device.signal_outputs, data.signal_outputs);
      copy(device.initial_values, data.initial_values);
      for (const auto& name : device.monitored_variables)
      {
        data.monitored_variables.insert(key(std::type_identity<typename Data::MonitorableVariables>{}, name));
      }
      return data;
    }

    /// Case data of a device built in code, of the manifest's class
    template <class Manifest, class Data>
    DeviceData<typename Data::RealT, typename Data::IdxT> deviceData(const Manifest& manifest, const Data& data)
    {
      auto copy = [](const auto& keyed, auto& named)
      {
        for (const auto& [key, value] : keyed)
        {
          named.emplace(Utilities::enum_name(key), value);
        }
      };

      DeviceData<typename Data::RealT, typename Data::IdxT> device;
      device.device_class          = manifest.class_name;
      device.disambiguation_string = data.disambiguation_string;
      copy(data.parameters, device.parameters);
      copy(data.buses, device.buses);
      copy(data.signal_inputs, device.signal_inputs);
      copy(data.signal_outputs, device.signal_outputs);
      copy(data.initial_values, device.initial_values);
      for (const auto& key : data.monitored_variables)
      {
        device.monitored_variables.emplace(Utilities::enum_name(key));
      }
      return device;
    }

    /// Build a model from its case data, its buses in manifest order and the system's signals
    template <class Model, class Data, typename ScalarT, typename IdxT>
    std::unique_ptr<Component<ScalarT, IdxT>> createComponent(const DeviceData<typename Data::RealT, IdxT>& device,
                                                              std::span<BusBase<ScalarT, IdxT>* const>      buses,
                                                              SignalNodeSet<ScalarT, IdxT>&                 signals)
    {
      const auto data      = componentData<Data>(device);
      auto       component = std::make_unique<Model>(data);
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
        component->getPorts().connect(data, signals);
      }
      return component;
    }

    /// A component model the system can build from case data
    template <typename scalar_type, typename index_type>
    struct ComponentEntry
    {
      using ScalarT        = scalar_type;
      using IdxT           = index_type;
      using RealT          = typename ScalarTraits<ScalarT>::RealT;
      using ComponentT     = Component<ScalarT, IdxT>;
      using BusT           = BusBase<ScalarT, IdxT>;
      using DeviceDataT    = DeviceData<RealT, IdxT>;
      using SignalNodeSetT = SignalNodeSet<ScalarT, IdxT>;
      using Create         = std::unique_ptr<ComponentT> (*)(const DeviceDataT&, std::span<BusT* const>, SignalNodeSetT&);

      std::string_view              class_name;
      std::vector<std::string_view> parameters; ///< Manifest names, in enumeration order
      std::vector<std::string_view> buses;
      std::vector<std::string_view> inputs;
      std::vector<std::string_view> outputs;
      std::vector<std::string_view> monitors;
      std::vector<std::string_view> initial_values;
      std::optional<std::size_t>    default_bus; ///< Bus ID used for omitted terminals
      Create                        create{nullptr};
    };

    /**
     * @brief Component models by device class: the built-in library and
     * models added after build
     *
     * Each scalar type has one registry, holding the built-in library from
     * first use. Models are added before system data is parsed or built.
     */
    template <typename scalar_type, typename index_type>
    class ComponentRegistry
    {
    public:
      using EntryT = ComponentEntry<scalar_type, index_type>;

      static ComponentRegistry& instance();

      /// Register `Model` under its manifest's class name
      template <class Model, class Data, class Manifest>
      void add(const Manifest& manifest)
      {
        auto names = [](const auto& entries)
        {
          std::vector<std::string_view> result;
          for (const auto& entry : entries)
          {
            result.push_back(entry.name());
          }
          return result;
        };

        EntryT entry{.class_name     = manifest.class_name,
                     .parameters     = names(manifest.parameters),
                     .buses          = names(manifest.buses),
                     .inputs         = names(manifest.inputs),
                     .outputs        = names(manifest.outputs),
                     .monitors       = names(manifest.monitors),
                     .initial_values = names(manifest.initial_values),
                     .default_bus    = manifest.default_bus,
                     .create         = &createComponent<Model, Data, scalar_type, index_type>};

        if (!entries_.emplace(manifest.class_name, std::move(entry)).second)
        {
          Utilities::Logger::error() << "Device class " << manifest.class_name << " is already registered\n";
          throw std::runtime_error("ComponentRegistry::add failed");
        }
      }

      const EntryT* find(std::string_view device_class) const;
      const EntryT& at(std::string_view device_class) const;

    private:
      ComponentRegistry();

      std::map<std::string_view, EntryT, std::less<>> entries_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
