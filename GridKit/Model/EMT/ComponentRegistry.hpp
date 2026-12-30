/**
 * @file ComponentRegistry.hpp
 * @brief EMT model manifests and factories indexed by class name.
 */

#pragma once

#include <format>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

#include <GridKit/Model/EMT/BusBase.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/DeviceData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Component models by device class
     *
     * Starts with the built-in models. An application adds its
     * own models before the case is parsed. Each scalar type has one registry.
     */
    template <typename scalar_type, typename index_type>
    class ComponentRegistry
    {
    private:
      using ScalarT             = scalar_type;
      using IdxT                = index_type;
      using RealT               = typename Model::Evaluator<ScalarT, IdxT>::RealT;
      using ComponentT          = Component<ScalarT, IdxT>;
      using BusT                = BusBase<ScalarT, IdxT>;
      using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;
      using DeviceDataT         = DeviceData<RealT, IdxT>;
      using FindBusT            = std::function<BusT*(IdxT)>;

      using CreateT = std::unique_ptr<ComponentT> (*)(const DeviceDataT&,
                                                      const FindBusT&,
                                                      SignalConnectorSetT&);

    public:
      /// Manifest names of a device class and the function creating its model
      enum class Storage
      {
        device,
        network
      };

      struct Entry
      {
        std::set<std::string_view> parameters;
        std::set<std::string_view> buses;
        std::set<std::string_view> inputs;
        std::set<std::string_view> outputs;
        std::set<std::string_view> monitors;
        std::set<std::string_view> initial_values;
        std::set<std::string_view> required;
        Storage                    storage{Storage::device};
        CreateT                    create{nullptr};
      };

      /// Register application models before reading or constructing cases.
      static ComponentRegistry& instance();

      /**
       * @brief Add a model under the class name of its manifest
       *
       * @tparam model_type Model with a static manifest and typed data.
       * @throws std::invalid_argument if the class name is already registered.
       */
      template <typename model_type>
      void add(Storage storage = Storage::device)
      {
        constexpr const auto& manifest = model_type::MANIFEST;
        static_assert(manifest.complete() && manifest.signalsComplete());
        const auto names = [](const auto& entries)
        {
          std::set<std::string_view> result;
          for (const auto& entry : entries)
          {
            result.insert(entry.name());
          }
          return result;
        };

        Entry entry;
        entry.storage        = storage;
        entry.parameters     = names(manifest.parameters);
        entry.buses          = names(manifest.buses);
        entry.inputs         = names(manifest.inputs);
        entry.outputs        = names(manifest.outputs);
        entry.monitors       = names(manifest.monitors);
        entry.initial_values = names(manifest.initial_values);
        for (const auto& value : manifest.initial_values)
        {
          if (value.required)
          {
            entry.required.insert(value.name());
          }
        }
        entry.create = &create<model_type>;

        if (!entries_.emplace(manifest.class_name, std::move(entry)).second)
        {
          throw std::invalid_argument(
              std::format("Duplicate device class '{}'", manifest.class_name));
        }
      }

      /// Look up the manifest and factory by case class name.
      const Entry& at(std::string_view device_class) const
      {
        const auto entry = entries_.find(device_class);
        if (entry == entries_.end())
        {
          throw std::invalid_argument(
              std::format("Invalid device class '{}'", device_class));
        }
        return entry->second;
      }

    private:
      ComponentRegistry();

      /// Create the model of a device and connect its ports
      template <typename model_type>
      static std::unique_ptr<ComponentT> create(const DeviceDataT&   device,
                                                const FindBusT&      find_bus,
                                                SignalConnectorSetT& signal_connectors)
      {
        using DataT    = typename model_type::ModelDataT;
        using BusesT   = typename DataT::Buses;
        using InputsT  = typename DataT::SignalInputs;
        using OutputsT = typename DataT::SignalOutputs;

        const auto data      = componentData<DataT>(device);
        auto       component = std::make_unique<model_type>(data);

        if constexpr (Utilities::enum_size<BusesT>() != 0)
        {
          component->getBusPorts().connect(data, find_bus);
        }

        if constexpr (Utilities::enum_size<InputsT>() != 0
                      || Utilities::enum_size<OutputsT>() != 0)
        {
          component->getPorts().connect(data, signal_connectors);
        }

        return component;
      }

      std::map<std::string, Entry, std::less<>> entries_; ///< Entries by device class
    };
  } // namespace EMT
} // namespace GridKit
