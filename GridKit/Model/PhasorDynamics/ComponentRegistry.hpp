#pragma once

#include <functional>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Component models by device class
     *
     * Starts with the models of `ComponentLibrary`. An application adds its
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
      using CreateT             = ComponentT* (*) (const DeviceDataT&,
                                       const FindBusT&,
                                       SignalConnectorSetT&);

    public:
      /// Manifest names of a device class and the function creating its model
      struct Entry
      {
        std::set<std::string_view> parameters;
        std::set<std::string_view> buses;
        std::set<std::string_view> inputs;
        std::set<std::string_view> outputs;
        std::set<std::string_view> monitors;
        std::set<std::string_view> initial_values;
        CreateT                    create{nullptr};
      };

      static ComponentRegistry& instance();

      /**
       * @brief Add a model under the class name of its manifest
       *
       * @tparam model_type      Component model, constructed from its data
       * @tparam model_data_type Data type of the model
       *
       * @param[in] manifest - Manifest of the model
       *
       * @throws std::runtime_error if the class name is already added
       */
      template <class model_type, ModelData model_data_type, typename manifest_type>
      void add(const manifest_type& manifest)
      {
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
        entry.parameters     = names(manifest.parameters);
        entry.buses          = names(manifest.buses);
        entry.inputs         = names(manifest.inputs);
        entry.outputs        = names(manifest.outputs);
        entry.monitors       = names(manifest.monitors);
        entry.initial_values = names(manifest.initial_values);
        entry.create         = &create<model_type, model_data_type>;

        if (!entries_.emplace(manifest.class_name, std::move(entry)).second)
        {
          Utilities::Logger::error() << "Device class " << manifest.class_name
                                     << " is already added\n";
          throw std::runtime_error("ComponentRegistry::add failed");
        }
      }

      const Entry& at(std::string_view device_class) const;

    private:
      ComponentRegistry();

      /// Create the model of a device and connect its ports
      template <class model_type, ModelData model_data_type>
      static ComponentT* create(const DeviceDataT&   device,
                                const FindBusT&      find_bus,
                                SignalConnectorSetT& signal_connectors)
      {
        using BusesT   = typename model_data_type::Buses;
        using InputsT  = typename model_data_type::SignalInputs;
        using OutputsT = typename model_data_type::SignalOutputs;

        const auto data      = componentData<model_data_type>(device);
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

        return component.release();
      }

      std::map<std::string, Entry, std::less<>> entries_; ///< Entries by device class
    };
  } // namespace PhasorDynamics
} // namespace GridKit
