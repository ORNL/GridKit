#pragma once

#include <cstddef>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>

#include <GridKit/Model/PhasorDynamics/ModelData.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Case data of one device of any class
     *
     * `ComponentData` with names in place of enumerations.
     *
     * @tparam real_type  Real parameter data type
     * @tparam index_type Integer parameter data type
     */
    template <typename real_type = double, typename index_type = size_t>
    struct DeviceData
    {
      using RealT  = real_type;
      using IdxT   = index_type;
      using ValueT = std::variant<std::string, bool, RealT, IdxT>;

      /// Class of device this is for
      std::string device_class;

      /// Mapping of parameter names to parameter values
      std::map<std::string, ValueT, std::less<>> parameters;

      /// Mapping of bus port names to bus identifiers
      std::map<std::string, IdxT, std::less<>> buses;

      /// Mapping of signal input names to signal identifiers
      std::map<std::string, IdxT, std::less<>> signal_inputs;

      /// Mapping of signal output names to signal identifiers
      std::map<std::string, IdxT, std::less<>> signal_outputs;

      /// Names of the variables being monitored
      std::set<std::string, std::less<>> monitored_variables;

      /// Mapping of initial value names to their values
      std::map<std::string, ValueT, std::less<>> initial_values;

      /// Disambiguation string, absent if built in code without one
      std::optional<std::string> disambiguation_string;

      /// Device class and disambiguation string (e.g. "Genrou_1"), for component lookups.
      /// Empty for a device built in code without an ID, which is not looked up.
      std::string label() const
      {
        std::string device_label;
        if (disambiguation_string.has_value())
        {
          device_label = device_class + "_" + disambiguation_string.value();
        }
        return device_label;
      }
    };

    /**
     * @brief Model data of a device
     *
     * @tparam model_data_type Data type of the device's model
     *
     * @param[in] device - Case data of the device
     *
     * @return Model data with each name as its enumeration value
     *
     * @throws std::runtime_error if the model has no entry of a given name
     */
    template <ModelData model_data_type, typename real_type, typename index_type>
    model_data_type componentData(const DeviceData<real_type, index_type>& device)
    {
      const auto key = [&device](const auto& keyed, const std::string& name)
      {
        using EnumT = typename std::decay_t<decltype(keyed)>::key_type;

        const auto value = Utilities::enum_cast<EnumT>(name);
        if (!value.has_value())
        {
          Utilities::Logger::error() << device.device_class << " has no entry \""
                                     << name << "\"\n";
          throw std::runtime_error("componentData failed");
        }
        return value.value();
      };

      const auto copy = [&key](const auto& named, auto& keyed)
      {
        for (const auto& [name, value] : named)
        {
          keyed[key(keyed, name)] = value;
        }
      };

      model_data_type data;
      data.device_class          = device.device_class;
      data.disambiguation_string = device.disambiguation_string.value_or("");
      copy(device.parameters, data.parameters);
      copy(device.buses, data.buses);
      copy(device.signal_inputs, data.signal_inputs);
      copy(device.signal_outputs, data.signal_outputs);
      copy(device.initial_values, data.initial_values);
      for (const auto& name : device.monitored_variables)
      {
        data.monitored_variables.insert(key(data.monitored_variables, name));
      }
      return data;
    }

    /**
     * @brief Case data of model data built in code
     *
     * @param[in] manifest - Manifest of the model, which names the device class
     * @param[in] data     - Model data
     *
     * @return Case data with each enumeration value as its name
     */
    template <typename manifest_type, ModelData model_data_type>
    auto deviceData(const manifest_type& manifest, const model_data_type& data)
    {
      using RealT = typename model_data_type::RealT;
      using IdxT  = typename model_data_type::IdxT;

      const auto copy = [](const auto& keyed, auto& named)
      {
        for (const auto& [key, value] : keyed)
        {
          named.emplace(Utilities::enum_name(key), value);
        }
      };

      DeviceData<RealT, IdxT> device;
      device.device_class = manifest.class_name;
      if (!data.disambiguation_string.empty())
      {
        device.disambiguation_string = data.disambiguation_string;
      }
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
  } // namespace PhasorDynamics
} // namespace GridKit
