/**
 * @file DeviceData.hpp
 * @brief Conversion between named case data and typed EMT model data.
 */

#pragma once

#include <cstddef>
#include <format>
#include <map>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace EMT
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
    struct DeviceData : ComponentIdentity
    {
      using RealT  = real_type;
      using IdxT   = index_type;
      using ValueT = ParameterValue<RealT, IdxT>;

      /// Mapping of parameter names to parameter values
      std::map<std::string, ValueT, std::less<>> parameters;

      /// Mapping of bus port names to bus identifiers
      std::map<std::string, PortData<IdxT>, std::less<>> buses;

      /// Mapping of signal input names to signal identifiers
      std::map<std::string, IdxT, std::less<>> signal_inputs;

      /// Mapping of signal output names to signal identifiers
      std::map<std::string, IdxT, std::less<>> signal_outputs;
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
     * @throws std::invalid_argument if the model has no entry of a given name
     */
    template <typename model_data_type, typename real_type, typename index_type>
    model_data_type componentData(const DeviceData<real_type, index_type>& device)
    {
      const auto key = [&device](const auto& keyed, const std::string& name)
      {
        using EnumT = typename std::decay_t<decltype(keyed)>::key_type;

        const auto value = Utilities::enum_cast<EnumT>(name);
        if (!value.has_value())
        {
          throw std::invalid_argument(
              std::format("{}: unknown entry '{}'", device.label(), name));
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
      data.disambiguation_string = device.disambiguation_string;
      copy(device.parameters, data.parameters);
      copy(device.buses, data.buses);
      copy(device.signal_inputs, data.signal_inputs);
      copy(device.signal_outputs, data.signal_outputs);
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
    template <typename manifest_type, typename model_data_type>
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
      device.device_class          = manifest.class_name;
      device.disambiguation_string = data.disambiguation_string;
      copy(data.parameters, device.parameters);
      copy(data.buses, device.buses);
      copy(data.signal_inputs, device.signal_inputs);
      copy(data.signal_outputs, device.signal_outputs);
      return device;
    }
  } // namespace EMT
} // namespace GridKit
