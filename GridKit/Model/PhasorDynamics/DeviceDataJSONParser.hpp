#pragma once

#include <algorithm>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/DeviceData.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/String.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using json = nlohmann::json;
    using Log  = ::GridKit::Utilities::Logger;

    /// True when `name` is one of the manifest `names`, false otherwise
    inline bool manifestContains(const std::vector<std::string_view>& names, std::string_view name)
    {
      return std::ranges::find(names, name) != names.end();
    }

    /**
     * @brief Parse one entry of the "devices" list
     *
     * @param[in] j     - JSON entry of the device
     * @param[in] entry - Registry entry of the device class, with its manifest names
     */
    template <typename RealT, typename IdxT, class Entry>
    DeviceData<RealT, IdxT> parseDevice(const json& j, const Entry& entry)
    {
      DeviceData<RealT, IdxT> device;

      j.at("class").get_to(device.device_class);

      j.at("id").get_to(device.disambiguation_string);

      std::stringstream error_context;
      error_context << "\n\tSee the \"" << device.device_class
                    << "\" device with \"id\": \"" << device.disambiguation_string
                    << "\" in the \"devices\" list of your JSON file.";

      if (!Utilities::isValidIdentifier(device.disambiguation_string))
      {
        Log::error()
            << "\n\tDevice id may contain only ASCII letters, digits, "
               "spaces, '_', '.' and '-'."
            << error_context.str() << std::endl;
        throw std::runtime_error("JSON parser failed");
      }

      for (auto& raw_parameter : j.at("params").items())
      {
        const auto& key = raw_parameter.key();
        if (manifestContains(entry.parameters, key))
        {
          // NOTE: this is necessary because it doesn't seem like nlohmann/json
          //       handles std::variant out of the box
          if (raw_parameter.value().is_string())
          {
            device.parameters[key] = raw_parameter.value().template get<std::string>();
          }
          else if (raw_parameter.value().is_boolean())
          {
            device.parameters[key] = raw_parameter.value().template get<bool>();
          }
          // Negative integral coefficients (e.g. Dir = -1) cannot be stored in an unsigned index.
          else if (raw_parameter.value().is_number_float()
                   || (std::is_unsigned_v<IdxT> && raw_parameter.value().is_number_integer() && raw_parameter.value() < 0))
          {
            device.parameters[key] = raw_parameter.value().template get<RealT>();
          }
          else if (raw_parameter.value().is_number_integer())
          {
            device.parameters[key] = raw_parameter.value().template get<IdxT>();
          }
          else
          {
            Log::error() << "\n\tInvalid initial parameter value type: "
                         << "\"" << key << "\": "
                         << raw_parameter.value()
                         << " (typed as \"" << raw_parameter.value().type_name()
                         << "\")." << error_context.str() << std::endl;
          }
        }
        else if (device.device_class == "Branch" && (key == "tap" || key == "phase"))
        {
          Log::error() << "\n\tMove Branch parameter \"" << key
                       << "\" to the state file's \"devices\" entry for this branch."
                       << error_context.str() << std::endl;
          throw std::runtime_error("JSON parser failed");
        }
        else
        {
          Log::error() << "\n\tInitial parameter \"" << key
                       << "\" has no value." << error_context.str()
                       << std::endl;
        }
      }

      // WARNING --- TEMPORARY --- : the C++ model data is
      // intentionally split into buses, signal inputs, and signal outputs.
      // This backward-compatible flat JSON "ports" parsing SHOULD NOT become
      // the supported design; it only avoids changing every tracked case in
      // this PR. The JSON schema should be split once the ingress changes are merged
      for (auto& raw_port : j.at("ports").items())
      {
        const auto& key = raw_port.key();
        if (manifestContains(entry.buses, key))
        {
          raw_port.value().get_to(device.buses[key]);
        }
        else if (manifestContains(entry.inputs, key))
        {
          raw_port.value().get_to(device.signal_inputs[key]);
        }
        else if (manifestContains(entry.outputs, key))
        {
          raw_port.value().get_to(device.signal_outputs[key]);
        }
        else
        {
          Log::error() << "\n\tInvalid port mapping: \"" << key
                       << "\" has no value." << error_context.str()
                       << std::endl;
          throw std::runtime_error("JSON parser failed");
        }
      }

      if (j.contains("mon"))
      {
        for (auto& raw_monitored_variable : j.at("mon"))
        {
          auto var_name = raw_monitored_variable.get<std::string>();
          if (manifestContains(entry.monitors, var_name))
          {
            device.monitored_variables.insert(var_name);
          }
          else
          {
            Log::error() << "\n\tInvalid monitored variable: \"" << var_name
                         << "\" in \"mon\" list." << error_context.str()
                         << std::endl;
          }
        }
      }

      return device;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
