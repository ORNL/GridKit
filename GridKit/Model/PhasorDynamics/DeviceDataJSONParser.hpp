#pragma once

#include <sstream>
#include <stdexcept>
#include <string>

#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/ComponentRegistry.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceData.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/String.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using json = nlohmann::json;
    using Log  = ::GridKit::Utilities::Logger;

    /// JSON parser function for the `DeviceData` class
    ///
    /// Names are checked against the manifest of the device class.
    template <typename RealT, typename IdxT>
    void from_json(const json& j, DeviceData<RealT, IdxT>& device)
    {
      j.at("class").get_to(device.device_class);

      const auto id                = j.at("id").template get<std::string>();
      device.disambiguation_string = id;

      std::stringstream error_context;
      error_context << "\n\tSee the \"" << device.device_class
                    << "\" device with \"id\": \"" << id
                    << "\" in the \"devices\" list of your JSON file.";

      if (!Utilities::isValidIdentifier(id))
      {
        Log::error()
            << "\n\tDevice id may contain only ASCII letters, digits, "
               "spaces, '_', '.' and '-'."
            << error_context.str() << std::endl;
        throw std::runtime_error("JSON parser failed");
      }

      const auto& registry = ComponentRegistry<RealT, IdxT>::instance();
      const auto& entry    = registry.at(device.device_class);

      for (auto& raw_parameter : j.at("params").items())
      {
        const auto& key = raw_parameter.key();
        if (entry.parameters.contains(key))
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
          else if (raw_parameter.value().is_number_float())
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
        if (entry.buses.contains(key))
        {
          raw_port.value().get_to(device.buses[key]);
        }
        else if (entry.inputs.contains(key))
        {
          raw_port.value().get_to(device.signal_inputs[key]);
        }
        else if (entry.outputs.contains(key))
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
    }
  } // namespace PhasorDynamics
} // namespace GridKit
