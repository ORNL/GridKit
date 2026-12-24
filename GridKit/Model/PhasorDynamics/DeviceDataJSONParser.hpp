#pragma once

#include <sstream>
#include <stdexcept>
#include <string>

#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/DeviceLibrary.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/String.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using json = nlohmann::json;
    using Log  = ::GridKit::Utilities::Logger;

    /// Populate the fields in the order defined by this class's manifest.
    template <typename RealT, typename IdxT>
    DeviceData<RealT, IdxT> readDevice(const json& j)
    {
      const auto&             manifest = findManifest(j.at("class").get_ref<const std::string&>());
      DeviceData<RealT, IdxT> c(manifest, j.at("id").get<std::string>());

      std::stringstream error_context;
      error_context << "\n\tSee the \"" << c.device_class
                    << "\" device with \"id\": \"" << c.disambiguation_string
                    << "\" in the \"devices\" list of your JSON file.";

      if (!Utilities::isValidIdentifier(c.disambiguation_string))
      {
        Log::error()
            << "\n\tDevice id may contain only ASCII letters, digits, "
               "spaces, '_', '.' and '-'."
            << error_context.str() << std::endl;
        throw std::runtime_error("JSON parser failed");
      }

      for (auto& raw_parameter : j.at("params").items())
      {
        const auto key = fieldIndex(manifest.parameters, raw_parameter.key());
        if (key.has_value())
        {
          if (raw_parameter.value().is_string())
          {
            c.parameters[*key] = raw_parameter.value().template get<std::string>();
          }
          else if (raw_parameter.value().is_boolean())
          {
            c.parameters[*key] = raw_parameter.value().template get<bool>();
          }
          else if (raw_parameter.value().is_number_float())
          {
            c.parameters[*key] = raw_parameter.value().template get<RealT>();
          }
          else if (raw_parameter.value().is_number_integer())
          {
            c.parameters[*key] = raw_parameter.value().template get<IdxT>();
          }
          else
          {
            Log::error() << "\n\tInvalid initial parameter value type: "
                         << "\"" << raw_parameter.key() << "\": "
                         << raw_parameter.value()
                         << " (typed as \"" << raw_parameter.value().type_name()
                         << "\")." << error_context.str() << std::endl;
          }
        }
        else if (c.device_class == "Branch"
                 && (raw_parameter.key() == "tap" || raw_parameter.key() == "phase"))
        {
          Log::error() << "\n\tMove Branch parameter \"" << raw_parameter.key()
                       << "\" to the state file's \"devices\" entry for this branch."
                       << error_context.str() << std::endl;
          throw std::runtime_error("JSON parser failed");
        }
        else
        {
          Log::error() << "\n\tInitial parameter \"" << raw_parameter.key()
                       << "\" has no value." << error_context.str()
                       << std::endl;
        }
      }

      // Case files use a single name space for bus and signal ports.
      for (const auto& port : j.at("ports").items())
      {
        if (const auto key = fieldIndex(manifest.buses, port.key()))
        {
          c.buses[*key] = port.value().template get<IdxT>();
          continue;
        }
        if (const auto key = fieldIndex(manifest.inputs, port.key()))
        {
          c.signal_inputs[*key] = port.value().template get<IdxT>();
          continue;
        }
        if (const auto key = fieldIndex(manifest.outputs, port.key()))
        {
          c.signal_outputs[*key] = port.value().template get<IdxT>();
          continue;
        }

        Log::error() << "\n\tInvalid port mapping: \"" << port.key()
                     << "\" has no value." << error_context.str()
                     << std::endl;
        throw std::runtime_error("JSON parser failed");
      }
      return c;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
