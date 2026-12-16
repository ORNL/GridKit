#pragma once

#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <magic_enum/magic_enum.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/ModelData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeDataJSONParser.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/String.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using json = nlohmann::json;
    using Log  = ::GridKit::Utilities::Logger;

    /// Read the fields shared by components with different port mappings.
    template <ModelData DataT>
    void readComponentData(const json& j, DataT& c, std::stringstream& error_context)
    {
      using RealT                = typename DataT::RealT;
      using IdxT                 = typename DataT::IdxT;
      using Parameters           = typename DataT::Parameters;
      using MonitorableVariables = typename DataT::MonitorableVariables;

      j.at("class").get_to(c.device_class);

      j.at("id").get_to(c.disambiguation_string);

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
        auto key = Utilities::enum_cast<Parameters>(raw_parameter.key());
        if (key.has_value())
        {
          // NOTE: this is necessary because it doesn't seem like nlohmann/json
          //       handles std::variant out of the box
          if (raw_parameter.value().is_string())
          {
            auto str                  = raw_parameter.value().template get<std::string>();
            c.parameters[key.value()] = raw_parameter.value().template get<std::string>();
          }
          else if (raw_parameter.value().is_boolean())
          {
            c.parameters[key.value()] = raw_parameter.value().template get<bool>();
          }
          else if (raw_parameter.value().is_number_float()
                   || (std::is_unsigned_v<IdxT> && raw_parameter.value().is_number_integer() && raw_parameter.value() < 0))
          {
            c.parameters[key.value()] = raw_parameter.value().template get<RealT>();
          }
          else if (raw_parameter.value().is_number_integer())
          {
            c.parameters[key.value()] = raw_parameter.value().template get<IdxT>();
          }
          else
          {
            Log::error() << "\n\tInvalid initial parameter value type: "
                         << "\"" << raw_parameter.key() << "\": "
                         << raw_parameter.value()
                         << " (typed as \"" << raw_parameter.value().type_name()
                         << "\")." << error_context.str() << std::endl;
            throw std::runtime_error("JSON parser failed");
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
          Log::error() << "\n\tUnknown parameter \"" << raw_parameter.key()
                       << "\"." << error_context.str() << std::endl;
          throw std::runtime_error("JSON parser failed");
        }
      }

      if (j.contains("mon"))
      {
        for (auto& raw_monitored_variable : j.at("mon"))
        {
          auto var_name  = raw_monitored_variable.get<std::string>();
          auto monitored = Utilities::enum_cast<MonitorableVariables>(var_name);
          if (monitored.has_value())
          {
            c.monitored_variables.insert(monitored.value());
          }
          else
          {
            Log::error() << "\n\tInvalid monitored variable: \"" << var_name
                         << "\" in \"mon\" list." << error_context.str()
                         << std::endl;
            throw std::runtime_error("JSON parser failed");
          }
        }
      }
    }

    /// JSON parser function for the `ComponentData` class and descendants
    template <ModelData DataT>
    void from_json(const json& j, DataT& c)
    {
      using IdxT          = typename DataT::IdxT;
      using Buses         = typename DataT::Buses;
      using SignalInputs  = typename DataT::SignalInputs;
      using SignalOutputs = typename DataT::SignalOutputs;

      std::stringstream error_context;
      readComponentData(j, c, error_context);

      // WARNING --- TEMPORARY --- : the C++ model data is
      // intentionally split into buses, signal inputs, and signal outputs.
      // This backward-compatible flat JSON "ports" parsing SHOULD NOT become
      // the supported design; it only avoids changing every tracked case in
      // this PR. The JSON schema should be split once the ingress changes are merged
      for (auto& raw_port : j.at("ports").items())
      {
        auto bus = Utilities::enum_cast<Buses>(raw_port.key());
        if (bus.has_value()
            && static_cast<size_t>(bus.value())
                   < Utilities::enum_size<Buses>())
        {
          raw_port.value().get_to(c.buses[bus.value()]);
          continue;
        }

        auto signal_input = Utilities::enum_cast<SignalInputs>(raw_port.key());
        if (signal_input.has_value()
            && static_cast<size_t>(signal_input.value())
                   < Utilities::enum_size<SignalInputs>())
        {
          c.signal_inputs[signal_input.value()] = readSignalId<IdxT>(raw_port.value());
          continue;
        }

        auto signal_output =
            Utilities::enum_cast<SignalOutputs>(raw_port.key());
        if (signal_output.has_value()
            && static_cast<size_t>(signal_output.value())
                   < Utilities::enum_size<SignalOutputs>())
        {
          c.signal_outputs[signal_output.value()] = readSignalId<IdxT>(raw_port.value());
          continue;
        }

        Log::error() << "\n\tInvalid port mapping: \"" << raw_port.key()
                     << "\" has no value." << error_context.str()
                     << std::endl;
        throw std::runtime_error("JSON parser failed");
      }
    }
  } // namespace PhasorDynamics
} // namespace GridKit
