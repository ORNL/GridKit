#pragma once

#include <sstream>
#include <stdexcept>

#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/String.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using json = nlohmann::json;
    using Log  = ::GridKit::Utilities::Logger;

    /// JSON parser function implementation for the `BusData` type
    ///
    /// See the `README.md` in `GridKit/Model/PhasorDynamics` for more information
    template <typename real_type, typename index_type>
    void from_json(const json& j, BusData<real_type, index_type>& bd)
    {
      using RealT    = real_type;
      using IdxT     = index_type;
      using BusDataT = BusData<RealT, IdxT>;

      j.at("name").get_to(bd.name);
      j.at("number").get_to(bd.bus_id);

      std::stringstream error_context;
      error_context << "\n\tSee bus number " << bd.bus_id
                    << " (\"name\": \"" << bd.name << "\") "
                    << "in the \"buses\" list of your JSON file.";

      if (!Utilities::isValidIdentifier(bd.name))
      {
        Log::error()
            << "\n\tBus name may contain only ASCII letters, digits, "
               "spaces, '_', '.' and '-'."
            << error_context.str() << std::endl;
        throw std::runtime_error("JSON parser failed");
      }

      if (j.contains("init"))
      {
        Log::error() << "\n\tBus \"init\" is no longer supported. Move Vr and Vi "
                        "to the state file's \"buses\" entry for this bus."
                     << error_context.str() << std::endl;
        throw std::runtime_error("JSON parser failed");
      }

      auto string_class = j.at("class").get<std::string>();
      if (string_class == "Bus")
      {
        bd.bus_type = BusDataT::BusType::DEFAULT;
      }
      else if (string_class == "BusInfinite")
      {
        bd.bus_type = BusDataT::BusType::SLACK;
      }
      else if (string_class == "SignalVoltageIn")
      {
        bd.bus_type = BusData<RealT, IdxT>::BusType::SIGNAL_VOLTAGE_IN;
      }
      else if (string_class == "SignalVoltageOut")
      {
        bd.bus_type = BusData<RealT, IdxT>::BusType::SIGNAL_VOLTAGE_OUT;
      }
      else
      {
        Log::error() << "\n\tInvalid bus class: \"" << string_class << "\"."
                     << error_context.str() << std::endl;
        throw std::runtime_error("JSON parser failed");
      }

      using Parameters = typename BusData<RealT, IdxT>::Parameters;
      for (auto& raw_parameter : j.at("params").items())
      {
        auto key = Utilities::enum_cast<Parameters>(raw_parameter.key());
        if (key.has_value())
        {
          // NOTE: this is necessary because it doesn't seem like nlohmann/json
          //       handles std::variant out of the box
          if (raw_parameter.value().is_boolean())
          {
            bd.parameters[key.value()] = raw_parameter.value().template get<bool>();
          }
          else if (raw_parameter.value().is_number_float())
          {
            bd.parameters[key.value()] = raw_parameter.value().template get<RealT>();
          }
          else if (raw_parameter.value().is_number_integer())
          {
            bd.parameters[key.value()] = raw_parameter.value().template get<IdxT>();
          }
          else
          {
            Log::error() << "\n\tInvalid bus parameter value type: "
                         << "\"" << raw_parameter.key() << "\": "
                         << raw_parameter.value()
                         << " (typed as \"" << raw_parameter.value().type_name()
                         << "\")." << error_context.str() << std::endl;
            throw std::runtime_error("JSON parser failed");
          }
        }
        else
        {
          Log::error() << "\n\tBus parameter \"" << raw_parameter.key()
                       << "\" has no value." << error_context.str()
                       << std::endl;
        }
      }

      using SignalInputs = typename BusData<RealT, IdxT>::SignalInputs;
      if (j.contains("ports_in"))
      {
        for (auto& raw_input : j.at("ports_in").items())
        {
          auto input = Utilities::enum_cast<SignalInputs>(raw_input.key());
          if (input.has_value()
              && static_cast<size_t>(input.value())
                     < Utilities::enum_size<SignalInputs>())
          {
            raw_input.value().get_to(bd.signal_inputs[input.value()]);
          }
        }
      }

      using SignalOutputs = typename BusData<RealT, IdxT>::SignalOutputs;
      if (j.contains("ports_out"))
      {
        for (auto& raw_output : j.at("ports_out").items())
        {
          auto output = Utilities::enum_cast<SignalOutputs>(raw_output.key());
          if (output.has_value()
              && static_cast<size_t>(output.value())
                     < Utilities::enum_size<SignalOutputs>())
          {
            raw_output.value().get_to(bd.signal_outputs[output.value()]);
          }
        }
      }
    }
  } // namespace PhasorDynamics
} // namespace GridKit
