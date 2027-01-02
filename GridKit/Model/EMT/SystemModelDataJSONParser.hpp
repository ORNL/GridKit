/**
 * @file SystemModelDataJSONParser.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief JSON parsing of EMT cases.
 */

#pragma once

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/ComponentDataJSONParser.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorDataJSONParser.hpp>

namespace GridKit
{
  namespace EMT
  {
    using json = nlohmann::json;

    /// JSON parser function implementation for the `SystemModelData` type
    ///
    /// See `INPUT_FORMAT.md` for more information
    template <typename real_type, typename index_type>
    void from_json(const json& j, SystemModelData<real_type, index_type>& sm)
    {
      const auto& params = j.at("params");
      params.at("freq_base").get_to(sm.freq_base);
      params.at("va_base").get_to(sm.va_base);

      j.at("buses").get_to(sm.bus);
      j.at("devices").get_to(sm.device);
      if (j.contains("signals"))
      {
        j.at("signals").get_to(sm.signals);
      }
      sm.checkConnections();
    }
  } // namespace EMT
} // namespace GridKit
