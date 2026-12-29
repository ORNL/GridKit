#pragma once

#include <stdexcept>

#include <nlohmann/json.hpp>

#include <GridKit/Model/Signals/SignalConnector/SignalConnectorData.hpp>

namespace GridKit
{
  namespace Signals
  {
    using json = nlohmann::json;

    /// JSON parser function implementation for the `BusData` type
    ///
    /// See the `README.md` in `GridKit/Model/PhasorDynamics` for more information
    template <typename real_type, typename index_type>
    void from_json(const json& j, SignalConnectorData<real_type, index_type>& sd)
    {
      j.at("name").get_to(sd.name);
      j.at("signal_id").get_to(sd.signal_id);
    }
  } // namespace Signals
} // namespace GridKit
