#pragma once

#include <stdexcept>
#include <utility>

#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using json = nlohmann::json;

    template <typename IdxT>
    IdxT readSignalId(const json& value)
    {
      if (!value.is_number_integer() || (!value.is_number_unsigned() && value < 0)
          || !std::in_range<IdxT>(value.get<json::number_unsigned_t>()))
      {
        throw std::runtime_error("Invalid signal ID: " + value.dump());
      }
      return value.get<IdxT>();
    }

    /// JSON parser function implementation for the `SignalNodeData` type
    ///
    /// See the `README.md` in `GridKit/Model/PhasorDynamics` for more information
    template <typename RealT, typename IdxT>
    void from_json(const json& j, SignalNodeData<RealT, IdxT>& sd)
    {
      j.at("name").get_to(sd.name);
      sd.signal_id = readSignalId<IdxT>(j.at("signal_id"));
    }
  } // namespace PhasorDynamics
} // namespace GridKit
