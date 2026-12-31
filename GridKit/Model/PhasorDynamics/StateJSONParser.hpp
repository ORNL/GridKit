#pragma once

#include <charconv>
#include <stdexcept>

#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/StateData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Read one operating point without modifying a case or a live system.
    template <typename RealT, typename IdxT>
    void from_json(const nlohmann::json& input, StateData<RealT, IdxT>& state)
    {
      using json = nlohmann::json;
      StateData<RealT, IdxT> result;
      for (const auto& [key, values] : input.at("buses").get_ref<const json::object_t&>())
      {
        IdxT id{};
        const auto [ptr, error] = std::from_chars(key.data(), key.data() + key.size(), id);
        if (error != std::errc{} || ptr != key.data() + key.size() || result.buses.contains(id))
        {
          throw std::invalid_argument("Invalid or repeated state bus number: " + key);
        }
        if (!values.at("Vr").is_number() || !values.at("Vi").is_number())
        {
          throw std::invalid_argument("Expected numeric Vr and Vi for bus " + key);
        }
        result.buses[id] = {values.at("Vr").template get<RealT>(), values.at("Vi").template get<RealT>()};
      }

      for (const auto& [id, values] : input.at("devices").get_ref<const json::object_t&>())
      {
        auto& device = result.devices[id];
        for (const auto& [name, value] : values.template get_ref<const json::object_t&>())
        {
          if (value.is_boolean())
          {
            device[name] = value.template get<bool>();
          }
          else
          {
            device[name] = value.template get<RealT>();
          }
        }
      }
      state = std::move(result);
    }
  } // namespace PhasorDynamics
} // namespace GridKit
