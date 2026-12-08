#pragma once

#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <variant>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Case data of one device, keyed by the names in its model's manifest
     *
     * Mirrors `ComponentData` with names in place of enumerations, so system
     * data holds devices of any registered class.
     *
     * @tparam real_type  Real parameter data type
     * @tparam index_type Integer parameter data type
     */
    template <typename real_type = double, typename index_type = size_t>
    struct DeviceData
    {
      using RealT = real_type;
      using IdxT  = index_type;
      using Value = std::variant<std::string, bool, RealT, IdxT>;

      /// Class of device this is for
      std::string device_class;

      /// Disambiguation string for this device
      std::string disambiguation_string;

      /// Mapping of parameter names to parameter values
      std::map<std::string, Value, std::less<>> parameters;

      /// Mapping of terminal names to bus identifiers
      std::map<std::string, IdxT, std::less<>> buses;

      /// Mapping of signal input names to signal identifiers
      std::map<std::string, IdxT, std::less<>> signal_inputs;

      /// Mapping of signal output names to signal identifiers
      std::map<std::string, IdxT, std::less<>> signal_outputs;

      /// Names of the variables being monitored
      std::set<std::string, std::less<>> monitored_variables;

      /// Mapping of initial value names to their values
      std::map<std::string, Value, std::less<>> initial_values;

      /// Device class and disambiguation string (e.g. "Genrou_1"), for component lookups.
      /// Empty for a device built in code without an ID, which is not looked up.
      std::string label() const
      {
        std::string device_label;
        if (!disambiguation_string.empty())
        {
          device_label = device_class + "_" + disambiguation_string;
        }
        return device_label;
      }

      bool operator==(const DeviceData&) const = default;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
