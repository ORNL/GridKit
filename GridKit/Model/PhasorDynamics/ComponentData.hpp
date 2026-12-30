#pragma once

#include <array>
#include <cstddef>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <type_traits>
#include <variant>

#include <GridKit/Model/ComponentManifest.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Model::ComponentManifest;
    using Model::entriesComplete;
    using Model::InitialValueEntry;
    using Model::MonitorEntry;
    using Model::ParameterEntry;
    using Model::PortEntry;

    /**
     * @brief Unified interface for `Component` data containers
     *
     * @tparam real_type  Real parameter data type
     * @tparam index_type Integer parameter data type
     */
    template <typename real_type,
              typename index_type,
              typename parameters_enum,
              typename buses_enum,
              typename signal_inputs_enum,
              typename signal_outputs_enum,
              typename monitorable_variables_enum,
              typename initial_values_enum>
      requires std::is_enum_v<parameters_enum>
               && std::is_enum_v<buses_enum>
               && std::is_enum_v<signal_inputs_enum>
               && std::is_enum_v<signal_outputs_enum>
               && std::is_enum_v<monitorable_variables_enum>
               && std::is_enum_v<initial_values_enum>
    struct ComponentData
    {
      /// Real value type
      using RealT = real_type;

      /// Index type
      using IdxT = index_type;

      /// Enumeration over parameters.
      using Parameters = parameters_enum;

      /// Enumeration over buses.
      using Buses = buses_enum;

      /// Enumeration over signal inputs.
      using SignalInputs = signal_inputs_enum;

      /// Enumeration over signal outputs.
      using SignalOutputs = signal_outputs_enum;

      /// Enumeration over monitorable variables.
      using MonitorableVariables = monitorable_variables_enum;

      /// Enumeration over initial values.
      using InitialValues = initial_values_enum;

      /// Class of device this is for
      std::string device_class;

      /// Mapping of parameters to parameter values
      std::map<Parameters, std::variant<std::string, bool, RealT, IdxT>> parameters;

      /// Mapping of terminal attachments to bus identifiers
      std::map<Buses, IdxT> buses;

      /// Mapping of signal inputs to signal identifiers
      std::map<SignalInputs, IdxT> signal_inputs;

      /// Mapping of signal outputs to signal identifiers
      std::map<SignalOutputs, IdxT> signal_outputs;

      /// Set of variables being monitored
      std::set<MonitorableVariables> monitored_variables;

      /// Mapping of initial values to their values
      std::map<InitialValues, std::variant<std::string, bool, RealT, IdxT>> initial_values;

      /// Disambiguation string for this device
      std::string disambiguation_string;

      /// Device class and disambiguation string (e.g. "Genrou_1"), for component lookups.
      /// Empty for data built in code with neither, which is not looked up.
      std::string label() const
      {
        std::string device_label;
        if (!device_class.empty() || !disambiguation_string.empty())
        {
          device_label = device_class + "_" + disambiguation_string;
        }
        return device_label;
      }
    };
  } // namespace PhasorDynamics
} // namespace GridKit
