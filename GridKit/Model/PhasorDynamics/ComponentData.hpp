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

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Absolute tolerance for supplied boundary values and steady-state residuals.
    template <typename RealT>
    inline constexpr RealT INITIAL_STATE_TOLERANCE = static_cast<RealT>(1e-9);

    /// Manifest entry describing one parameter
    template <Utilities::SizedEnum enum_type>
    struct ParameterEntry
    {
    private:
      using EnumT = enum_type;

    public:
      EnumT            key;
      std::string_view units;
      std::string_view symbol;
      std::string_view description;

      constexpr std::string_view name() const
      {
        return Utilities::enum_name(key);
      }
    };

    /// Manifest entry describing one bus or signal port
    template <Utilities::SizedEnum enum_type>
    struct PortEntry
    {
    private:
      using EnumT = enum_type;

    public:
      EnumT            key;
      std::string_view description;

      constexpr std::string_view name() const
      {
        return Utilities::enum_name(key);
      }
    };

    /// Manifest entry describing one monitored variable
    template <Utilities::SizedEnum enum_type>
    struct MonitorEntry
    {
    private:
      using EnumT = enum_type;

    public:
      EnumT            key;
      std::string_view units;
      std::string_view description;

      constexpr std::string_view name() const
      {
        return Utilities::enum_name(key);
      }
    };

    /// Manifest entry describing one initial value
    template <Utilities::SizedEnum enum_type>
    struct InitialValueEntry
    {
    private:
      using EnumT = enum_type;

    public:
      EnumT            key;
      std::string_view units;
      std::string_view description;

      constexpr std::string_view name() const
      {
        return Utilities::enum_name(key);
      }
    };

    /// True when every enumeration value has a described entry in enumeration order, false otherwise
    template <typename entry_type, std::size_t N>
    consteval bool entriesComplete(const std::array<entry_type, N>& entries)
    {
      for (std::size_t i = 0; i < N; ++i)
      {
        const auto& entry = entries[i];
        if (static_cast<std::size_t>(entry.key) != i || entry.description.empty())
        {
          return false;
        }
      }
      return true;
    }

    /// Metadata for component constituents.
    ///
    /// Specifies units, symbols, and descriptions for parameters, buses, inputs, outputs, monitors, and initial values.
    template <Utilities::SizedEnum parameters_type,
              Utilities::SizedEnum buses_type,
              Utilities::SizedEnum inputs_type,
              Utilities::SizedEnum outputs_type,
              Utilities::SizedEnum monitors_type,
              Utilities::SizedEnum initial_values_type>
    struct ComponentManifest
    {
    private:
      using ParametersT    = parameters_type;
      using BusesT         = buses_type;
      using InputsT        = inputs_type;
      using OutputsT       = outputs_type;
      using MonitorsT      = monitors_type;
      using InitialValuesT = initial_values_type;

      template <typename entry_type, typename enum_type>
      using TableT = std::array<entry_type, Utilities::enum_size<enum_type>()>;

    public:
      std::string_view                                          class_name;
      std::string_view                                          description;
      TableT<ParameterEntry<ParametersT>, ParametersT>          parameters;
      TableT<PortEntry<BusesT>, BusesT>                         buses;
      TableT<PortEntry<InputsT>, InputsT>                       inputs;
      TableT<PortEntry<OutputsT>, OutputsT>                     outputs;
      TableT<MonitorEntry<MonitorsT>, MonitorsT>                monitors;
      TableT<InitialValueEntry<InitialValuesT>, InitialValuesT> initial_values;

      /// True when the class and description are set and every table is complete, false otherwise
      consteval bool complete() const
      {
        const auto represented = [](const auto& ports)
        {
          for (const auto& port : ports)
          {
            if (!Utilities::enum_cast<InitialValuesT>(port.name()))
            {
              return false;
            }
          }
          return true;
        };
        return represented(inputs) && represented(outputs)
               && !class_name.empty() && !description.empty() && entriesComplete(parameters)
               && entriesComplete(buses) && entriesComplete(inputs)
               && entriesComplete(outputs) && entriesComplete(monitors)
               && entriesComplete(initial_values);
      }
    };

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

      /// Out-of-service injections are omitted. Branches remain available for reclosing.
      bool active() const
      {
        if constexpr (requires { InitialValues::in_service; InitialValues::ir; })
        {
          const Model::InitialValueReader values(*this, device_class.c_str());
          if (!values.readBool(InitialValues::in_service).value_or(true))
          {
            if (values.requireReal(InitialValues::ir) != ZERO<RealT>
                || values.requireReal(InitialValues::ii) != ZERO<RealT>)
            {
              throw std::invalid_argument(label() + ": out-of-service injection must have zero current");
            }
            return false;
          }
        }
        return true;
      }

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
