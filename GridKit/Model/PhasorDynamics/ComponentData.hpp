#pragma once

#include <array>
#include <cstddef>
#include <map>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#include <GridKit/Model/PhasorDynamics/DeviceData.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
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
    struct ComponentData;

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
      using Parameters           = parameters_type;
      using Buses                = buses_type;
      using SignalInputs         = inputs_type;
      using SignalOutputs        = outputs_type;
      using MonitorableVariables = monitors_type;
      using InitialValues        = initial_values_type;

      template <typename RealT, typename IdxT>
      using Data = ComponentData<RealT, IdxT, Parameters, Buses, SignalInputs, SignalOutputs, MonitorableVariables, InitialValues>;

      template <typename RealT, typename IdxT>
      auto view(const DeviceData<RealT, IdxT>& device) const
      {
        return typename Data<RealT, IdxT>::View(device, *this);
      }

    private:
      template <typename entry_type, typename enum_type>
      using TableT = std::array<entry_type, Utilities::enum_size<enum_type>()>;

    public:
      std::string_view                                                 class_name;
      std::string_view                                                 description;
      TableT<ParameterEntry<Parameters>, Parameters>                   parameters;
      TableT<PortEntry<Buses>, Buses>                                  buses;
      TableT<PortEntry<SignalInputs>, SignalInputs>                    inputs;
      TableT<PortEntry<SignalOutputs>, SignalOutputs>                  outputs;
      TableT<MonitorEntry<MonitorableVariables>, MonitorableVariables> monitors;
      TableT<InitialValueEntry<InitialValues>, InitialValues>          initial_values;

      /// True when the class and description are set and every table is complete, false otherwise
      consteval bool complete() const
      {
        return !class_name.empty() && !description.empty() && entriesComplete(parameters)
               && entriesComplete(buses) && entriesComplete(inputs)
               && entriesComplete(outputs) && entriesComplete(monitors)
               && entriesComplete(initial_values);
      }
    };

    /// Read one field by its model enum. Standalone data owns a typed map,
    /// while devices in a system store slots in manifest order.
    template <typename Key, typename Value>
    class FieldView
    {
    public:
      FieldView(const std::map<Key, Value>& values)
        : map_(&values)
      {
      }

      FieldView(const std::vector<std::optional<Value>>& values)
        : slots_(values)
      {
        if (slots_.size() != Utilities::enum_size<Key>())
        {
          throw std::invalid_argument("Device field count does not match its manifest");
        }
      }

      const Value* get(Key key) const
      {
        if (map_)
        {
          const auto it = map_->find(key);
          return it == map_->end() ? nullptr : &it->second;
        }
        const auto index = static_cast<size_t>(key);
        return index < slots_.size() && slots_[index] ? &*slots_[index] : nullptr;
      }

      bool contains(Key key) const
      {
        return get(key) != nullptr;
      }

      const Value& at(Key key) const
      {
        if (const auto* value = get(key))
        {
          return *value;
        }
        throw std::out_of_range("Missing device field");
      }

    private:
      const std::map<Key, Value>*           map_{nullptr};
      std::span<const std::optional<Value>> slots_;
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

      using DeviceT = DeviceData<RealT, IdxT>;
      using ValueT  = typename DeviceT::ValueT;

      /// Read-only constructor argument. The caller owns the fields until
      /// construction and port connection have finished.
      struct View
      {
        using RealT                = real_type;
        using IdxT                 = index_type;
        using Parameters           = parameters_enum;
        using Buses                = buses_enum;
        using SignalInputs         = signal_inputs_enum;
        using SignalOutputs        = signal_outputs_enum;
        using MonitorableVariables = monitorable_variables_enum;
        using InitialValues        = initial_values_enum;

        const std::string&               device_class;
        const std::string&               disambiguation_string;
        FieldView<Parameters, ValueT>    parameters;
        FieldView<Buses, IdxT>           buses;
        FieldView<SignalInputs, IdxT>    signal_inputs;
        FieldView<SignalOutputs, IdxT>   signal_outputs;
        FieldView<InitialValues, ValueT> initial_values;

        View(const ComponentData& data)
          : device_class(data.device_class),
            disambiguation_string(data.disambiguation_string),
            parameters(data.parameters),
            buses(data.buses),
            signal_inputs(data.signal_inputs),
            signal_outputs(data.signal_outputs),
            initial_values(data.initial_values),
            selected_(&data.monitored_variables)
        {
        }

        View(const DeviceT& data, const ComponentManifest<Parameters, Buses, SignalInputs, SignalOutputs, MonitorableVariables, InitialValues>& manifest)
          : device_class(data.device_class),
            disambiguation_string(data.disambiguation_string),
            parameters(data.parameters),
            buses(data.buses),
            signal_inputs(data.signal_inputs),
            signal_outputs(data.signal_outputs),
            initial_values(data.initial_values),
            monitors_(data.monitored_variables)
        {
          if (device_class != manifest.class_name)
          {
            throw std::invalid_argument("Device class does not match its manifest");
          }
          for (const auto index : monitors_)
          {
            if (index >= manifest.monitors.size())
            {
              throw std::invalid_argument("Invalid device monitor index");
            }
          }
        }

        std::vector<MonitorableVariables> selectedMonitors() const
        {
          if (selected_)
          {
            return {selected_->begin(), selected_->end()};
          }
          std::vector<MonitorableVariables> result;
          result.reserve(monitors_.size());
          for (const auto index : monitors_)
          {
            result.push_back(static_cast<MonitorableVariables>(index));
          }
          return result;
        }

      private:
        const std::set<MonitorableVariables>* selected_{nullptr};
        std::span<const size_t>               monitors_;
      };

      /// Class of device this is for
      std::string device_class;

      /// Mapping of parameters to parameter values
      std::map<Parameters, ValueT> parameters;

      /// Mapping of terminal attachments to bus identifiers
      std::map<Buses, IdxT> buses;

      /// Mapping of signal inputs to signal identifiers
      std::map<SignalInputs, IdxT> signal_inputs;

      /// Mapping of signal outputs to signal identifiers
      std::map<SignalOutputs, IdxT> signal_outputs;

      /// Set of variables being monitored
      std::set<MonitorableVariables> monitored_variables;

      /// Mapping of initial values to their values
      std::map<InitialValues, ValueT> initial_values;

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
