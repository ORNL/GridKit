/**
 * @file ComponentData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Data of EMT components.
 */

#pragma once

#include <cmath>
#include <cstddef>
#include <format>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#include <GridKit/Model/ComponentManifest.hpp>
#include <GridKit/Model/EMT/InitialValue.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitData.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::ComponentManifest;

    template <typename real_type, typename index_type>
    using ParameterValue = std::variant<std::string,
                                        bool,
                                        real_type,
                                        index_type,
                                        std::vector<real_type>,
                                        std::vector<index_type>,
                                        Matrix<real_type>,
                                        VectorFitData<real_type, index_type>,
                                        std::vector<VectorFitData<real_type, index_type>>>;

    /// Bus number and optional phase selection in terminal order.
    template <typename index_type>
    struct PortData
    {
      index_type              number{0};
      std::vector<index_type> phases; ///< From 1, empty for the whole bus
    };

    /**
     * @brief Unified interface for `Component` data containers
     *
     * @tparam real_type  Real parameter data type
     * @tparam index_type Integer parameter data type
     */
    template <typename real_type,
              typename index_type,
              typename parameters_type,
              typename buses_type,
              typename signal_inputs_type,
              typename signal_outputs_type,
              typename monitorable_variables_type,
              typename initial_values_type>
      requires std::is_enum_v<parameters_type>
               && std::is_enum_v<buses_type>
               && std::is_enum_v<signal_inputs_type>
               && std::is_enum_v<signal_outputs_type>
               && std::is_enum_v<monitorable_variables_type>
               && std::is_enum_v<initial_values_type>
    struct ComponentData
    {
      using RealT                = real_type;
      using IdxT                 = index_type;
      using Parameters           = parameters_type;
      using Buses                = buses_type;
      using SignalInputs         = signal_inputs_type;
      using SignalOutputs        = signal_outputs_type;
      using MonitorableVariables = monitorable_variables_type;
      using InitialValues        = initial_values_type;

      /// Class of device this is for
      std::string device_class;

      /// Mapping of parameters to parameter values
      std::map<Parameters, ParameterValue<RealT, IdxT>> parameters;

      /// Mapping of bus ports to buses
      std::map<Buses, PortData<IdxT>> buses;

      /// Mapping of signal inputs to signal identifiers
      std::map<SignalInputs, IdxT> signal_inputs;

      /// Mapping of signal outputs to signal identifiers
      std::map<SignalOutputs, IdxT> signal_outputs;

      /// Set of variables being monitored
      std::set<MonitorableVariables> monitored_variables;

      /// Mapping of initial values to their values, empty before a state is applied
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      /// Disambiguation string for this device
      std::string disambiguation_string;

      /// Device class and disambiguation string (e.g. "LoadZ_LD1"), for component lookups
      std::string label() const
      {
        return device_class + "_" + disambiguation_string;
      }
    };

    /// Initial value `key` of `data`, which must have `size` entries
    template <typename data_type>
    const auto& requireInitialValue(const data_type&                  data,
                                    typename data_type::InitialValues key,
                                    size_t                            size)
    {
      const auto entry = data.initial_values.find(key);
      if (entry == data.initial_values.end() || entry->second.values.size() != size)
      {
        throw std::invalid_argument(
            std::format("{}: initial value '{}' needs {} entries",
                        data.label(),
                        Utilities::enum_name(key),
                        size));
      }
      return entry->second;
    }

    /// A vector of real constants, such as a command on the d and q axes.
    template <typename data_type>
    const auto& requireInitialReals(const data_type& data, typename data_type::InitialValues key, size_t size)
    {
      using RealT       = typename data_type::RealT;
      const auto& value = requireInitialValue(data, key, size);
      for (const auto& [real, imag] : value.values)
      {
        if (value.omega != ZERO<RealT> || imag != ZERO<RealT> || !std::isfinite(real))
        {
          throw std::invalid_argument(
              std::format("{}: initial value '{}' must contain finite real constants",
                          data.label(),
                          Utilities::enum_name(key)));
        }
      }
      return value;
    }

    /**
     * @brief Read a real scalar supplied as an EMT initial value.
     * @tparam data_type EMT model data.
     * @param[in] data Device data containing the applied state.
     * @param[in] key Initial value to read.
     * @return The supplied scalar.
     * @throws std::invalid_argument for a missing, nonfinite or nonscalar value.
     */
    template <typename data_type>
    auto requireInitialReal(const data_type& data, typename data_type::InitialValues key)
    {
      return requireInitialReals(data, key, 1).values.front()[0];
    }
  } // namespace EMT
} // namespace GridKit
