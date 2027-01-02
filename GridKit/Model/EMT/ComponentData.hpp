/**
 * @file ComponentData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Data of EMT components.
 */

#pragma once

#include <cstddef>
#include <map>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#include <GridKit/Model/ComponentManifest.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::ComponentManifest;

    /// Identifies a device or bus of a case. Operating points use the ID alone.
    struct ComponentIdentity
    {
      std::string device_class;          ///< Name given by the manifest
      std::string disambiguation_string; ///< ID of the device or number of the bus

      /// Device class and ID for component lookups
      std::string label() const
      {
        return device_class + "_" + disambiguation_string;
      }
    };

    template <typename real_type, typename index_type>
    using ParameterValue = std::variant<std::string,
                                        bool,
                                        real_type,
                                        index_type,
                                        std::vector<real_type>,
                                        std::vector<index_type>,
                                        VectorFitData<real_type, index_type>>;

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
    struct ComponentData : ComponentIdentity
    {
      using RealT                = real_type;
      using IdxT                 = index_type;
      using Parameters           = parameters_type;
      using Buses                = buses_type;
      using SignalInputs         = signal_inputs_type;
      using SignalOutputs        = signal_outputs_type;
      using MonitorableVariables = monitorable_variables_type;
      using InitialValues        = initial_values_type;

      /// Mapping of parameters to parameter values
      std::map<Parameters, ParameterValue<RealT, IdxT>> parameters;

      /// Mapping of bus ports to buses
      std::map<Buses, PortData<IdxT>> buses;

      /// Mapping of signal inputs to signal identifiers
      std::map<SignalInputs, IdxT> signal_inputs;

      /// Mapping of signal outputs to signal identifiers
      std::map<SignalOutputs, IdxT> signal_outputs;
    };
  } // namespace EMT
} // namespace GridKit
