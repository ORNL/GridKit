/**
 * @file ComponentData.hpp
 * @brief Data of optimal power flow components.
 */

#pragma once

#include <map>
#include <string>
#include <variant>

#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Value of each parameter, typed as in the input file
    template <typename Parameters, typename RealT, typename IdxT>
    using ParameterMap = std::map<Parameters, std::variant<std::string, bool, RealT, IdxT>>;

    /// Data of a device: its `id`, its parameter values, the bus at each bus
    /// port, and the signal at each connected signal input and output
    template <typename real_type,
              typename index_type,
              Utilities::SizedEnum parameters_enum,
              Utilities::SizedEnum buses_enum,
              Utilities::SizedEnum signal_inputs_enum,
              Utilities::SizedEnum signal_outputs_enum>
    struct ComponentData
    {
      using RealT         = real_type;
      using IdxT          = index_type;
      using Parameters    = parameters_enum;
      using Buses         = buses_enum;
      using SignalInputs  = signal_inputs_enum;
      using SignalOutputs = signal_outputs_enum;

      std::string id;

      ParameterMap<Parameters, RealT, IdxT> parameters;

      std::map<Buses, IdxT>         buses;
      std::map<SignalInputs, IdxT>  signal_inputs;
      std::map<SignalOutputs, IdxT> signal_outputs;
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
