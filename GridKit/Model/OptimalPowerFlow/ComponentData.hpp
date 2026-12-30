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
              Utilities::SizedEnum parameters_type,
              Utilities::SizedEnum ports_type,
              Utilities::SizedEnum signal_inputs_type  = Utilities::EmptyEnum,
              Utilities::SizedEnum signal_outputs_type = Utilities::EmptyEnum>
    struct ComponentData
    {
      using RealT         = real_type;
      using IdxT          = index_type;
      using Parameters    = parameters_type;
      using Ports         = ports_type;
      using SignalInputs  = signal_inputs_type;
      using SignalOutputs = signal_outputs_type;

      std::string id;

      ParameterMap<Parameters, RealT, IdxT> parameters;

      std::map<Ports, IdxT>         ports;
      std::map<SignalInputs, IdxT>  signal_inputs;
      std::map<SignalOutputs, IdxT> signal_outputs;
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
