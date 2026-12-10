/**
 * @file ComponentData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Data of EMT components.
 */

#pragma once

#include <array>
#include <string_view>
#include <tuple>
#include <vector>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/ComponentManifest.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameter `key` of the model data, and its member
    template <typename KeyT, typename DataT, typename MemberT>
    struct Parameter
    {
      KeyT    key;
      MemberT DataT::* member;
    };

    /// Clang 16 has no aggregate deduction
    template <typename KeyT, typename DataT, typename MemberT>
    Parameter(KeyT, MemberT DataT::*) -> Parameter<KeyT, DataT, MemberT>;

    template <typename T>
    using Matrix = std::vector<std::vector<T>>;

    /// Real and imaginary parts
    template <typename RealT>
    using Pair = std::array<RealT, 2>;

    /// Units, symbols and descriptions of the parameters, buses, inputs, outputs and internal variables of a model
    template <Utilities::SizedEnum parameters_type,
              Utilities::SizedEnum buses_type,
              Utilities::SizedEnum inputs_type,
              Utilities::SizedEnum outputs_type,
              Utilities::SizedEnum variables_type>
    struct ComponentManifest
    {
    private:
      using ParametersT = parameters_type;
      using BusesT      = buses_type;
      using InputsT     = inputs_type;
      using OutputsT    = outputs_type;
      using VariablesT  = variables_type;

      template <typename entry_type, typename enum_type>
      using TableT = std::array<entry_type, Utilities::enum_size<enum_type>()>;

    public:
      std::string_view                                        class_name;
      std::string_view                                        description;
      TableT<Model::ParameterEntry<ParametersT>, ParametersT> parameters;
      TableT<Model::PortEntry<BusesT>, BusesT>                buses;
      TableT<Model::PortEntry<InputsT>, InputsT>              inputs;
      TableT<Model::PortEntry<OutputsT>, OutputsT>            outputs;
      TableT<Model::MonitorEntry<VariablesT>, VariablesT>     variables;

      /// True when the class and description are set and every table is complete, false otherwise
      consteval bool complete() const
      {
        return !class_name.empty() && !description.empty() && Model::entriesComplete(parameters)
               && Model::entriesComplete(buses) && Model::entriesComplete(inputs)
               && Model::entriesComplete(outputs) && Model::entriesComplete(variables);
      }
    };
  } // namespace EMT
} // namespace GridKit
