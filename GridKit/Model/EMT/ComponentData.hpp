/**
 * @file ComponentData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Data of EMT components.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <map>
#include <span>
#include <stdexcept>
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

    template <typename RealT>
    inline constexpr RealT INITIAL_STATE_TOLERANCE = static_cast<RealT>(1e-9);

    /// Constant values (omega = 0) or peak phasors at the initial time.
    template <typename RealT>
    struct InitialValue
    {
      RealT                            omega{ZERO<RealT>}; ///< Angular frequency [rad/s]
      std::vector<std::complex<RealT>> values;

      int initialize(std::span<RealT> y, std::span<RealT> yp) const
      {
        if (values.size() != y.size() || values.size() != yp.size())
        {
          return 1;
        }
        for (size_t entry = 0; entry < values.size(); ++entry)
        {
          y[entry]  = values[entry].real();
          yp[entry] = -omega * values[entry].imag();
          if (!std::isfinite(y[entry]) || !std::isfinite(yp[entry]))
          {
            return 1;
          }
        }
        return 0;
      }

      bool matches(const InitialValue& other) const
      {
        if (values.size() != other.values.size())
        {
          return false;
        }
        for (size_t entry = 0; entry < values.size(); ++entry)
        {
          const RealT scale = std::max({ONE<RealT>, std::abs(values[entry]), std::abs(other.values[entry])});
          const RealT error = omega == other.omega ? std::abs(values[entry] - other.values[entry])
                                                   : std::max(std::abs(values[entry]), std::abs(other.values[entry]));
          if (!std::isfinite(scale) || !(error <= INITIAL_STATE_TOLERANCE<RealT> * scale))
          {
            return false;
          }
        }
        return true;
      }
    };

    /// Require the declared number of entries for each initial value.
    template <typename DataT>
    const auto& requireInitialValue(const DataT& data, typename DataT::InitialValues key, size_t size)
    {
      const auto entry = data.initial_values.find(key);
      if (entry == data.initial_values.end() || entry->second.values.size() != size)
      {
        throw std::invalid_argument(std::format("Initial value '{}' needs {} entries", Utilities::enum_name(key), size));
      }
      return entry->second;
    }

    template <typename DataT>
    auto requireInitialScalar(const DataT& data, typename DataT::InitialValues key)
    {
      const auto& value = requireInitialValue(data, key, 1);
      if (value.omega != 0)
      {
        throw std::invalid_argument(std::format("Initial value '{}' requires a number", Utilities::enum_name(key)));
      }
      return value.values.front().real();
    }

    /// Units, symbols and descriptions of a model
    template <Utilities::SizedEnum parameters_type,
              Utilities::SizedEnum buses_type,
              Utilities::SizedEnum inputs_type,
              Utilities::SizedEnum outputs_type,
              Utilities::SizedEnum variables_type,
              Utilities::SizedEnum initial_values_type>
    struct ComponentManifest
    {
    private:
      using ParametersT    = parameters_type;
      using BusesT         = buses_type;
      using InputsT        = inputs_type;
      using OutputsT       = outputs_type;
      using VariablesT     = variables_type;
      using InitialValuesT = initial_values_type;

      template <typename entry_type, typename enum_type>
      using TableT = std::array<entry_type, Utilities::enum_size<enum_type>()>;

    public:
      std::string_view                                                 class_name;
      std::string_view                                                 description;
      TableT<Model::ParameterEntry<ParametersT>, ParametersT>          parameters;
      TableT<Model::PortEntry<BusesT>, BusesT>                         buses;
      TableT<Model::PortEntry<InputsT>, InputsT>                       inputs;
      TableT<Model::PortEntry<OutputsT>, OutputsT>                     outputs;
      TableT<Model::MonitorEntry<VariablesT>, VariablesT>              variables;
      TableT<Model::InitialValueEntry<InitialValuesT>, InitialValuesT> initial_values;

      /// True when the class and description are set and every table is complete, false otherwise
      consteval bool complete() const
      {
        return !class_name.empty() && !description.empty() && Model::entriesComplete(parameters)
               && Model::entriesComplete(buses) && Model::entriesComplete(inputs)
               && Model::entriesComplete(outputs) && Model::entriesComplete(variables)
               && Model::entriesComplete(initial_values);
      }
    };
  } // namespace EMT
} // namespace GridKit
