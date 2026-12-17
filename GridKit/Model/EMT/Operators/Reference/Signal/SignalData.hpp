/**
 * @file SignalData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT signals.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `Signal`
    enum class SignalParameters : size_t
    {
      N,        ///< Number of signals
      constant, ///< Whether the signals are constant
    };

    /// Internal variables of a `Signal`
    enum class SignalInternalVariables : size_t
    {
      s, ///< Signal values
    };

    /// Initial values of a `Signal`
    enum class SignalInitialValues : size_t
    {
      s, ///< Signal
    };

    /// Data of a `Signal`
    template <typename RealT, typename IdxT>
    struct SignalData
    {
      using Parameters    = SignalParameters;
      using InitialValues = SignalInitialValues;

      IdxT N{0};
      bool constant{false};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &SignalData::N}, Parameter{Parameters::constant, &SignalData::constant}};
    };

    /// Type of the manifest of a `Signal`
    using SignalManifest = ComponentManifest<SignalParameters, Utilities::EmptyEnum, Utilities::EmptyEnum, Utilities::EmptyEnum, SignalInternalVariables, SignalInitialValues>;

    /// Units, symbols and descriptions of a `Signal`
    inline constexpr SignalManifest SIGNAL_MANIFEST{
        .class_name     = "Signal",
        .description    = "Signals that hold constant values or follow outputs",
        .parameters     = {{
            {SignalParameters::N, "-", "N", "Number of signals"},
            {SignalParameters::constant, "-", "\\mathrm{constant}", "Whether the signals are constant"},
        }},
        .buses          = {},
        .inputs         = {},
        .outputs        = {},
        .variables      = {{
            {SignalInternalVariables::s, "[s]", "Signal"},
        }},
        .initial_values = {{
            {SignalInitialValues::s, "[s]", "Signal"},
        }},
    };

    static_assert(SIGNAL_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
