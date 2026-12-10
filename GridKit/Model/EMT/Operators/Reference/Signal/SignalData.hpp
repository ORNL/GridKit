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
      N,        ///< \f$N\f$ Number of signals
      constant, ///< \f$\mathrm{constant}\f$ Whether the signals are constant
    };

    /// Internal variables of a `Signal`, each of size N
    enum class SignalInternalVariables : size_t
    {
      s, ///< \f$\mathbf{s}\f$ Signal
    };

    /// Data of a `Signal`
    template <typename RealT, typename IdxT>
    struct SignalData
    {
      using Parameters = SignalParameters;

      IdxT N{0};
      bool constant{false};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &SignalData::N}, Parameter{Parameters::constant, &SignalData::constant}};
    };

    /// Type of the manifest of a `Signal`
    using SignalManifest = ComponentManifest<SignalParameters, Utilities::EmptyEnum, Utilities::EmptyEnum, Utilities::EmptyEnum, SignalInternalVariables>;

    /// Units, symbols and descriptions of a `Signal`
    inline constexpr SignalManifest SIGNAL_MANIFEST{
        .class_name  = "Signal",
        .description = "N signals, constant or following an output",
        .parameters  = {{
            {SignalParameters::N, "-", "N", "Number of signals"},
            {SignalParameters::constant, "-", "\\mathrm{constant}", "Whether the signals are constant"},
        }},
        .buses       = {},
        .inputs      = {},
        .outputs     = {},
        .variables   = {{
            {SignalInternalVariables::s, "[s]", "Signal"},
        }},
    };

    static_assert(SIGNAL_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
