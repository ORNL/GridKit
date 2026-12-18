/**
 * @file PllData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT phase-locked loops.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Inputs of a `Pll`
    enum class PllInputs : size_t
    {
      v, ///< Voltage that is tracked, phases a, b and c [V]
    };

    /// Outputs of a `Pll`, each of size 1
    enum class PllOutputs : size_t
    {
      omega, ///< Frequency [rad/s]
    };

    /// Parameters of a `Pll`
    enum class PllParameters : size_t
    {
      Kp, ///< Proportional gain [rad/(V s)]
      Ki, ///< Integral gain [rad/(V s^2)]
    };

    /// Internal variables of a `Pll`, each of size 1
    enum class PllInternalVariables : size_t
    {
      theta, ///< Angle [rad]
      x,     ///< Integrator state [rad/s]
    };

    enum class PllInitialValues : size_t
    {
      v,
      theta,
      omega,
    };

    /// Data of a `Pll`
    template <typename RealT, typename IdxT>
    struct PllData
    {
      using InitialValues = PllInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      using Parameters = PllParameters;

      RealT Kp{ZERO<RealT>};
      RealT Ki{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Kp, &PllData::Kp}, Parameter{Parameters::Ki, &PllData::Ki}};
    };

    /// Type of the manifest of a `Pll`
    using PllManifest = ComponentManifest<PllParameters, Utilities::EmptyEnum, PllInputs, PllOutputs, PllInternalVariables, PllInitialValues>;

    /// Units, symbols and descriptions of a `Pll`
    inline constexpr PllManifest PLL_MANIFEST{
        .class_name     = "Pll",
        .description    = "Synchronous-reference-frame phase-locked loop on a three-phase bus",
        .parameters     = {{
            {PllParameters::Kp, "rad/(V s)", "K_P", "Proportional gain"},
            {PllParameters::Ki, "rad/(V s^2)", "K_I", "Integral gain"},
        }},
        .buses          = {},
        .inputs         = {{
            {PllInputs::v, "Voltage that is tracked, phases a, b and c"},
        }},
        .outputs        = {{
            {PllOutputs::omega, "Frequency"},
        }},
        .variables      = {{
            {PllInternalVariables::theta, "rad", "Angle"},
            {PllInternalVariables::x, "rad/s", "Integrator state"},
        }},
        .initial_values = {{
            {PllInitialValues::v, "V", "Phase voltages"},
            {PllInitialValues::theta, "rad", "Angle"},
            {PllInitialValues::omega, "rad/s", "Angular frequency"},
        }},
    };

    static_assert(PLL_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
