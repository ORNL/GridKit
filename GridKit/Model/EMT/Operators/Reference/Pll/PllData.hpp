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
      v, ///< \f$\mathbf{v}\f$ Voltage that is tracked, phases a, b and c [V]
    };

    /// Outputs of a `Pll`, each of size 1
    enum class PllOutputs : size_t
    {
      omega, ///< \f$\omega\f$ Frequency [rad/s]
    };

    /// Parameters of a `Pll`
    enum class PllParameters : size_t
    {
      Kp, ///< \f$K_P\f$ Proportional gain [rad/(V s)]
      Ki, ///< \f$K_I\f$ Integral gain [rad/(V s^2)]
    };

    /// Internal variables of a `Pll`, each of size 1
    enum class PllInternalVariables : size_t
    {
      theta, ///< \f$\theta\f$ Angle [rad]
      x,     ///< \f$x\f$ Integrator state [rad/s]
    };

    /// Data of a `Pll`
    template <typename RealT, typename IdxT>
    struct PllData
    {
      using Parameters = PllParameters;

      RealT Kp{ZERO<RealT>};
      RealT Ki{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Kp, &PllData::Kp}, Parameter{Parameters::Ki, &PllData::Ki}};
    };

    /// Type of the manifest of a `Pll`
    using PllManifest = ComponentManifest<PllParameters, Utilities::EmptyEnum, PllInputs, PllOutputs, PllInternalVariables>;

    /// Units, symbols and descriptions of a `Pll`
    inline constexpr PllManifest PLL_MANIFEST{
        .class_name  = "Pll",
        .description = "Synchronous-reference-frame phase-locked loop on a three-phase bus",
        .parameters  = {{
            {PllParameters::Kp, "rad/(V s)", "K_P", "Proportional gain"},
            {PllParameters::Ki, "rad/(V s^2)", "K_I", "Integral gain"},
        }},
        .buses       = {},
        .inputs      = {{
            {PllInputs::v, "Voltage that is tracked, phases a, b and c"},
        }},
        .outputs     = {{
            {PllOutputs::omega, "Frequency"},
        }},
        .variables   = {{
            {PllInternalVariables::theta, "rad", "Angle"},
            {PllInternalVariables::x, "rad/s", "Integrator state"},
        }},
    };

    static_assert(PLL_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
