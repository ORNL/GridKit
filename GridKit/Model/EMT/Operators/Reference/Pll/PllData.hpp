/**
 * @file PllData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT phase-locked loops.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `Pll`
    enum class PllParameters : size_t
    {
      Kp, ///< Proportional gain [rad/(V s)]
      Ki, ///< Integral gain [rad/(V s^2)]
    };

    /// Buses of a `Pll`
    enum class PllBuses : size_t
    {
      bus, ///< Bus whose voltage is tracked
    };

    /// Signal inputs of a `Pll`
    enum class PllSignalInputs : size_t
    {
    };

    /// Signal outputs of a `Pll`
    enum class PllSignalOutputs : size_t
    {
      theta, ///< Angle [rad]
      omega, ///< Frequency [rad/s]
    };

    /// Monitorable variables of a `Pll`
    enum class PllMonitorableVariables : size_t
    {
      theta, ///< Angle [rad]
      x,     ///< Integrator state [rad/s]
      omega, ///< Frequency [rad/s]
    };

    /// Initial values of a `Pll`
    enum class PllInitialValues : size_t
    {
      theta, ///< Angle
      omega, ///< Frequency
    };

    /// Contains modeling data for a `Pll`
    template <typename real_type, typename index_type>
    using PllData =
        ComponentData<real_type,
                      index_type,
                      PllParameters,
                      PllBuses,
                      PllSignalInputs,
                      PllSignalOutputs,
                      PllMonitorableVariables,
                      PllInitialValues>;

    /// Type of the manifest of a `Pll`
    using PllManifest = ComponentManifest<PllParameters,
                                          PllBuses,
                                          PllSignalInputs,
                                          PllSignalOutputs,
                                          PllMonitorableVariables,
                                          PllInitialValues>;

    /// Units, symbols and descriptions of a `Pll`
    inline constexpr PllManifest PLL_MANIFEST{
        .class_name     = "Pll",
        .description    = "Synchronous-reference-frame phase-locked loop on a three-phase bus",
        .parameters     = {{
            {PllParameters::Kp, "rad/(V s)", "K_P", "Proportional gain"},
            {PllParameters::Ki, "rad/(V s^2)", "K_I", "Integral gain"},
        }},
        .buses          = {{
            {PllBuses::bus, "Bus whose voltage is tracked"},
        }},
        .inputs         = {},
        .outputs        = {{
            {PllSignalOutputs::theta, "Angle"},
            {PllSignalOutputs::omega, "Frequency"},
        }},
        .monitors       = {{
            {PllMonitorableVariables::theta, "rad", "Angle"},
            {PllMonitorableVariables::x, "rad/s", "Integrator state"},
            {PllMonitorableVariables::omega, "rad/s", "Frequency"},
        }},
        .initial_values = {{
            {PllInitialValues::theta, "rad", "Angle"},
            {PllInitialValues::omega, "rad/s", "Frequency"},
        }},
    };

    static_assert(PLL_MANIFEST.complete() && PLL_MANIFEST.signalsComplete());
  } // namespace EMT
} // namespace GridKit
