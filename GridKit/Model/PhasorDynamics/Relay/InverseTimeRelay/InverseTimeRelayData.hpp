/**
 * @file InverseTimeRelayData.hpp
 * @brief Modeling data for the inverse-time relay.
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      enum class InverseTimeRelayParameters : size_t
      {
        pickup, ///< Pickup magnitude on system base
        TD,     ///< Time dial
        A,      ///< Operate curve coefficient [s]
        B,      ///< Operate curve offset [s]
        alpha,  ///< Operate curve exponent
        tr,     ///< Reset constant [s]
        Ts,     ///< Latch response time [s]
      };

      enum class InverseTimeRelayBuses : size_t
      {
      };

      enum class InverseTimeRelaySignalInputs : size_t
      {
        input_real, ///< Real input component [p.u.]
        input_imag, ///< Imaginary input component [p.u.]
      };

      enum class InverseTimeRelaySignalOutputs : size_t
      {
        trip, ///< Trip command
      };

      enum class InverseTimeRelayMonitorableVariables : size_t
      {
        input_mag, ///< Input magnitude [p.u.]
        x,         ///< Normalized travel
        trip,      ///< Trip command
      };

      enum class InverseTimeRelayInitialValues : size_t
      {
      };

      template <typename real_type, typename index_type>
      using InverseTimeRelayData =
          ComponentData<real_type,
                        index_type,
                        InverseTimeRelayParameters,
                        InverseTimeRelayBuses,
                        InverseTimeRelaySignalInputs,
                        InverseTimeRelaySignalOutputs,
                        InverseTimeRelayMonitorableVariables,
                        InverseTimeRelayInitialValues>;

      using InverseTimeRelayManifest = ComponentManifest<InverseTimeRelayParameters,
                                                         InverseTimeRelayBuses,
                                                         InverseTimeRelaySignalInputs,
                                                         InverseTimeRelaySignalOutputs,
                                                         InverseTimeRelayMonitorableVariables,
                                                         InverseTimeRelayInitialValues>;

      inline constexpr InverseTimeRelayManifest INVERSE_TIME_RELAY_MANIFEST{
          .class_name     = "InverseTimeRelay",
          .description    = "Inverse-time relay with lockout",
          .parameters     = {{
              {InverseTimeRelayParameters::pickup, "p.u.", "u_\\mathrm{pickup}", "Pickup magnitude on system base"},
              {InverseTimeRelayParameters::TD, "-", "D", "Time dial"},
              {InverseTimeRelayParameters::A, "s", "A", "Curve coefficient"},
              {InverseTimeRelayParameters::B, "s", "B", "Curve offset"},
              {InverseTimeRelayParameters::alpha, "-", "\\alpha", "Curve exponent"},
              {InverseTimeRelayParameters::tr, "s", "t_r", "Reset constant"},
              {InverseTimeRelayParameters::Ts, "s", "T_s", "Trip latch response time"},
          }},
          .buses          = {},
          .inputs         = {{
              {InverseTimeRelaySignalInputs::input_real, "Real input component on system base"},
              {InverseTimeRelaySignalInputs::input_imag, "Imaginary input component on system base"},
          }},
          .outputs        = {{
              {InverseTimeRelaySignalOutputs::trip, "Required trip command"},
          }},
          .monitors       = {{
              {InverseTimeRelayMonitorableVariables::input_mag, "p.u.", "Input magnitude on system base"},
              {InverseTimeRelayMonitorableVariables::x, "-", "Normalized relay travel"},
              {InverseTimeRelayMonitorableVariables::trip, "-", "Trip command"},
          }},
          .initial_values = {},
      };

      static_assert(INVERSE_TIME_RELAY_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
