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
        Ipickup,
        TD,
        A,
        B,
        alpha,
        tr,
        Ts,
      };

      enum class InverseTimeRelayBuses : size_t
      {
      };

      enum class InverseTimeRelaySignalInputs : size_t
      {
        ir,
        ii,
      };

      enum class InverseTimeRelaySignalOutputs : size_t
      {
        trip,
      };

      enum class InverseTimeRelayMonitorableVariables : size_t
      {
        im,
        x,
        trip,
      };

      enum class InverseTimeRelayInitialValues : size_t
      {
        ir,
        ii,
        trip,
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
          .description    = "Inverse-time overcurrent relay with lockout",
          .parameters     = {{
              {InverseTimeRelayParameters::Ipickup, "p.u.", "I_\\mathrm{pickup}", "Pickup current"},
              {InverseTimeRelayParameters::TD, "-", "D", "Time dial"},
              {InverseTimeRelayParameters::A, "s", "A", "Curve coefficient"},
              {InverseTimeRelayParameters::B, "s", "B", "Curve offset"},
              {InverseTimeRelayParameters::alpha, "-", "\\alpha", "Curve exponent"},
              {InverseTimeRelayParameters::tr, "s", "t_r", "Reset constant"},
              {InverseTimeRelayParameters::Ts, "s", "T_s", "Trip latch response time"},
          }},
          .buses          = {},
          .inputs         = {{
              {InverseTimeRelaySignalInputs::ir, "Required real current"},
              {InverseTimeRelaySignalInputs::ii, "Required imaginary current"},
          }},
          .outputs        = {{
              {InverseTimeRelaySignalOutputs::trip, "Required breaker trip command"},
          }},
          .monitors       = {{
              {InverseTimeRelayMonitorableVariables::im, "p.u.", "Current magnitude"},
              {InverseTimeRelayMonitorableVariables::x, "-", "Normalized relay travel"},
              {InverseTimeRelayMonitorableVariables::trip, "-", "Trip command"},
          }},
          .initial_values = {{
              {InverseTimeRelayInitialValues::ir, "p.u.", "Required real current"},
              {InverseTimeRelayInitialValues::ii, "p.u.", "Required imaginary current"},
              {InverseTimeRelayInitialValues::trip, "-", "Initial trip command"},
          }},
      };

      static_assert(INVERSE_TIME_RELAY_MANIFEST.complete());

    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
