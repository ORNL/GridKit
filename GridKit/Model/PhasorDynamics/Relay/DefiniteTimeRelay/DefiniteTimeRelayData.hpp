#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      enum class DefiniteTimeRelayParameters : size_t
      {
        Mpickup,
        Mref,
        Ttrip,
        Tr,
        Ts,
        Lockout,
      };

      enum class DefiniteTimeRelayBuses : size_t
      {
      };

      enum class DefiniteTimeRelaySignalInputs : size_t
      {
        mr,
        mi,
      };

      enum class DefiniteTimeRelaySignalOutputs : size_t
      {
        trip,
      };

      enum class DefiniteTimeRelayMonitorableVariables : size_t
      {
        m,
        x,
        trip,
      };

      enum class DefiniteTimeRelayInitialValues : size_t
      {
        mr,
        mi,
        trip,
      };

      template <typename real_type, typename index_type>
      using DefiniteTimeRelayData =
          ComponentData<real_type,
                        index_type,
                        DefiniteTimeRelayParameters,
                        DefiniteTimeRelayBuses,
                        DefiniteTimeRelaySignalInputs,
                        DefiniteTimeRelaySignalOutputs,
                        DefiniteTimeRelayMonitorableVariables,
                        DefiniteTimeRelayInitialValues>;

      using DefiniteTimeRelayManifest = ComponentManifest<DefiniteTimeRelayParameters,
                                                          DefiniteTimeRelayBuses,
                                                          DefiniteTimeRelaySignalInputs,
                                                          DefiniteTimeRelaySignalOutputs,
                                                          DefiniteTimeRelayMonitorableVariables,
                                                          DefiniteTimeRelayInitialValues>;

      inline constexpr DefiniteTimeRelayManifest DEFINITE_TIME_RELAY_MANIFEST{
          .class_name     = "DefiniteTimeRelay",
          .description    = "Definite-time relay with optional lockout",
          .parameters     = {{
              {DefiniteTimeRelayParameters::Mpickup, "p.u.", "M_\\mathrm{pickup}", "Pickup level"},
              {DefiniteTimeRelayParameters::Mref, "p.u.", "M_\\mathrm{ref}", "Reference level"},
              {DefiniteTimeRelayParameters::Ttrip, "s", "T_\\mathrm{trip}", "Trip time at full pickup"},
              {DefiniteTimeRelayParameters::Tr, "s", "T_r", "Travel reset time constant"},
              {DefiniteTimeRelayParameters::Ts, "s", "T_s", "Trip latch response time"},
              {DefiniteTimeRelayParameters::Lockout, "boolean", "s_\\mathrm{lock}", "Hold the trip until reinitialization"},
          }},
          .buses          = {},
          .inputs         = {{
              {DefiniteTimeRelaySignalInputs::mr, "Required real measurement"},
              {DefiniteTimeRelaySignalInputs::mi, "Optional imaginary measurement, defaults to zero"},
          }},
          .outputs        = {{
              {DefiniteTimeRelaySignalOutputs::trip, "Required breaker trip command"},
          }},
          .monitors       = {{
              {DefiniteTimeRelayMonitorableVariables::m, "p.u.", "Measured magnitude"},
              {DefiniteTimeRelayMonitorableVariables::x, "-", "Normalized relay travel"},
              {DefiniteTimeRelayMonitorableVariables::trip, "-", "Trip command"},
          }},
          .initial_values = {{
              {DefiniteTimeRelayInitialValues::mr, "p.u.", "Required real measurement"},
              {DefiniteTimeRelayInitialValues::mi, "p.u.", "Optional imaginary measurement, defaults to zero"},
              {DefiniteTimeRelayInitialValues::trip, "-", "Initial trip command"},
          }},
      };

      static_assert(DEFINITE_TIME_RELAY_MANIFEST.complete());

    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
