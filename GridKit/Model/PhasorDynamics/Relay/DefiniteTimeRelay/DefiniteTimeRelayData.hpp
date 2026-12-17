/**
 * @file DefiniteTimeRelayData.hpp
 * @brief Modeling data for a definite-time relay.
 */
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
        Mpickup, ///< \f$M_\mathrm{pickup}\f$ Pickup level [p.u.]
        Mref,    ///< \f$M_\mathrm{ref}\f$ Reference level [p.u.]
        Ttrip,   ///< \f$T_\mathrm{trip}\f$ Nominal trip time [s]
        Tr,      ///< \f$T_r\f$ Travel reset time constant [s]
        Ts,      ///< \f$T_s\f$ Trip latch response time [s]
        Lockout, ///< Hold the trip until reinitialized
      };

      enum class DefiniteTimeRelayBuses : size_t
      {
      };

      enum class DefiniteTimeRelaySignalInputs : size_t
      {
        mr, ///< \f$m_r\f$ Real component of the measurement [p.u.]
        mi, ///< \f$m_i\f$ Imaginary component of the measurement [p.u.]
      };

      enum class DefiniteTimeRelaySignalOutputs : size_t
      {
        trip, ///< \f$s\f$ Trip command
      };

      enum class DefiniteTimeRelayMonitorableVariables : size_t
      {
        m,    ///< Measurement magnitude [p.u.]
        x,    ///< Normalized travel
        trip, ///< Trip command
      };

      enum class DefiniteTimeRelayInitialValues : size_t
      {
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
              {DefiniteTimeRelayParameters::Ttrip, "s", "T_\\mathrm{trip}", "Nominal trip time at full pickup"},
              {DefiniteTimeRelayParameters::Tr, "s", "T_r", "Travel reset time constant"},
              {DefiniteTimeRelayParameters::Ts, "s", "T_s", "Trip latch response time"},
              {DefiniteTimeRelayParameters::Lockout, "boolean", "s_\\mathrm{lock}", "Hold trip until reinitialized, defaults to true"},
          }},
          .buses          = {},
          .inputs         = {{
              {DefiniteTimeRelaySignalInputs::mr, "Required real measurement component on system base"},
              {DefiniteTimeRelaySignalInputs::mi, "Optional imaginary measurement component on system base, defaults to zero"},
          }},
          .outputs        = {{
              {DefiniteTimeRelaySignalOutputs::trip, "Required trip command"},
          }},
          .monitors       = {{
              {DefiniteTimeRelayMonitorableVariables::m, "p.u.", "Measurement magnitude"},
              {DefiniteTimeRelayMonitorableVariables::x, "-", "Normalized relay travel"},
              {DefiniteTimeRelayMonitorableVariables::trip, "-", "Trip command"},
          }},
          .initial_values = {},
      };

      static_assert(DEFINITE_TIME_RELAY_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
