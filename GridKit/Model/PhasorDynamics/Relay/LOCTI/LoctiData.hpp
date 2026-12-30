/**
 * @file LoctiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LOCTI relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the LOCTI relay model.
      enum class LoctiParameters : size_t
      {
        Monitor,          ///< \f$n_\mathrm{mon}\f$ Monitor flag
        ThresholdCurrent, ///< \f$I_\mathrm{pickup}\f$ Pickup current
        Tdm,              ///< \f$T_\mathrm{dm}\f$ Time dial multiplier
        BreakerTime,      ///< \f$T_\mathrm{B}\f$ Breaker time
        M1,               ///< \f$M_1\f$ Multiple of the pickup current at point 1
        Tm1,              ///< \f$T_{\mathrm{m}1}\f$ Trip time at point 1
        M2,               ///< \f$M_2\f$ Multiple of the pickup current at point 2
        Tm2,              ///< \f$T_{\mathrm{m}2}\f$ Trip time at point 2
        M3,               ///< \f$M_3\f$ Multiple of the pickup current at point 3
        Tm3,              ///< \f$T_{\mathrm{m}3}\f$ Trip time at point 3
        M4,               ///< \f$M_4\f$ Multiple of the pickup current at point 4
        Tm4,              ///< \f$T_{\mathrm{m}4}\f$ Trip time at point 4
        M5,               ///< \f$M_5\f$ Multiple of the pickup current at point 5
        Tm5,              ///< \f$T_{\mathrm{m}5}\f$ Trip time at point 5
        ResetTime,        ///< \f$t_r\f$ Reset time at zero current
        t3trip,           ///< \f$n_\mathrm{3w}\f$ Three-winding transformer trip flag
        direct,           ///< \f$n_\mathrm{dir}\f$ Directional element flag
        CharAng,          ///< \f$\theta_D\f$ Characteristic angle
      };

      /// Buses for the LOCTI relay model.
      enum class LoctiBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the LOCTI relay model.
      enum class LoctiSignalInputs : size_t
      {
        ir, ///< Required measured current, real component signal ID
        ii, ///< Required measured current, imaginary component signal ID
      };

      /// Signal outputs for the LOCTI relay model.
      enum class LoctiSignalOutputs : size_t
      {
        trip, ///< Required trip command signal ID
      };

      /// Variables available through the monitor interface.
      enum class LoctiMonitorableVariables : size_t
      {
        trip,  ///< Trip command
        alarm, ///< Trip command before the monitor flag
        im,    ///< Measured current magnitude
        x,     ///< Normalized timer
      };

      /// Initial values for the LOCTI relay model.
      enum class LoctiInitialValues : size_t
      {
        trip, ///< Trip command
        ir,   ///< Measured current, real component
        ii,   ///< Measured current, imaginary component
      };

      /**
       * @brief Model data for LOCTI: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Locti
       */
      template <typename real_type, typename index_type>
      using LoctiData =
          ComponentData<real_type,
                        index_type,
                        LoctiParameters,
                        LoctiBuses,
                        LoctiSignalInputs,
                        LoctiSignalOutputs,
                        LoctiMonitorableVariables,
                        LoctiInitialValues>;

      /// Type of the manifest of the LOCTI data
      using LoctiManifest = ComponentManifest<LoctiParameters,
                                              LoctiBuses,
                                              LoctiSignalInputs,
                                              LoctiSignalOutputs,
                                              LoctiMonitorableVariables,
                                              LoctiInitialValues>;

      /// Units, symbols and descriptions of the LOCTI data
      inline constexpr LoctiManifest LOCTI_MANIFEST{
          .class_name     = "Locti",
          .description    = "LOCTI is an inverse-time overcurrent relay that trips a line",
          .parameters     = {{
              {LoctiParameters::Monitor, "integer", "n_\\mathrm{mon}", "Monitor flag"},
              {LoctiParameters::ThresholdCurrent, "p.u.", "I_\\mathrm{pickup}", "Pickup current"},
              {LoctiParameters::Tdm, "-", "T_\\mathrm{dm}", "Time dial multiplier"},
              {LoctiParameters::BreakerTime, "s", "T_\\mathrm{B}", "Breaker time"},
              {LoctiParameters::M1, "-", "M_1", "Multiple of the pickup current at point 1"},
              {LoctiParameters::Tm1, "s", "T_{\\mathrm{m}1}", "Trip time at point 1"},
              {LoctiParameters::M2, "-", "M_2", "Multiple of the pickup current at point 2"},
              {LoctiParameters::Tm2, "s", "T_{\\mathrm{m}2}", "Trip time at point 2"},
              {LoctiParameters::M3, "-", "M_3", "Multiple of the pickup current at point 3"},
              {LoctiParameters::Tm3, "s", "T_{\\mathrm{m}3}", "Trip time at point 3"},
              {LoctiParameters::M4, "-", "M_4", "Multiple of the pickup current at point 4"},
              {LoctiParameters::Tm4, "s", "T_{\\mathrm{m}4}", "Trip time at point 4"},
              {LoctiParameters::M5, "-", "M_5", "Multiple of the pickup current at point 5"},
              {LoctiParameters::Tm5, "s", "T_{\\mathrm{m}5}", "Trip time at point 5"},
              {LoctiParameters::ResetTime, "s", "t_r", "Reset time at zero current"},
              {LoctiParameters::t3trip, "integer", "n_\\mathrm{3w}", "Three-winding transformer trip flag"},
              {LoctiParameters::direct, "integer", "n_\\mathrm{dir}", "Directional element flag"},
              {LoctiParameters::CharAng, "deg", "\\theta_D", "Characteristic angle"},
          }},
          .buses          = {{
              {LoctiBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {LoctiSignalInputs::ir, "Measured current, real component"},
              {LoctiSignalInputs::ii, "Measured current, imaginary component"},
          }},
          .outputs        = {{
              {LoctiSignalOutputs::trip, "Trip command"},
          }},
          .monitors       = {{
              {LoctiMonitorableVariables::trip, "-", "Trip command"},
              {LoctiMonitorableVariables::alarm, "-", "Trip command before the monitor flag"},
              {LoctiMonitorableVariables::im, "p.u.", "Measured current magnitude"},
              {LoctiMonitorableVariables::x, "-", "Normalized timer"},
          }},
          .initial_values = {{
              {LoctiInitialValues::trip, "-", "Trip command"},
              {LoctiInitialValues::ir, "p.u.", "Measured current, real component"},
              {LoctiInitialValues::ii, "p.u.", "Measured current, imaginary component"},
          }},
      };

      static_assert(LOCTI_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
