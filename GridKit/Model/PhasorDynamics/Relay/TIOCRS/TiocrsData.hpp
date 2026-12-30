/**
 * @file TiocrsData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the TIOCRS relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the TIOCRS relay model.
      enum class TiocrsParameters : size_t
      {
        kv,               ///< \f$V_\mathrm{base}\f$ Nominal bus voltage
        Monitor,          ///< \f$n_\mathrm{mon}\f$ Monitor flag
        CurveType,        ///< \f$n_\mathrm{crv}\f$ Curve type
        ThresholdCurrent, ///< \f$I_\mathrm{th}\f$ Pickup current
        BreakerTime,      ///< \f$T_\mathrm{B}\f$ Breaker time
        Tdm,              ///< \f$T_\mathrm{dm}\f$ Time dial multiplier
        ResetTime,        ///< \f$t_r\f$ Reset time at zero current
        p,                ///< \f$\alpha\f$ Curve exponent
        A,                ///< \f$A\f$ Curve coefficient A
        B,                ///< \f$B\f$ Curve coefficient B
        C,                ///< \f$C\f$ Curve coefficient C
        D,                ///< \f$D\f$ Curve coefficient D
        E,                ///< \f$E\f$ Curve coefficient E
        t3trip,           ///< \f$n_\mathrm{3w}\f$ Three-winding transformer trip flag
        direct,           ///< \f$n_\mathrm{dir}\f$ Directional element flag
        CharAng,          ///< \f$\theta_D\f$ Characteristic angle
        func,             ///< \f$n_\mathrm{le}\f$ Load encroachment flag
        Rf,               ///< \f$Z_\mathrm{F}\f$ Forward load impedance
        Rr,               ///< \f$Z_\mathrm{R}\f$ Reverse load impedance
        PLAF,             ///< \f$\theta_\mathrm{PF}\f$ Positive forward load angle
        NLAF,             ///< \f$\theta_\mathrm{NF}\f$ Negative forward load angle
        PLAR,             ///< \f$\theta_\mathrm{PR}\f$ Positive reverse load angle
        NLAR,             ///< \f$\theta_\mathrm{NR}\f$ Negative reverse load angle
      };

      /// Buses for the TIOCRS relay model.
      enum class TiocrsBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the TIOCRS relay model.
      enum class TiocrsSignalInputs : size_t
      {
        ir, ///< Required measured current, real component signal ID
        ii, ///< Required measured current, imaginary component signal ID
      };

      /// Signal outputs for the TIOCRS relay model.
      enum class TiocrsSignalOutputs : size_t
      {
        trip, ///< Required trip command signal ID
      };

      /// Variables available through the monitor interface.
      enum class TiocrsMonitorableVariables : size_t
      {
        trip,  ///< Trip command
        alarm, ///< Trip command before the monitor flag
        im,    ///< Measured current magnitude
        x,     ///< Normalized timer
      };

      /// Initial values for the TIOCRS relay model.
      enum class TiocrsInitialValues : size_t
      {
        trip, ///< Trip command
        ir,   ///< Measured current, real component
        ii,   ///< Measured current, imaginary component
      };

      /**
       * @brief Model data for TIOCRS: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Tiocrs
       */
      template <typename real_type, typename index_type>
      using TiocrsData =
          ComponentData<real_type,
                        index_type,
                        TiocrsParameters,
                        TiocrsBuses,
                        TiocrsSignalInputs,
                        TiocrsSignalOutputs,
                        TiocrsMonitorableVariables,
                        TiocrsInitialValues>;

      /// Type of the manifest of the TIOCRS data
      using TiocrsManifest = ComponentManifest<TiocrsParameters,
                                               TiocrsBuses,
                                               TiocrsSignalInputs,
                                               TiocrsSignalOutputs,
                                               TiocrsMonitorableVariables,
                                               TiocrsInitialValues>;

      /// Units, symbols and descriptions of the TIOCRS data
      inline constexpr TiocrsManifest TIOCRS_MANIFEST{
          .class_name     = "Tiocrs",
          .description    = "TIOCRS is an inverse-time overcurrent relay that trips a line",
          .parameters     = {{
              {TiocrsParameters::kv, "kV", "V_\\mathrm{base}", "Nominal bus voltage"},
              {TiocrsParameters::Monitor, "integer", "n_\\mathrm{mon}", "Monitor flag"},
              {TiocrsParameters::CurveType, "integer", "n_\\mathrm{crv}", "Curve type"},
              {TiocrsParameters::ThresholdCurrent, "A", "I_\\mathrm{th}", "Pickup current"},
              {TiocrsParameters::BreakerTime, "s", "T_\\mathrm{B}", "Breaker time"},
              {TiocrsParameters::Tdm, "-", "T_\\mathrm{dm}", "Time dial multiplier"},
              {TiocrsParameters::ResetTime, "s", "t_r", "Reset time at zero current"},
              {TiocrsParameters::p, "-", "\\alpha", "Curve exponent"},
              {TiocrsParameters::A, "s", "A", "Curve coefficient A"},
              {TiocrsParameters::B, "s", "B", "Curve coefficient B"},
              {TiocrsParameters::C, "-", "C", "Curve coefficient C"},
              {TiocrsParameters::D, "s", "D", "Curve coefficient D"},
              {TiocrsParameters::E, "s", "E", "Curve coefficient E"},
              {TiocrsParameters::t3trip, "integer", "n_\\mathrm{3w}", "Three-winding transformer trip flag"},
              {TiocrsParameters::direct, "integer", "n_\\mathrm{dir}", "Directional element flag"},
              {TiocrsParameters::CharAng, "deg", "\\theta_D", "Characteristic angle"},
              {TiocrsParameters::func, "integer", "n_\\mathrm{le}", "Load encroachment flag"},
              {TiocrsParameters::Rf, "Ohm", "Z_\\mathrm{F}", "Forward load impedance"},
              {TiocrsParameters::Rr, "Ohm", "Z_\\mathrm{R}", "Reverse load impedance"},
              {TiocrsParameters::PLAF, "deg", "\\theta_\\mathrm{PF}", "Positive forward load angle"},
              {TiocrsParameters::NLAF, "deg", "\\theta_\\mathrm{NF}", "Negative forward load angle"},
              {TiocrsParameters::PLAR, "deg", "\\theta_\\mathrm{PR}", "Positive reverse load angle"},
              {TiocrsParameters::NLAR, "deg", "\\theta_\\mathrm{NR}", "Negative reverse load angle"},
          }},
          .buses          = {{
              {TiocrsBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {TiocrsSignalInputs::ir, "Measured current, real component"},
              {TiocrsSignalInputs::ii, "Measured current, imaginary component"},
          }},
          .outputs        = {{
              {TiocrsSignalOutputs::trip, "Trip command"},
          }},
          .monitors       = {{
              {TiocrsMonitorableVariables::trip, "-", "Trip command"},
              {TiocrsMonitorableVariables::alarm, "-", "Trip command before the monitor flag"},
              {TiocrsMonitorableVariables::im, "p.u.", "Measured current magnitude"},
              {TiocrsMonitorableVariables::x, "-", "Normalized timer"},
          }},
          .initial_values = {{
              {TiocrsInitialValues::trip, "-", "Trip command"},
              {TiocrsInitialValues::ir, "p.u.", "Measured current, real component"},
              {TiocrsInitialValues::ii, "p.u.", "Measured current, imaginary component"},
          }},
      };

      static_assert(TIOCRS_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
