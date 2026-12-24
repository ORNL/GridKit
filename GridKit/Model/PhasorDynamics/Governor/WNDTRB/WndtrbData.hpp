/**
 * @file WndtrbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WNDTRB governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WNDTRB governor model.
      enum class WndtrbParameters : size_t
      {
        Trate, ///< \f$P^\mathrm{rate}\f$ Turbine rating
        Ta,    ///< \f$T_a\f$ Actuator time constant
        Kp,    ///< \f$K_P\f$ Speed regulator gain
        T1,    ///< \f$T_1\f$ Speed regulator numerator time constant
        T2,    ///< \f$T_2\f$ Speed regulator denominator time constant
        BPRmx, ///< \f$R^{\max}\f$ Maximum blade pitch rate
        Pwo,   ///< \f$P_\mathrm{wo}\f$ Initial wind power
      };

      /// Buses for the WNDTRB governor model.
      enum class WndtrbBuses : size_t
      {
      };

      /// Signal inputs for the WNDTRB governor model.
      enum class WndtrbSignalInputs : size_t
      {
        speed, ///< Optional rotor speed deviation signal ID
        wref,  ///< Optional speed reference, deviation from synchronous speed signal ID
      };

      /// Signal outputs for the WNDTRB governor model.
      enum class WndtrbSignalOutputs : size_t
      {
        pmech, ///< Required mechanical-power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class WndtrbMonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        theta, ///< Blade angle
      };

      /// Initial values for the WNDTRB governor model.
      enum class WndtrbInitialValues : size_t
      {
        pmech, ///< Mechanical-power output
        speed, ///< Rotor speed deviation
        wref,  ///< Speed reference, deviation from synchronous speed
      };

      /**
       * @brief Model data for WNDTRB: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wndtrb
       */
      template <typename real_type, typename index_type>
      using WndtrbData =
          ComponentData<real_type,
                        index_type,
                        WndtrbParameters,
                        WndtrbBuses,
                        WndtrbSignalInputs,
                        WndtrbSignalOutputs,
                        WndtrbMonitorableVariables,
                        WndtrbInitialValues>;

      /// Type of the manifest of the WNDTRB data
      using WndtrbManifest = ComponentManifest<WndtrbParameters,
                                               WndtrbBuses,
                                               WndtrbSignalInputs,
                                               WndtrbSignalOutputs,
                                               WndtrbMonitorableVariables,
                                               WndtrbInitialValues>;

      /// Units, symbols and descriptions of the WNDTRB data
      inline constexpr WndtrbManifest WNDTRB_MANIFEST{
          .class_name     = "Wndtrb",
          .description    = "Wind-turbine blade-pitch governor",
          .parameters     = {{
              {WndtrbParameters::Trate, "MW", "P^\\mathrm{rate}", "Turbine rating"},
              {WndtrbParameters::Ta, "s", "T_a", "Actuator time constant"},
              {WndtrbParameters::Kp, "deg/s/p.u.", "K_P", "Speed regulator gain"},
              {WndtrbParameters::T1, "s", "T_1", "Speed regulator numerator time constant"},
              {WndtrbParameters::T2, "s", "T_2", "Speed regulator denominator time constant"},
              {WndtrbParameters::BPRmx, "deg/s", "R^{\\max}", "Maximum blade pitch rate"},
              {WndtrbParameters::Pwo, "p.u.", "P_\\mathrm{wo}", "Initial wind power"},
          }},
          .buses          = {},
          .inputs         = {{
              {WndtrbSignalInputs::speed, "Rotor speed deviation"},
              {WndtrbSignalInputs::wref, "Speed reference, deviation from synchronous speed"},
          }},
          .outputs        = {{
              {WndtrbSignalOutputs::pmech, "Mechanical-power output"},
          }},
          .monitors       = {{
              {WndtrbMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {WndtrbMonitorableVariables::theta, "deg", "Blade angle"},
          }},
          .initial_values = {{
              {WndtrbInitialValues::pmech, "p.u.", "Mechanical-power output"},
              {WndtrbInitialValues::speed, "p.u.", "Rotor speed deviation"},
              {WndtrbInitialValues::wref, "p.u.", "Speed reference, deviation from synchronous speed"},
          }},
      };

      static_assert(WNDTRB_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
