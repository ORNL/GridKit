/**
 * @file WpidhyData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WPIDHY governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WPIDHY governor model.
      enum class WpidhyParameters : size_t
      {
        Trate,  ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Treg,   ///< \f$T_\mathrm{reg}\f$ Droop input time constant
        Reg,    ///< \f$R_\mathrm{reg}\f$ Droop gain on electrical power
        Kp,     ///< \f$K_P\f$ Proportional gain
        Ki,     ///< \f$K_I\f$ Integral gain
        Kd,     ///< \f$K_D\f$ Derivative gain
        Ta,     ///< \f$T_A\f$ High-frequency cutoff time constant
        Tb,     ///< \f$T_B\f$ Gate servo time constant
        Velmax, ///< \f$V^{\max}\f$ Maximum gate opening velocity
        Velmin, ///< \f$V^{\min}\f$ Maximum gate closing velocity
        Gmax,   ///< \f$G^{\max}\f$ Maximum gate opening
        Gmin,   ///< \f$G^{\min}\f$ Minimum gate opening
        Tw,     ///< \f$T_W\f$ Water inertia time constant
        Pmax,   ///< \f$P^{\max}\f$ Maximum turbine power
        Pmin,   ///< \f$P^{\min}\f$ Minimum turbine power
        D,      ///< \f$D\f$ Turbine damping coefficient
        G0,     ///< \f$G_0\f$ Gate opening at speed no load
        G1,     ///< \f$G_1\f$ First intermediate gate opening
        P1,     ///< \f$P_1\f$ Power at gate opening G1
        G2,     ///< \f$G_2\f$ Second intermediate gate opening
        P2,     ///< \f$P_2\f$ Power at gate opening G2
        P3,     ///< \f$P_3\f$ Power at full gate opening
      };

      /// Buses for the WPIDHY governor model.
      enum class WpidhyBuses : size_t
      {
      };

      /// Signal inputs for the WPIDHY governor model.
      enum class WpidhySignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Required machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the WPIDHY governor model.
      enum class WpidhySignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class WpidhyMonitorableVariables : size_t
      {
        pmech,    ///< Mechanical power output (system base)
        gate,     ///< Gate position (component base)
        velocity, ///< Gate velocity demand
      };

      /// Initial values for the WPIDHY governor model.
      enum class WpidhyInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for WPIDHY: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wpidhy
       */
      template <typename real_type, typename index_type>
      using WpidhyData =
          ComponentData<real_type,
                        index_type,
                        WpidhyParameters,
                        WpidhyBuses,
                        WpidhySignalInputs,
                        WpidhySignalOutputs,
                        WpidhyMonitorableVariables,
                        WpidhyInitialValues>;

      /// Type of the manifest of the WPIDHY data
      using WpidhyManifest = ComponentManifest<WpidhyParameters,
                                               WpidhyBuses,
                                               WpidhySignalInputs,
                                               WpidhySignalOutputs,
                                               WpidhyMonitorableVariables,
                                               WpidhyInitialValues>;

      /// Units, symbols and descriptions of the WPIDHY data
      inline constexpr WpidhyManifest WPIDHY_MANIFEST{
          .class_name     = "Wpidhy",
          .description    = "Woodward PID hydro turbine-governor model with electrical power droop",
          .parameters     = {{
              {WpidhyParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {WpidhyParameters::Treg, "s", "T_\\mathrm{reg}", "Droop input time constant"},
              {WpidhyParameters::Reg, "p.u.", "R_\\mathrm{reg}", "Droop gain on electrical power"},
              {WpidhyParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {WpidhyParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {WpidhyParameters::Kd, "s", "K_D", "Derivative gain"},
              {WpidhyParameters::Ta, "s", "T_A", "High-frequency cutoff time constant"},
              {WpidhyParameters::Tb, "s", "T_B", "Gate servo time constant"},
              {WpidhyParameters::Velmax, "p.u./s", "V^{\\max}", "Maximum gate opening velocity"},
              {WpidhyParameters::Velmin, "p.u./s", "V^{\\min}", "Maximum gate closing velocity"},
              {WpidhyParameters::Gmax, "p.u.", "G^{\\max}", "Maximum gate opening"},
              {WpidhyParameters::Gmin, "p.u.", "G^{\\min}", "Minimum gate opening"},
              {WpidhyParameters::Tw, "s", "T_W", "Water inertia time constant"},
              {WpidhyParameters::Pmax, "p.u.", "P^{\\max}", "Maximum turbine power"},
              {WpidhyParameters::Pmin, "p.u.", "P^{\\min}", "Minimum turbine power"},
              {WpidhyParameters::D, "p.u.", "D", "Turbine damping coefficient"},
              {WpidhyParameters::G0, "p.u.", "G_0", "Gate opening at speed no load"},
              {WpidhyParameters::G1, "p.u.", "G_1", "First intermediate gate opening"},
              {WpidhyParameters::P1, "p.u.", "P_1", "Power at gate opening G1"},
              {WpidhyParameters::G2, "p.u.", "G_2", "Second intermediate gate opening"},
              {WpidhyParameters::P2, "p.u.", "P_2", "Power at gate opening G2"},
              {WpidhyParameters::P3, "p.u.", "P_3", "Power at full gate opening"},
          }},
          .buses          = {},
          .inputs         = {{
              {WpidhySignalInputs::speed, "Machine speed deviation"},
              {WpidhySignalInputs::pelec, "Machine electrical power, system base"},
              {WpidhySignalInputs::pref, "Active-power reference, system base"},
              {WpidhySignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {WpidhySignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {WpidhyMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {WpidhyMonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {WpidhyMonitorableVariables::velocity, "p.u./s", "Gate velocity demand"},
          }},
          .initial_values = {{
              {WpidhyInitialValues::pmech, "p.u.", "Mechanical power output"},
              {WpidhyInitialValues::speed, "p.u.", "Machine speed deviation"},
              {WpidhyInitialValues::pelec, "p.u.", "Machine electrical power"},
              {WpidhyInitialValues::paux, "p.u.", "Auxiliary power input"},
              {WpidhyInitialValues::pref, "p.u.", "Active-power reference"},
              {WpidhyInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(WPIDHY_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
