/**
 * @file WpidhydData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WPIDHYD governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WPIDHYD governor model.
      enum class WpidhydParameters : size_t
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
        dbH,    ///< \f$D_H\f$ Upper speed deadband
        dbL,    ///< \f$D_L\f$ Lower speed deadband
      };

      /// Buses for the WPIDHYD governor model.
      enum class WpidhydBuses : size_t
      {
      };

      /// Signal inputs for the WPIDHYD governor model.
      enum class WpidhydSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Required machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the WPIDHYD governor model.
      enum class WpidhydSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class WpidhydMonitorableVariables : size_t
      {
        pmech,    ///< Mechanical power output (system base)
        gate,     ///< Gate position (component base)
        velocity, ///< Gate velocity demand
      };

      /// Initial values for the WPIDHYD governor model.
      enum class WpidhydInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for WPIDHYD: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wpidhyd
       */
      template <typename real_type, typename index_type>
      using WpidhydData =
          ComponentData<real_type,
                        index_type,
                        WpidhydParameters,
                        WpidhydBuses,
                        WpidhydSignalInputs,
                        WpidhydSignalOutputs,
                        WpidhydMonitorableVariables,
                        WpidhydInitialValues>;

      /// Type of the manifest of the WPIDHYD data
      using WpidhydManifest = ComponentManifest<WpidhydParameters,
                                                WpidhydBuses,
                                                WpidhydSignalInputs,
                                                WpidhydSignalOutputs,
                                                WpidhydMonitorableVariables,
                                                WpidhydInitialValues>;

      /// Units, symbols and descriptions of the WPIDHYD data
      inline constexpr WpidhydManifest WPIDHYD_MANIFEST{
          .class_name     = "Wpidhyd",
          .description    = "WPIDHYD is the WPIDHY Woodward PID hydro turbine-governor model with a speed deadband",
          .parameters     = {{
              {WpidhydParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {WpidhydParameters::Treg, "s", "T_\\mathrm{reg}", "Droop input time constant"},
              {WpidhydParameters::Reg, "p.u.", "R_\\mathrm{reg}", "Droop gain on electrical power"},
              {WpidhydParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {WpidhydParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {WpidhydParameters::Kd, "s", "K_D", "Derivative gain"},
              {WpidhydParameters::Ta, "s", "T_A", "High-frequency cutoff time constant"},
              {WpidhydParameters::Tb, "s", "T_B", "Gate servo time constant"},
              {WpidhydParameters::Velmax, "p.u./s", "V^{\\max}", "Maximum gate opening velocity"},
              {WpidhydParameters::Velmin, "p.u./s", "V^{\\min}", "Maximum gate closing velocity"},
              {WpidhydParameters::Gmax, "p.u.", "G^{\\max}", "Maximum gate opening"},
              {WpidhydParameters::Gmin, "p.u.", "G^{\\min}", "Minimum gate opening"},
              {WpidhydParameters::Tw, "s", "T_W", "Water inertia time constant"},
              {WpidhydParameters::Pmax, "p.u.", "P^{\\max}", "Maximum turbine power"},
              {WpidhydParameters::Pmin, "p.u.", "P^{\\min}", "Minimum turbine power"},
              {WpidhydParameters::D, "p.u.", "D", "Turbine damping coefficient"},
              {WpidhydParameters::G0, "p.u.", "G_0", "Gate opening at speed no load"},
              {WpidhydParameters::G1, "p.u.", "G_1", "First intermediate gate opening"},
              {WpidhydParameters::P1, "p.u.", "P_1", "Power at gate opening G1"},
              {WpidhydParameters::G2, "p.u.", "G_2", "Second intermediate gate opening"},
              {WpidhydParameters::P2, "p.u.", "P_2", "Power at gate opening G2"},
              {WpidhydParameters::P3, "p.u.", "P_3", "Power at full gate opening"},
              {WpidhydParameters::dbH, "p.u.", "D_H", "Upper speed deadband"},
              {WpidhydParameters::dbL, "p.u.", "D_L", "Lower speed deadband"},
          }},
          .buses          = {},
          .inputs         = {{
              {WpidhydSignalInputs::speed, "Machine speed deviation"},
              {WpidhydSignalInputs::pelec, "Machine electrical power, system base"},
              {WpidhydSignalInputs::pref, "Active-power reference, system base"},
              {WpidhydSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {WpidhydSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {WpidhydMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {WpidhydMonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {WpidhydMonitorableVariables::velocity, "p.u./s", "Gate velocity demand"},
          }},
          .initial_values = {{
              {WpidhydInitialValues::pmech, "p.u.", "Mechanical power output"},
              {WpidhydInitialValues::speed, "p.u.", "Machine speed deviation"},
              {WpidhydInitialValues::pelec, "p.u.", "Machine electrical power"},
              {WpidhydInitialValues::paux, "p.u.", "Auxiliary power input"},
              {WpidhydInitialValues::pref, "p.u.", "Active-power reference"},
              {WpidhydInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(WPIDHYD_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
