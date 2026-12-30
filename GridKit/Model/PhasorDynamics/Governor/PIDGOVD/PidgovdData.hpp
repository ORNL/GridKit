/**
 * @file PidgovdData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PIDGOVD governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the PIDGOVD governor model.
      enum class PidgovdParameters : size_t
      {
        Trate,    ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Feedback, ///< \f$M_\mathrm{fb}\f$ Droop feedback signal selector
        Rperm,    ///< \f$R_\mathrm{perm}\f$ Permanent droop
        Treg,     ///< \f$T_\mathrm{reg}\f$ Droop input time constant
        Kp,       ///< \f$K_P\f$ Proportional gain
        Ki,       ///< \f$K_I\f$ Integral gain
        Kd,       ///< \f$K_D\f$ Derivative gain
        Ta,       ///< \f$T_A\f$ High-frequency cutoff time constant
        Tb,       ///< \f$T_B\f$ Gate servo time constant
        Dturb,    ///< \f$D_\mathrm{turb}\f$ Turbine damping coefficient
        G0,       ///< \f$G_0\f$ Gate opening at speed no load
        G1,       ///< \f$G_1\f$ First intermediate gate opening
        P1,       ///< \f$P_1\f$ Power at gate opening G1
        G2,       ///< \f$G_2\f$ Second intermediate gate opening
        P2,       ///< \f$P_2\f$ Power at gate opening G2
        P3,       ///< \f$P_3\f$ Power at full gate opening
        Gmax,     ///< \f$G^{\max}\f$ Maximum gate opening
        Gmin,     ///< \f$G^{\min}\f$ Minimum gate opening
        Atw,      ///< \f$A_\mathrm{tw}\f$ Water inertia time constant multiplier
        Tw,       ///< \f$T_W\f$ Water inertia time constant
        Velmax,   ///< \f$V^{\max}\f$ Maximum gate opening velocity
        Velmin,   ///< \f$V^{\min}\f$ Maximum gate closing velocity
        dbH,      ///< \f$D_H\f$ Upper speed deadband
        dbL,      ///< \f$D_L\f$ Lower speed deadband
      };

      /// Buses for the PIDGOVD governor model.
      enum class PidgovdBuses : size_t
      {
      };

      /// Signal inputs for the PIDGOVD governor model.
      enum class PidgovdSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the PIDGOVD governor model.
      enum class PidgovdSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class PidgovdMonitorableVariables : size_t
      {
        pmech,      ///< Mechanical power output (system base)
        gate,       ///< Gate position (component base)
        gatedemand, ///< Gate demand (component base)
      };

      /// Initial values for the PIDGOVD governor model.
      enum class PidgovdInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for PIDGOVD: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pidgovd
       */
      template <typename real_type, typename index_type>
      using PidgovdData =
          ComponentData<real_type,
                        index_type,
                        PidgovdParameters,
                        PidgovdBuses,
                        PidgovdSignalInputs,
                        PidgovdSignalOutputs,
                        PidgovdMonitorableVariables,
                        PidgovdInitialValues>;

      /// Type of the manifest of the PIDGOVD data
      using PidgovdManifest = ComponentManifest<PidgovdParameters,
                                                PidgovdBuses,
                                                PidgovdSignalInputs,
                                                PidgovdSignalOutputs,
                                                PidgovdMonitorableVariables,
                                                PidgovdInitialValues>;

      /// Units, symbols and descriptions of the PIDGOVD data
      inline constexpr PidgovdManifest PIDGOVD_MANIFEST{
          .class_name     = "Pidgovd",
          .description    = "PIDGOVD is the PIDGOV hydro turbine-governor model with a speed deadband",
          .parameters     = {{
              {PidgovdParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {PidgovdParameters::Feedback, "integer", "M_\\mathrm{fb}", "Droop feedback signal selector"},
              {PidgovdParameters::Rperm, "p.u.", "R_\\mathrm{perm}", "Permanent droop"},
              {PidgovdParameters::Treg, "s", "T_\\mathrm{reg}", "Droop input time constant"},
              {PidgovdParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {PidgovdParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {PidgovdParameters::Kd, "s", "K_D", "Derivative gain"},
              {PidgovdParameters::Ta, "s", "T_A", "High-frequency cutoff time constant"},
              {PidgovdParameters::Tb, "s", "T_B", "Gate servo time constant"},
              {PidgovdParameters::Dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {PidgovdParameters::G0, "p.u.", "G_0", "Gate opening at speed no load"},
              {PidgovdParameters::G1, "p.u.", "G_1", "First intermediate gate opening"},
              {PidgovdParameters::P1, "p.u.", "P_1", "Power at gate opening G1"},
              {PidgovdParameters::G2, "p.u.", "G_2", "Second intermediate gate opening"},
              {PidgovdParameters::P2, "p.u.", "P_2", "Power at gate opening G2"},
              {PidgovdParameters::P3, "p.u.", "P_3", "Power at full gate opening"},
              {PidgovdParameters::Gmax, "p.u.", "G^{\\max}", "Maximum gate opening"},
              {PidgovdParameters::Gmin, "p.u.", "G^{\\min}", "Minimum gate opening"},
              {PidgovdParameters::Atw, "p.u.", "A_\\mathrm{tw}", "Water inertia time constant multiplier"},
              {PidgovdParameters::Tw, "s", "T_W", "Water inertia time constant"},
              {PidgovdParameters::Velmax, "p.u./s", "V^{\\max}", "Maximum gate opening velocity"},
              {PidgovdParameters::Velmin, "p.u./s", "V^{\\min}", "Maximum gate closing velocity"},
              {PidgovdParameters::dbH, "p.u.", "D_H", "Upper speed deadband"},
              {PidgovdParameters::dbL, "p.u.", "D_L", "Lower speed deadband"},
          }},
          .buses          = {},
          .inputs         = {{
              {PidgovdSignalInputs::speed, "Machine speed deviation"},
              {PidgovdSignalInputs::pelec, "Machine electrical power, system base"},
              {PidgovdSignalInputs::pref, "Active-power reference, system base"},
              {PidgovdSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {PidgovdSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {PidgovdMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {PidgovdMonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {PidgovdMonitorableVariables::gatedemand, "p.u.", "Gate demand, component base"},
          }},
          .initial_values = {{
              {PidgovdInitialValues::pmech, "p.u.", "Mechanical power output"},
              {PidgovdInitialValues::speed, "p.u.", "Machine speed deviation"},
              {PidgovdInitialValues::pelec, "p.u.", "Machine electrical power"},
              {PidgovdInitialValues::paux, "p.u.", "Auxiliary power input"},
              {PidgovdInitialValues::pref, "p.u.", "Active-power reference"},
              {PidgovdInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(PIDGOVD_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
