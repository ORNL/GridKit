/**
 * @file PidgovData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PIDGOV governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the PIDGOV governor model.
      enum class PidgovParameters : size_t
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
      };

      /// Buses for the PIDGOV governor model.
      enum class PidgovBuses : size_t
      {
      };

      /// Signal inputs for the PIDGOV governor model.
      enum class PidgovSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the PIDGOV governor model.
      enum class PidgovSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class PidgovMonitorableVariables : size_t
      {
        pmech,      ///< Mechanical power output (system base)
        gate,       ///< Gate position (component base)
        gatedemand, ///< Gate demand (component base)
      };

      /// Initial values for the PIDGOV governor model.
      enum class PidgovInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for PIDGOV: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pidgov
       */
      template <typename real_type, typename index_type>
      using PidgovData =
          ComponentData<real_type,
                        index_type,
                        PidgovParameters,
                        PidgovBuses,
                        PidgovSignalInputs,
                        PidgovSignalOutputs,
                        PidgovMonitorableVariables,
                        PidgovInitialValues>;

      /// Type of the manifest of the PIDGOV data
      using PidgovManifest = ComponentManifest<PidgovParameters,
                                               PidgovBuses,
                                               PidgovSignalInputs,
                                               PidgovSignalOutputs,
                                               PidgovMonitorableVariables,
                                               PidgovInitialValues>;

      /// Units, symbols and descriptions of the PIDGOV data
      inline constexpr PidgovManifest PIDGOV_MANIFEST{
          .class_name     = "Pidgov",
          .description    = "PID hydro turbine-governor model with electrical power or gate position droop",
          .parameters     = {{
              {PidgovParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {PidgovParameters::Feedback, "integer", "M_\\mathrm{fb}", "Droop feedback signal selector"},
              {PidgovParameters::Rperm, "p.u.", "R_\\mathrm{perm}", "Permanent droop"},
              {PidgovParameters::Treg, "s", "T_\\mathrm{reg}", "Droop input time constant"},
              {PidgovParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {PidgovParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {PidgovParameters::Kd, "s", "K_D", "Derivative gain"},
              {PidgovParameters::Ta, "s", "T_A", "High-frequency cutoff time constant"},
              {PidgovParameters::Tb, "s", "T_B", "Gate servo time constant"},
              {PidgovParameters::Dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {PidgovParameters::G0, "p.u.", "G_0", "Gate opening at speed no load"},
              {PidgovParameters::G1, "p.u.", "G_1", "First intermediate gate opening"},
              {PidgovParameters::P1, "p.u.", "P_1", "Power at gate opening G1"},
              {PidgovParameters::G2, "p.u.", "G_2", "Second intermediate gate opening"},
              {PidgovParameters::P2, "p.u.", "P_2", "Power at gate opening G2"},
              {PidgovParameters::P3, "p.u.", "P_3", "Power at full gate opening"},
              {PidgovParameters::Gmax, "p.u.", "G^{\\max}", "Maximum gate opening"},
              {PidgovParameters::Gmin, "p.u.", "G^{\\min}", "Minimum gate opening"},
              {PidgovParameters::Atw, "p.u.", "A_\\mathrm{tw}", "Water inertia time constant multiplier"},
              {PidgovParameters::Tw, "s", "T_W", "Water inertia time constant"},
              {PidgovParameters::Velmax, "p.u./s", "V^{\\max}", "Maximum gate opening velocity"},
              {PidgovParameters::Velmin, "p.u./s", "V^{\\min}", "Maximum gate closing velocity"},
          }},
          .buses          = {},
          .inputs         = {{
              {PidgovSignalInputs::speed, "Machine speed deviation"},
              {PidgovSignalInputs::pelec, "Machine electrical power, system base"},
              {PidgovSignalInputs::pref, "Active-power reference, system base"},
              {PidgovSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {PidgovSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {PidgovMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {PidgovMonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {PidgovMonitorableVariables::gatedemand, "p.u.", "Gate demand, component base"},
          }},
          .initial_values = {{
              {PidgovInitialValues::pmech, "p.u.", "Mechanical power output"},
              {PidgovInitialValues::speed, "p.u.", "Machine speed deviation"},
              {PidgovInitialValues::pelec, "p.u.", "Machine electrical power"},
              {PidgovInitialValues::paux, "p.u.", "Auxiliary power input"},
              {PidgovInitialValues::pref, "p.u.", "Active-power reference"},
              {PidgovInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(PIDGOV_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
