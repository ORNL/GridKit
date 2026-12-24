/**
 * @file WehgovData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WEHGOV governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WEHGOV governor model.
      enum class WehgovParameters : size_t
      {
        Trate,         ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Feedback,      ///< \f$M_\mathrm{fb}\f$ Droop feedback signal selector
        RpermGate,     ///< \f$R_\mathrm{gate}\f$ Permanent droop on governor output or gate position
        RpermPE,       ///< \f$R_\mathrm{elec}\f$ Permanent droop on electrical power
        Tpe,           ///< \f$T_\mathrm{PE}\f$ Electrical power transducer time constant
        Kp,            ///< \f$K_P\f$ Proportional gain
        Ki,            ///< \f$K_I\f$ Integral gain
        Kd,            ///< \f$K_D\f$ Derivative gain
        Td,            ///< \f$T_D\f$ Derivative filter time constant
        Tp,            ///< \f$T_P\f$ Pilot valve time constant
        Tdv,           ///< \f$T_\mathrm{DV}\f$ Distribution valve time constant
        Tg,            ///< \f$T_G\f$ Gate servo time constant
        GTMXOP,        ///< \f$V_\mathrm{open}\f$ Maximum gate opening velocity
        GTMXCL,        ///< \f$V_\mathrm{close}\f$ Maximum gate closing velocity, negative
        Gmax,          ///< \f$G^{\max}\f$ Maximum gate opening
        Gmin,          ///< \f$G^{\min}\f$ Minimum gate opening
        Dturb,         ///< \f$D_\mathrm{turb}\f$ Turbine damping coefficient
        Tw,            ///< \f$T_W\f$ Water inertia time constant
        SpeedDeadband, ///< \f$D_1\f$ Control error deadband half-width
        DPV,           ///< \f$D_\mathrm{PV}\f$ Pilot valve limit margin
        DICN,          ///< \f$D_\mathrm{ICN}\f$ Integral controller limit margin
        Gate1,         ///< \f$G_V^{(1)}\f$ Gate point 1 of the flow curve
        Gate2,         ///< \f$G_V^{(2)}\f$ Gate point 2 of the flow curve
        Gate3,         ///< \f$G_V^{(3)}\f$ Gate point 3 of the flow curve
        Gate4,         ///< \f$G_V^{(4)}\f$ Gate point 4 of the flow curve
        Gate5,         ///< \f$G_V^{(5)}\f$ Gate point 5 of the flow curve
        FlowG1,        ///< \f$Q_\mathrm{GV}^{(1)}\f$ Flow point 1 of the flow curve
        FlowG2,        ///< \f$Q_\mathrm{GV}^{(2)}\f$ Flow point 2 of the flow curve
        FlowG3,        ///< \f$Q_\mathrm{GV}^{(3)}\f$ Flow point 3 of the flow curve
        FlowG4,        ///< \f$Q_\mathrm{GV}^{(4)}\f$ Flow point 4 of the flow curve
        FlowG5,        ///< \f$Q_\mathrm{GV}^{(5)}\f$ Flow point 5 of the flow curve
        FlowP1,        ///< \f$Q_P^{(1)}\f$ Flow point 1 of the power curve
        FlowP2,        ///< \f$Q_P^{(2)}\f$ Flow point 2 of the power curve
        FlowP3,        ///< \f$Q_P^{(3)}\f$ Flow point 3 of the power curve
        FlowP4,        ///< \f$Q_P^{(4)}\f$ Flow point 4 of the power curve
        FlowP5,        ///< \f$Q_P^{(5)}\f$ Flow point 5 of the power curve
        FlowP6,        ///< \f$Q_P^{(6)}\f$ Flow point 6 of the power curve
        FlowP7,        ///< \f$Q_P^{(7)}\f$ Flow point 7 of the power curve
        FlowP8,        ///< \f$Q_P^{(8)}\f$ Flow point 8 of the power curve
        FlowP9,        ///< \f$Q_P^{(9)}\f$ Flow point 9 of the power curve
        FlowP10,       ///< \f$Q_P^{(10)}\f$ Flow point 10 of the power curve
        PMECH1,        ///< \f$P_\mathrm{ss}^{(1)}\f$ Power point 1 of the power curve
        PMECH2,        ///< \f$P_\mathrm{ss}^{(2)}\f$ Power point 2 of the power curve
        PMECH3,        ///< \f$P_\mathrm{ss}^{(3)}\f$ Power point 3 of the power curve
        PMECH4,        ///< \f$P_\mathrm{ss}^{(4)}\f$ Power point 4 of the power curve
        PMECH5,        ///< \f$P_\mathrm{ss}^{(5)}\f$ Power point 5 of the power curve
        PMECH6,        ///< \f$P_\mathrm{ss}^{(6)}\f$ Power point 6 of the power curve
        PMECH7,        ///< \f$P_\mathrm{ss}^{(7)}\f$ Power point 7 of the power curve
        PMECH8,        ///< \f$P_\mathrm{ss}^{(8)}\f$ Power point 8 of the power curve
        PMECH9,        ///< \f$P_\mathrm{ss}^{(9)}\f$ Power point 9 of the power curve
        PMECH10,       ///< \f$P_\mathrm{ss}^{(10)}\f$ Power point 10 of the power curve
      };

      /// Buses for the WEHGOV governor model.
      enum class WehgovBuses : size_t
      {
      };

      /// Signal inputs for the WEHGOV governor model.
      enum class WehgovSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the WEHGOV governor model.
      enum class WehgovSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class WehgovMonitorableVariables : size_t
      {
        pmech,          ///< Mechanical power output (system base)
        governoroutput, ///< Governor output (component base)
        gate,           ///< Gate position (component base)
        flow,           ///< Turbine flow (component base)
        head,           ///< Turbine head (component base)
      };

      /// Initial values for the WEHGOV governor model.
      enum class WehgovInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for WEHGOV: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wehgov
       */
      template <typename real_type, typename index_type>
      using WehgovData =
          ComponentData<real_type,
                        index_type,
                        WehgovParameters,
                        WehgovBuses,
                        WehgovSignalInputs,
                        WehgovSignalOutputs,
                        WehgovMonitorableVariables,
                        WehgovInitialValues>;

      /// Type of the manifest of the WEHGOV data
      using WehgovManifest = ComponentManifest<WehgovParameters,
                                               WehgovBuses,
                                               WehgovSignalInputs,
                                               WehgovSignalOutputs,
                                               WehgovMonitorableVariables,
                                               WehgovInitialValues>;

      /// Units, symbols and descriptions of the WEHGOV data
      inline constexpr WehgovManifest WEHGOV_MANIFEST{
          .class_name     = "Wehgov",
          .description    = "Woodward electric hydro governor model with a PID controller and a nonlinear penstock",
          .parameters     = {{
              {WehgovParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {WehgovParameters::Feedback, "integer", "M_\\mathrm{fb}", "Droop feedback signal selector"},
              {WehgovParameters::RpermGate, "p.u.", "R_\\mathrm{gate}", "Permanent droop on governor output or gate position"},
              {WehgovParameters::RpermPE, "p.u.", "R_\\mathrm{elec}", "Permanent droop on electrical power"},
              {WehgovParameters::Tpe, "s", "T_\\mathrm{PE}", "Electrical power transducer time constant"},
              {WehgovParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {WehgovParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {WehgovParameters::Kd, "s", "K_D", "Derivative gain"},
              {WehgovParameters::Td, "s", "T_D", "Derivative filter time constant"},
              {WehgovParameters::Tp, "s", "T_P", "Pilot valve time constant"},
              {WehgovParameters::Tdv, "s", "T_\\mathrm{DV}", "Distribution valve time constant"},
              {WehgovParameters::Tg, "s", "T_G", "Gate servo time constant"},
              {WehgovParameters::GTMXOP, "p.u./s", "V_\\mathrm{open}", "Maximum gate opening velocity"},
              {WehgovParameters::GTMXCL, "p.u./s", "V_\\mathrm{close}", "Maximum gate closing velocity, negative"},
              {WehgovParameters::Gmax, "p.u.", "G^{\\max}", "Maximum gate opening"},
              {WehgovParameters::Gmin, "p.u.", "G^{\\min}", "Minimum gate opening"},
              {WehgovParameters::Dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {WehgovParameters::Tw, "s", "T_W", "Water inertia time constant"},
              {WehgovParameters::SpeedDeadband, "p.u.", "D_1", "Control error deadband half-width"},
              {WehgovParameters::DPV, "p.u.", "D_\\mathrm{PV}", "Pilot valve limit margin"},
              {WehgovParameters::DICN, "p.u.", "D_\\mathrm{ICN}", "Integral controller limit margin"},
              {WehgovParameters::Gate1, "p.u.", "G_V^{(1)}", "Gate point 1 of the flow curve"},
              {WehgovParameters::Gate2, "p.u.", "G_V^{(2)}", "Gate point 2 of the flow curve"},
              {WehgovParameters::Gate3, "p.u.", "G_V^{(3)}", "Gate point 3 of the flow curve"},
              {WehgovParameters::Gate4, "p.u.", "G_V^{(4)}", "Gate point 4 of the flow curve"},
              {WehgovParameters::Gate5, "p.u.", "G_V^{(5)}", "Gate point 5 of the flow curve"},
              {WehgovParameters::FlowG1, "p.u.", "Q_\\mathrm{GV}^{(1)}", "Flow point 1 of the flow curve"},
              {WehgovParameters::FlowG2, "p.u.", "Q_\\mathrm{GV}^{(2)}", "Flow point 2 of the flow curve"},
              {WehgovParameters::FlowG3, "p.u.", "Q_\\mathrm{GV}^{(3)}", "Flow point 3 of the flow curve"},
              {WehgovParameters::FlowG4, "p.u.", "Q_\\mathrm{GV}^{(4)}", "Flow point 4 of the flow curve"},
              {WehgovParameters::FlowG5, "p.u.", "Q_\\mathrm{GV}^{(5)}", "Flow point 5 of the flow curve"},
              {WehgovParameters::FlowP1, "p.u.", "Q_P^{(1)}", "Flow point 1 of the power curve"},
              {WehgovParameters::FlowP2, "p.u.", "Q_P^{(2)}", "Flow point 2 of the power curve"},
              {WehgovParameters::FlowP3, "p.u.", "Q_P^{(3)}", "Flow point 3 of the power curve"},
              {WehgovParameters::FlowP4, "p.u.", "Q_P^{(4)}", "Flow point 4 of the power curve"},
              {WehgovParameters::FlowP5, "p.u.", "Q_P^{(5)}", "Flow point 5 of the power curve"},
              {WehgovParameters::FlowP6, "p.u.", "Q_P^{(6)}", "Flow point 6 of the power curve"},
              {WehgovParameters::FlowP7, "p.u.", "Q_P^{(7)}", "Flow point 7 of the power curve"},
              {WehgovParameters::FlowP8, "p.u.", "Q_P^{(8)}", "Flow point 8 of the power curve"},
              {WehgovParameters::FlowP9, "p.u.", "Q_P^{(9)}", "Flow point 9 of the power curve"},
              {WehgovParameters::FlowP10, "p.u.", "Q_P^{(10)}", "Flow point 10 of the power curve"},
              {WehgovParameters::PMECH1, "p.u.", "P_\\mathrm{ss}^{(1)}", "Power point 1 of the power curve"},
              {WehgovParameters::PMECH2, "p.u.", "P_\\mathrm{ss}^{(2)}", "Power point 2 of the power curve"},
              {WehgovParameters::PMECH3, "p.u.", "P_\\mathrm{ss}^{(3)}", "Power point 3 of the power curve"},
              {WehgovParameters::PMECH4, "p.u.", "P_\\mathrm{ss}^{(4)}", "Power point 4 of the power curve"},
              {WehgovParameters::PMECH5, "p.u.", "P_\\mathrm{ss}^{(5)}", "Power point 5 of the power curve"},
              {WehgovParameters::PMECH6, "p.u.", "P_\\mathrm{ss}^{(6)}", "Power point 6 of the power curve"},
              {WehgovParameters::PMECH7, "p.u.", "P_\\mathrm{ss}^{(7)}", "Power point 7 of the power curve"},
              {WehgovParameters::PMECH8, "p.u.", "P_\\mathrm{ss}^{(8)}", "Power point 8 of the power curve"},
              {WehgovParameters::PMECH9, "p.u.", "P_\\mathrm{ss}^{(9)}", "Power point 9 of the power curve"},
              {WehgovParameters::PMECH10, "p.u.", "P_\\mathrm{ss}^{(10)}", "Power point 10 of the power curve"},
          }},
          .buses          = {},
          .inputs         = {{
              {WehgovSignalInputs::speed, "Machine speed deviation"},
              {WehgovSignalInputs::pelec, "Machine electrical power, system base"},
              {WehgovSignalInputs::pref, "Active-power reference, system base"},
              {WehgovSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {WehgovSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {WehgovMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {WehgovMonitorableVariables::governoroutput, "p.u.", "Governor output, component base"},
              {WehgovMonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {WehgovMonitorableVariables::flow, "p.u.", "Turbine flow, component base"},
              {WehgovMonitorableVariables::head, "p.u.", "Turbine head, component base"},
          }},
          .initial_values = {{
              {WehgovInitialValues::pmech, "p.u.", "Mechanical power output"},
              {WehgovInitialValues::speed, "p.u.", "Machine speed deviation"},
              {WehgovInitialValues::pelec, "p.u.", "Machine electrical power"},
              {WehgovInitialValues::paux, "p.u.", "Auxiliary power input"},
              {WehgovInitialValues::pref, "p.u.", "Active-power reference"},
              {WehgovInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(WEHGOV_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
