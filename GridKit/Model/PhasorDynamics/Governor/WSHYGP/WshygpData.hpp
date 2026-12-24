/**
 * @file WshygpData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WSHYGP governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WSHYGP governor model.
      enum class WshygpParameters : size_t
      {
        Trate,    ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        db1pu,    ///< \f$D_1\f$ Speed deadband half-width
        Err,      ///< \f$\epsilon\f$ Deadband hysteresis
        Td,       ///< \f$T_D\f$ Input filter time constant
        Ki,       ///< \f$K_I\f$ Integral gain
        Tf,       ///< \f$T_F\f$ Derivative filter time constant
        Kd,       ///< \f$K_D\f$ Derivative gain
        Kp,       ///< \f$K_P\f$ Proportional gain
        R,        ///< \f$R\f$ Permanent droop
        Tt,       ///< \f$T_T\f$ Power feedback time constant
        Kg,       ///< \f$K_G\f$ Gate servo gain
        Tp,       ///< \f$T_P\f$ Gate servo time constant
        Velopen,  ///< \f$V_\mathrm{open}\f$ Maximum gate opening velocity
        Velclose, ///< \f$V_\mathrm{close}\f$ Maximum gate closing velocity, negative
        Pmax,     ///< \f$P^{\max}\f$ Maximum gate opening
        Pmin,     ///< \f$P^{\min}\f$ Minimum gate opening
        db2pu,    ///< \f$D_2\f$ Gate backlash width
        Gv1,      ///< \f$G_V^{(1)}\f$ Gate position of gain curve point 1
        Pgv1,     ///< \f$P_\mathrm{GV}^{(1)}\f$ Power of gain curve point 1
        Gv2,      ///< \f$G_V^{(2)}\f$ Gate position of gain curve point 2
        Pgv2,     ///< \f$P_\mathrm{GV}^{(2)}\f$ Power of gain curve point 2
        Gv3,      ///< \f$G_V^{(3)}\f$ Gate position of gain curve point 3
        Pgv3,     ///< \f$P_\mathrm{GV}^{(3)}\f$ Power of gain curve point 3
        Gv4,      ///< \f$G_V^{(4)}\f$ Gate position of gain curve point 4
        Pgv4,     ///< \f$P_\mathrm{GV}^{(4)}\f$ Power of gain curve point 4
        Gv5,      ///< \f$G_V^{(5)}\f$ Gate position of gain curve point 5
        Pgv5,     ///< \f$P_\mathrm{GV}^{(5)}\f$ Power of gain curve point 5
        Aturb,    ///< \f$A_\mathrm{turb}\f$ Turbine lead factor
        Bturb,    ///< \f$B_\mathrm{turb}\f$ Turbine lag factor
        Tturb,    ///< \f$T_\mathrm{turb}\f$ Turbine time constant
      };

      /// Buses for the WSHYGP governor model.
      enum class WshygpBuses : size_t
      {
      };

      /// Signal inputs for the WSHYGP governor model.
      enum class WshygpSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the WSHYGP governor model.
      enum class WshygpSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class WshygpMonitorableVariables : size_t
      {
        pmech,          ///< Mechanical power output (system base)
        governoroutput, ///< Governor output (component base)
        gate,           ///< Gate position (component base)
      };

      /// Initial values for the WSHYGP governor model.
      enum class WshygpInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for WSHYGP: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wshygp
       */
      template <typename real_type, typename index_type>
      using WshygpData =
          ComponentData<real_type,
                        index_type,
                        WshygpParameters,
                        WshygpBuses,
                        WshygpSignalInputs,
                        WshygpSignalOutputs,
                        WshygpMonitorableVariables,
                        WshygpInitialValues>;

      /// Type of the manifest of the WSHYGP data
      using WshygpManifest = ComponentManifest<WshygpParameters,
                                               WshygpBuses,
                                               WshygpSignalInputs,
                                               WshygpSignalOutputs,
                                               WshygpMonitorableVariables,
                                               WshygpInitialValues>;

      /// Units, symbols and descriptions of the WSHYGP data
      inline constexpr WshygpManifest WSHYGP_MANIFEST{
          .class_name     = "Wshygp",
          .description    = "WECC GP hydro turbine-governor model with a PID controller and a linear penstock",
          .parameters     = {{
              {WshygpParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {WshygpParameters::db1pu, "p.u.", "D_1", "Speed deadband half-width"},
              {WshygpParameters::Err, "p.u.", "\\epsilon", "Deadband hysteresis"},
              {WshygpParameters::Td, "s", "T_D", "Input filter time constant"},
              {WshygpParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {WshygpParameters::Tf, "s", "T_F", "Derivative filter time constant"},
              {WshygpParameters::Kd, "s", "K_D", "Derivative gain"},
              {WshygpParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {WshygpParameters::R, "p.u.", "R", "Permanent droop"},
              {WshygpParameters::Tt, "s", "T_T", "Power feedback time constant"},
              {WshygpParameters::Kg, "p.u./s", "K_G", "Gate servo gain"},
              {WshygpParameters::Tp, "s", "T_P", "Gate servo time constant"},
              {WshygpParameters::Velopen, "p.u./s", "V_\\mathrm{open}", "Maximum gate opening velocity"},
              {WshygpParameters::Velclose, "p.u./s", "V_\\mathrm{close}", "Maximum gate closing velocity, negative"},
              {WshygpParameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate opening"},
              {WshygpParameters::Pmin, "p.u.", "P^{\\min}", "Minimum gate opening"},
              {WshygpParameters::db2pu, "p.u.", "D_2", "Gate backlash width"},
              {WshygpParameters::Gv1, "p.u.", "G_V^{(1)}", "Gate position of gain curve point 1"},
              {WshygpParameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Power of gain curve point 1"},
              {WshygpParameters::Gv2, "p.u.", "G_V^{(2)}", "Gate position of gain curve point 2"},
              {WshygpParameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Power of gain curve point 2"},
              {WshygpParameters::Gv3, "p.u.", "G_V^{(3)}", "Gate position of gain curve point 3"},
              {WshygpParameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Power of gain curve point 3"},
              {WshygpParameters::Gv4, "p.u.", "G_V^{(4)}", "Gate position of gain curve point 4"},
              {WshygpParameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Power of gain curve point 4"},
              {WshygpParameters::Gv5, "p.u.", "G_V^{(5)}", "Gate position of gain curve point 5"},
              {WshygpParameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Power of gain curve point 5"},
              {WshygpParameters::Aturb, "-", "A_\\mathrm{turb}", "Turbine lead factor"},
              {WshygpParameters::Bturb, "-", "B_\\mathrm{turb}", "Turbine lag factor"},
              {WshygpParameters::Tturb, "s", "T_\\mathrm{turb}", "Turbine time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {WshygpSignalInputs::speed, "Machine speed deviation"},
              {WshygpSignalInputs::pelec, "Machine electrical power, system base"},
              {WshygpSignalInputs::pref, "Active-power reference, system base"},
              {WshygpSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {WshygpSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {WshygpMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {WshygpMonitorableVariables::governoroutput, "p.u.", "Governor output, component base"},
              {WshygpMonitorableVariables::gate, "p.u.", "Gate position, component base"},
          }},
          .initial_values = {{
              {WshygpInitialValues::pmech, "p.u.", "Mechanical power output"},
              {WshygpInitialValues::speed, "p.u.", "Machine speed deviation"},
              {WshygpInitialValues::pelec, "p.u.", "Machine electrical power"},
              {WshygpInitialValues::paux, "p.u.", "Auxiliary power input"},
              {WshygpInitialValues::pref, "p.u.", "Active-power reference"},
              {WshygpInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(WSHYGP_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
