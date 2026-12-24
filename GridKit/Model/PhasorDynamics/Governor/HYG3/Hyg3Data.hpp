/**
 * @file Hyg3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the HYG3 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the HYG3 governor model.
      enum class Hyg3Parameters : size_t
      {
        Trate,    ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Pmax,     ///< \f$P^{\max}\f$ Maximum gate opening
        Pmin,     ///< \f$P^{\min}\f$ Minimum gate opening
        Cflag,    ///< \f$M_C\f$ Controller selector
        Rgate,    ///< \f$R_\mathrm{gate}\f$ Droop on governor output
        Relec,    ///< \f$R_\mathrm{elec}\f$ Droop on electrical power
        Td,       ///< \f$T_D\f$ Input filter time constant
        Tf,       ///< \f$T_F\f$ Derivative filter time constant
        Tp,       ///< \f$T_P\f$ Gate servo time constant
        Velopen,  ///< \f$V_\mathrm{open}\f$ Maximum gate opening velocity
        Velclose, ///< \f$V_\mathrm{close}\f$ Maximum gate closing velocity, negative
        K1,       ///< \f$K_1\f$ Derivative gain
        K2,       ///< \f$K_2\f$ Proportional gain, or double-derivative gain when Cflag is -1
        Ki,       ///< \f$K_I\f$ Integral gain
        Kg,       ///< \f$K_G\f$ Gate servo gain
        Tt,       ///< \f$T_T\f$ Power feedback time constant
        db1,      ///< \f$D_1\f$ Intentional deadband threshold
        Eps,      ///< \f$\varepsilon\f$ Intentional deadband hysteresis
        db2,      ///< \f$D_2\f$ Unintentional gate deadband
        Tw,       ///< \f$T_W\f$ Water inertia time constant
        At,       ///< \f$A_\mathrm{t}\f$ Turbine gain
        Dturb,    ///< \f$D_\mathrm{turb}\f$ Turbine damping coefficient
        Qnl,      ///< \f$q_\mathrm{NL}\f$ No-load flow at nominal head
        H0,       ///< \f$H_0\f$ Turbine nominal head
        Gv1,      ///< \f$G_V^{(1)}\f$ Gate point 1 of the gate curve
        Pgv1,     ///< \f$P_\mathrm{GV}^{(1)}\f$ Power point 1 of the gate curve
        Gv2,      ///< \f$G_V^{(2)}\f$ Gate point 2 of the gate curve
        Pgv2,     ///< \f$P_\mathrm{GV}^{(2)}\f$ Power point 2 of the gate curve
        Gv3,      ///< \f$G_V^{(3)}\f$ Gate point 3 of the gate curve
        Pgv3,     ///< \f$P_\mathrm{GV}^{(3)}\f$ Power point 3 of the gate curve
        Gv4,      ///< \f$G_V^{(4)}\f$ Gate point 4 of the gate curve
        Pgv4,     ///< \f$P_\mathrm{GV}^{(4)}\f$ Power point 4 of the gate curve
        Gv5,      ///< \f$G_V^{(5)}\f$ Gate point 5 of the gate curve
        Pgv5,     ///< \f$P_\mathrm{GV}^{(5)}\f$ Power point 5 of the gate curve
        Gv6,      ///< \f$G_V^{(6)}\f$ Gate point 6 of the gate curve
        Pgv6,     ///< \f$P_\mathrm{GV}^{(6)}\f$ Power point 6 of the gate curve
      };

      /// Buses for the HYG3 governor model.
      enum class Hyg3Buses : size_t
      {
      };

      /// Signal inputs for the HYG3 governor model.
      enum class Hyg3SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the HYG3 governor model.
      enum class Hyg3SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Hyg3MonitorableVariables : size_t
      {
        pmech,          ///< Mechanical power output (system base)
        governoroutput, ///< Governor output (component base)
        gate,           ///< Gate position (component base)
        flow,           ///< Turbine flow (component base)
        head,           ///< Turbine head (component base)
      };

      /// Initial values for the HYG3 governor model.
      enum class Hyg3InitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for HYG3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Hyg3
       */
      template <typename real_type, typename index_type>
      using Hyg3Data =
          ComponentData<real_type,
                        index_type,
                        Hyg3Parameters,
                        Hyg3Buses,
                        Hyg3SignalInputs,
                        Hyg3SignalOutputs,
                        Hyg3MonitorableVariables,
                        Hyg3InitialValues>;

      /// Type of the manifest of the HYG3 data
      using Hyg3Manifest = ComponentManifest<Hyg3Parameters,
                                             Hyg3Buses,
                                             Hyg3SignalInputs,
                                             Hyg3SignalOutputs,
                                             Hyg3MonitorableVariables,
                                             Hyg3InitialValues>;

      /// Units, symbols and descriptions of the HYG3 data
      inline constexpr Hyg3Manifest HYG3_MANIFEST{
          .class_name     = "Hyg3",
          .description    = "Hydro turbine-governor model with a PID or double-derivative controller and a nonlinear penstock",
          .parameters     = {{
              {Hyg3Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Hyg3Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate opening"},
              {Hyg3Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum gate opening"},
              {Hyg3Parameters::Cflag, "integer", "M_C", "Controller selector"},
              {Hyg3Parameters::Rgate, "p.u.", "R_\\mathrm{gate}", "Droop on governor output"},
              {Hyg3Parameters::Relec, "p.u.", "R_\\mathrm{elec}", "Droop on electrical power"},
              {Hyg3Parameters::Td, "s", "T_D", "Input filter time constant"},
              {Hyg3Parameters::Tf, "s", "T_F", "Derivative filter time constant"},
              {Hyg3Parameters::Tp, "s", "T_P", "Gate servo time constant"},
              {Hyg3Parameters::Velopen, "p.u./s", "V_\\mathrm{open}", "Maximum gate opening velocity"},
              {Hyg3Parameters::Velclose, "p.u./s", "V_\\mathrm{close}", "Maximum gate closing velocity, negative"},
              {Hyg3Parameters::K1, "s", "K_1", "Derivative gain"},
              {Hyg3Parameters::K2, "p.u.", "K_2", "Proportional gain, or double-derivative gain when Cflag is -1"},
              {Hyg3Parameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {Hyg3Parameters::Kg, "p.u./s", "K_G", "Gate servo gain"},
              {Hyg3Parameters::Tt, "s", "T_T", "Power feedback time constant"},
              {Hyg3Parameters::db1, "Hz", "D_1", "Intentional deadband threshold"},
              {Hyg3Parameters::Eps, "Hz", "\\varepsilon", "Intentional deadband hysteresis"},
              {Hyg3Parameters::db2, "MW", "D_2", "Unintentional gate deadband"},
              {Hyg3Parameters::Tw, "s", "T_W", "Water inertia time constant"},
              {Hyg3Parameters::At, "p.u.", "A_\\mathrm{t}", "Turbine gain"},
              {Hyg3Parameters::Dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {Hyg3Parameters::Qnl, "p.u.", "q_\\mathrm{NL}", "No-load flow at nominal head"},
              {Hyg3Parameters::H0, "p.u.", "H_0", "Turbine nominal head"},
              {Hyg3Parameters::Gv1, "p.u.", "G_V^{(1)}", "Gate point 1 of the gate curve"},
              {Hyg3Parameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Power point 1 of the gate curve"},
              {Hyg3Parameters::Gv2, "p.u.", "G_V^{(2)}", "Gate point 2 of the gate curve"},
              {Hyg3Parameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Power point 2 of the gate curve"},
              {Hyg3Parameters::Gv3, "p.u.", "G_V^{(3)}", "Gate point 3 of the gate curve"},
              {Hyg3Parameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Power point 3 of the gate curve"},
              {Hyg3Parameters::Gv4, "p.u.", "G_V^{(4)}", "Gate point 4 of the gate curve"},
              {Hyg3Parameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Power point 4 of the gate curve"},
              {Hyg3Parameters::Gv5, "p.u.", "G_V^{(5)}", "Gate point 5 of the gate curve"},
              {Hyg3Parameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Power point 5 of the gate curve"},
              {Hyg3Parameters::Gv6, "p.u.", "G_V^{(6)}", "Gate point 6 of the gate curve"},
              {Hyg3Parameters::Pgv6, "p.u.", "P_\\mathrm{GV}^{(6)}", "Power point 6 of the gate curve"},
          }},
          .buses          = {},
          .inputs         = {{
              {Hyg3SignalInputs::speed, "Machine speed deviation"},
              {Hyg3SignalInputs::pelec, "Machine electrical power, system base"},
              {Hyg3SignalInputs::pref, "Active-power reference, system base"},
              {Hyg3SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Hyg3SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Hyg3MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Hyg3MonitorableVariables::governoroutput, "p.u.", "Governor output, component base"},
              {Hyg3MonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {Hyg3MonitorableVariables::flow, "p.u.", "Turbine flow, component base"},
              {Hyg3MonitorableVariables::head, "p.u.", "Turbine head, component base"},
          }},
          .initial_values = {{
              {Hyg3InitialValues::pmech, "p.u.", "Mechanical power output"},
              {Hyg3InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Hyg3InitialValues::pelec, "p.u.", "Machine electrical power"},
              {Hyg3InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Hyg3InitialValues::pref, "p.u.", "Active-power reference"},
              {Hyg3InitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(HYG3_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
