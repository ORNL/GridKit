/**
 * @file HygovrData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the HYGOVR governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the HYGOVR governor model.
      enum class HygovrParameters : size_t
      {
        Trate,    ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Pmax,     ///< \f$P^{\max}\f$ Maximum gate opening
        Pmin,     ///< \f$P^{\min}\f$ Minimum gate opening
        R,        ///< \f$R\f$ Permanent droop
        Td,       ///< \f$T_D\f$ Input filter time constant
        T1,       ///< \f$T_1\f$ First lead time constant
        T2,       ///< \f$T_2\f$ First lag time constant
        T3,       ///< \f$T_3\f$ Second lead time constant
        T4,       ///< \f$T_4\f$ Second lag time constant
        T5,       ///< \f$T_5\f$ Third lead time constant
        T6,       ///< \f$T_6\f$ Third lag time constant
        T7,       ///< \f$T_7\f$ Fourth lead time constant
        T8,       ///< \f$T_8\f$ Fourth lag time constant
        Tp,       ///< \f$T_P\f$ Gate servo time constant
        Velopen,  ///< \f$V_\mathrm{open}\f$ Maximum gate opening velocity
        Velclose, ///< \f$V_\mathrm{close}\f$ Maximum gate closing velocity, negative
        Ki,       ///< \f$K_I\f$ Integral gain
        Kg,       ///< \f$K_G\f$ Gate servo gain
        Gmax,     ///< \f$G^{\max}\f$ Maximum governor output
        Gmin,     ///< \f$G^{\min}\f$ Minimum governor output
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

      /// Buses for the HYGOVR governor model.
      enum class HygovrBuses : size_t
      {
      };

      /// Signal inputs for the HYGOVR governor model.
      enum class HygovrSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the HYGOVR governor model.
      enum class HygovrSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class HygovrMonitorableVariables : size_t
      {
        pmech,          ///< Mechanical power output (system base)
        governoroutput, ///< Governor output (component base)
        gate,           ///< Gate position (component base)
        flow,           ///< Turbine flow (component base)
        head,           ///< Turbine head (component base)
      };

      /// Initial values for the HYGOVR governor model.
      enum class HygovrInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for HYGOVR: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Hygovr
       */
      template <typename real_type, typename index_type>
      using HygovrData =
          ComponentData<real_type,
                        index_type,
                        HygovrParameters,
                        HygovrBuses,
                        HygovrSignalInputs,
                        HygovrSignalOutputs,
                        HygovrMonitorableVariables,
                        HygovrInitialValues>;

      /// Type of the manifest of the HYGOVR data
      using HygovrManifest = ComponentManifest<HygovrParameters,
                                               HygovrBuses,
                                               HygovrSignalInputs,
                                               HygovrSignalOutputs,
                                               HygovrMonitorableVariables,
                                               HygovrInitialValues>;

      /// Units, symbols and descriptions of the HYGOVR data
      inline constexpr HygovrManifest HYGOVR_MANIFEST{
          .class_name     = "Hygovr",
          .description    = "Fourth-order lead-lag hydro turbine-governor model with a nonlinear penstock",
          .parameters     = {{
              {HygovrParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {HygovrParameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate opening"},
              {HygovrParameters::Pmin, "p.u.", "P^{\\min}", "Minimum gate opening"},
              {HygovrParameters::R, "p.u.", "R", "Permanent droop"},
              {HygovrParameters::Td, "s", "T_D", "Input filter time constant"},
              {HygovrParameters::T1, "s", "T_1", "First lead time constant"},
              {HygovrParameters::T2, "s", "T_2", "First lag time constant"},
              {HygovrParameters::T3, "s", "T_3", "Second lead time constant"},
              {HygovrParameters::T4, "s", "T_4", "Second lag time constant"},
              {HygovrParameters::T5, "s", "T_5", "Third lead time constant"},
              {HygovrParameters::T6, "s", "T_6", "Third lag time constant"},
              {HygovrParameters::T7, "s", "T_7", "Fourth lead time constant"},
              {HygovrParameters::T8, "s", "T_8", "Fourth lag time constant"},
              {HygovrParameters::Tp, "s", "T_P", "Gate servo time constant"},
              {HygovrParameters::Velopen, "p.u./s", "V_\\mathrm{open}", "Maximum gate opening velocity"},
              {HygovrParameters::Velclose, "p.u./s", "V_\\mathrm{close}", "Maximum gate closing velocity, negative"},
              {HygovrParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {HygovrParameters::Kg, "p.u./s", "K_G", "Gate servo gain"},
              {HygovrParameters::Gmax, "p.u.", "G^{\\max}", "Maximum governor output"},
              {HygovrParameters::Gmin, "p.u.", "G^{\\min}", "Minimum governor output"},
              {HygovrParameters::Tt, "s", "T_T", "Power feedback time constant"},
              {HygovrParameters::db1, "Hz", "D_1", "Intentional deadband threshold"},
              {HygovrParameters::Eps, "Hz", "\\varepsilon", "Intentional deadband hysteresis"},
              {HygovrParameters::db2, "MW", "D_2", "Unintentional gate deadband"},
              {HygovrParameters::Tw, "s", "T_W", "Water inertia time constant"},
              {HygovrParameters::At, "p.u.", "A_\\mathrm{t}", "Turbine gain"},
              {HygovrParameters::Dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {HygovrParameters::Qnl, "p.u.", "q_\\mathrm{NL}", "No-load flow at nominal head"},
              {HygovrParameters::H0, "p.u.", "H_0", "Turbine nominal head"},
              {HygovrParameters::Gv1, "p.u.", "G_V^{(1)}", "Gate point 1 of the gate curve"},
              {HygovrParameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Power point 1 of the gate curve"},
              {HygovrParameters::Gv2, "p.u.", "G_V^{(2)}", "Gate point 2 of the gate curve"},
              {HygovrParameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Power point 2 of the gate curve"},
              {HygovrParameters::Gv3, "p.u.", "G_V^{(3)}", "Gate point 3 of the gate curve"},
              {HygovrParameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Power point 3 of the gate curve"},
              {HygovrParameters::Gv4, "p.u.", "G_V^{(4)}", "Gate point 4 of the gate curve"},
              {HygovrParameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Power point 4 of the gate curve"},
              {HygovrParameters::Gv5, "p.u.", "G_V^{(5)}", "Gate point 5 of the gate curve"},
              {HygovrParameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Power point 5 of the gate curve"},
              {HygovrParameters::Gv6, "p.u.", "G_V^{(6)}", "Gate point 6 of the gate curve"},
              {HygovrParameters::Pgv6, "p.u.", "P_\\mathrm{GV}^{(6)}", "Power point 6 of the gate curve"},
          }},
          .buses          = {},
          .inputs         = {{
              {HygovrSignalInputs::speed, "Machine speed deviation"},
              {HygovrSignalInputs::pelec, "Machine electrical power, system base"},
              {HygovrSignalInputs::pref, "Active-power reference, system base"},
              {HygovrSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {HygovrSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {HygovrMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {HygovrMonitorableVariables::governoroutput, "p.u.", "Governor output, component base"},
              {HygovrMonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {HygovrMonitorableVariables::flow, "p.u.", "Turbine flow, component base"},
              {HygovrMonitorableVariables::head, "p.u.", "Turbine head, component base"},
          }},
          .initial_values = {{
              {HygovrInitialValues::pmech, "p.u.", "Mechanical power output"},
              {HygovrInitialValues::speed, "p.u.", "Machine speed deviation"},
              {HygovrInitialValues::pelec, "p.u.", "Machine electrical power"},
              {HygovrInitialValues::paux, "p.u.", "Auxiliary power input"},
              {HygovrInitialValues::pref, "p.u.", "Active-power reference"},
              {HygovrInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(HYGOVR_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
