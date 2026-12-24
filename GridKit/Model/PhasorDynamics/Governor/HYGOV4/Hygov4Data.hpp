/**
 * @file Hygov4Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the HYGOV4 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the HYGOV4 governor model.
      enum class Hygov4Parameters : size_t
      {
        Trate,  ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Tg,     ///< \f$T_G\f$ Gate servo time constant
        Tp,     ///< \f$T_P\f$ Error filter time constant
        Uo,     ///< \f$U_O\f$ Maximum gate opening velocity
        Uc,     ///< \f$U_C\f$ Maximum gate closing velocity
        Pmax,   ///< \f$P^{\max}\f$ Maximum gate opening
        Pmin,   ///< \f$P^{\min}\f$ Minimum gate opening
        Rperm,  ///< \f$R_\mathrm{perm}\f$ Permanent droop
        Rtemp,  ///< \f$R_\mathrm{temp}\f$ Temporary droop
        Tr,     ///< \f$T_R\f$ Washout time constant
        Tw,     ///< \f$T_W\f$ Water inertia time constant
        At,     ///< \f$A_\mathrm{t}\f$ Turbine gain
        Dturb,  ///< \f$D_\mathrm{turb}\f$ Turbine damping coefficient
        Hdam,   ///< \f$H_\mathrm{dam}\f$ Head available at the dam
        Qnl,    ///< \f$q_\mathrm{NL}\f$ No-load flow at nominal head
        db1,    ///< \f$D_1\f$ Speed deadband half-width
        Eps,    ///< \f$\varepsilon\f$ Speed deadband hysteresis
        db2,    ///< \f$D_2\f$ Gate backlash width
        Gv0,    ///< \f$G_V^{(0)}\f$ Gate point 0 of the gate curve
        Pgv0,   ///< \f$P_\mathrm{GV}^{(0)}\f$ Power point 0 of the gate curve
        Gv1,    ///< \f$G_V^{(1)}\f$ Gate point 1 of the gate curve
        Pgv1,   ///< \f$P_\mathrm{GV}^{(1)}\f$ Power point 1 of the gate curve
        Gv2,    ///< \f$G_V^{(2)}\f$ Gate point 2 of the gate curve
        Pgv2,   ///< \f$P_\mathrm{GV}^{(2)}\f$ Power point 2 of the gate curve
        Gv3,    ///< \f$G_V^{(3)}\f$ Gate point 3 of the gate curve
        Pgv3,   ///< \f$P_\mathrm{GV}^{(3)}\f$ Power point 3 of the gate curve
        Gv4,    ///< \f$G_V^{(4)}\f$ Gate point 4 of the gate curve
        Pgv4,   ///< \f$P_\mathrm{GV}^{(4)}\f$ Power point 4 of the gate curve
        Gv5,    ///< \f$G_V^{(5)}\f$ Gate point 5 of the gate curve
        Pgv5,   ///< \f$P_\mathrm{GV}^{(5)}\f$ Power point 5 of the gate curve
        Hdam1,  ///< \f$H_\mathrm{dam}^{(1)}\f$ Second value of the head at the dam
        Bgv0,   ///< \f$B_V^{(0)}\f$ Kaplan blade servo point 0
        Bgv1,   ///< \f$B_V^{(1)}\f$ Kaplan blade servo point 1
        Bgv2,   ///< \f$B_V^{(2)}\f$ Kaplan blade servo point 2
        Bgv3,   ///< \f$B_V^{(3)}\f$ Kaplan blade servo point 3
        Bgv4,   ///< \f$B_V^{(4)}\f$ Kaplan blade servo point 4
        Bgv5,   ///< \f$B_V^{(5)}\f$ Kaplan blade servo point 5
        Bmax,   ///< \f$B^{\max}\f$ Maximum blade adjustment factor
        Tblade, ///< \f$T_\mathrm{blade}\f$ Blade servo time constant
      };

      /// Buses for the HYGOV4 governor model.
      enum class Hygov4Buses : size_t
      {
      };

      /// Signal inputs for the HYGOV4 governor model.
      enum class Hygov4SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the HYGOV4 governor model.
      enum class Hygov4SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Hygov4MonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        gate,  ///< Gate position (component base)
        flow,  ///< Turbine flow (component base)
        head,  ///< Turbine head (component base)
      };

      /// Initial values for the HYGOV4 governor model.
      enum class Hygov4InitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for HYGOV4: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Hygov4
       */
      template <typename real_type, typename index_type>
      using Hygov4Data =
          ComponentData<real_type,
                        index_type,
                        Hygov4Parameters,
                        Hygov4Buses,
                        Hygov4SignalInputs,
                        Hygov4SignalOutputs,
                        Hygov4MonitorableVariables,
                        Hygov4InitialValues>;

      /// Type of the manifest of the HYGOV4 data
      using Hygov4Manifest = ComponentManifest<Hygov4Parameters,
                                               Hygov4Buses,
                                               Hygov4SignalInputs,
                                               Hygov4SignalOutputs,
                                               Hygov4MonitorableVariables,
                                               Hygov4InitialValues>;

      /// Units, symbols and descriptions of the HYGOV4 data
      inline constexpr Hygov4Manifest HYGOV4_MANIFEST{
          .class_name     = "Hygov4",
          .description    = "Hydro turbine-governor model with permanent and temporary droop and a nonlinear penstock",
          .parameters     = {{
              {Hygov4Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Hygov4Parameters::Tg, "s", "T_G", "Gate servo time constant"},
              {Hygov4Parameters::Tp, "s", "T_P", "Error filter time constant"},
              {Hygov4Parameters::Uo, "p.u./s", "U_O", "Maximum gate opening velocity"},
              {Hygov4Parameters::Uc, "p.u./s", "U_C", "Maximum gate closing velocity"},
              {Hygov4Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate opening"},
              {Hygov4Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum gate opening"},
              {Hygov4Parameters::Rperm, "p.u.", "R_\\mathrm{perm}", "Permanent droop"},
              {Hygov4Parameters::Rtemp, "p.u.", "R_\\mathrm{temp}", "Temporary droop"},
              {Hygov4Parameters::Tr, "s", "T_R", "Washout time constant"},
              {Hygov4Parameters::Tw, "s", "T_W", "Water inertia time constant"},
              {Hygov4Parameters::At, "p.u.", "A_\\mathrm{t}", "Turbine gain"},
              {Hygov4Parameters::Dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {Hygov4Parameters::Hdam, "p.u.", "H_\\mathrm{dam}", "Head available at the dam"},
              {Hygov4Parameters::Qnl, "p.u.", "q_\\mathrm{NL}", "No-load flow at nominal head"},
              {Hygov4Parameters::db1, "Hz", "D_1", "Speed deadband half-width"},
              {Hygov4Parameters::Eps, "Hz", "\\varepsilon", "Speed deadband hysteresis"},
              {Hygov4Parameters::db2, "MW", "D_2", "Gate backlash width"},
              {Hygov4Parameters::Gv0, "p.u.", "G_V^{(0)}", "Gate point 0 of the gate curve"},
              {Hygov4Parameters::Pgv0, "p.u.", "P_\\mathrm{GV}^{(0)}", "Power point 0 of the gate curve"},
              {Hygov4Parameters::Gv1, "p.u.", "G_V^{(1)}", "Gate point 1 of the gate curve"},
              {Hygov4Parameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Power point 1 of the gate curve"},
              {Hygov4Parameters::Gv2, "p.u.", "G_V^{(2)}", "Gate point 2 of the gate curve"},
              {Hygov4Parameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Power point 2 of the gate curve"},
              {Hygov4Parameters::Gv3, "p.u.", "G_V^{(3)}", "Gate point 3 of the gate curve"},
              {Hygov4Parameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Power point 3 of the gate curve"},
              {Hygov4Parameters::Gv4, "p.u.", "G_V^{(4)}", "Gate point 4 of the gate curve"},
              {Hygov4Parameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Power point 4 of the gate curve"},
              {Hygov4Parameters::Gv5, "p.u.", "G_V^{(5)}", "Gate point 5 of the gate curve"},
              {Hygov4Parameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Power point 5 of the gate curve"},
              {Hygov4Parameters::Hdam1, "p.u.", "H_\\mathrm{dam}^{(1)}", "Second value of the head at the dam"},
              {Hygov4Parameters::Bgv0, "p.u.", "B_V^{(0)}", "Kaplan blade servo point 0"},
              {Hygov4Parameters::Bgv1, "p.u.", "B_V^{(1)}", "Kaplan blade servo point 1"},
              {Hygov4Parameters::Bgv2, "p.u.", "B_V^{(2)}", "Kaplan blade servo point 2"},
              {Hygov4Parameters::Bgv3, "p.u.", "B_V^{(3)}", "Kaplan blade servo point 3"},
              {Hygov4Parameters::Bgv4, "p.u.", "B_V^{(4)}", "Kaplan blade servo point 4"},
              {Hygov4Parameters::Bgv5, "p.u.", "B_V^{(5)}", "Kaplan blade servo point 5"},
              {Hygov4Parameters::Bmax, "p.u.", "B^{\\max}", "Maximum blade adjustment factor"},
              {Hygov4Parameters::Tblade, "s", "T_\\mathrm{blade}", "Blade servo time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {Hygov4SignalInputs::speed, "Machine speed deviation"},
              {Hygov4SignalInputs::pref, "Active-power reference, system base"},
              {Hygov4SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Hygov4SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Hygov4MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Hygov4MonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {Hygov4MonitorableVariables::flow, "p.u.", "Turbine flow, component base"},
              {Hygov4MonitorableVariables::head, "p.u.", "Turbine head, component base"},
          }},
          .initial_values = {{
              {Hygov4InitialValues::pmech, "p.u.", "Mechanical power output"},
              {Hygov4InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Hygov4InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Hygov4InitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(HYGOV4_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
