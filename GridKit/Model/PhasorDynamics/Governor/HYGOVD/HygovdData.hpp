/**
 * @file HygovdData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the HYGOVD governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the HYGOVD governor model.
      enum class HygovdParameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Rperm, ///< \f$R_\mathrm{perm}\f$ Permanent droop
        Rtemp, ///< \f$R_\mathrm{temp}\f$ Temporary droop
        Tr,    ///< \f$T_\mathrm{r}\f$ Temporary-droop reset time constant
        Tf,    ///< \f$T_\mathrm{f}\f$ Governor error filter time constant
        Tg,    ///< \f$T_\mathrm{g}\f$ Gate servo time constant
        Velm,  ///< \f$V_\mathrm{elm}\f$ Maximum desired-gate velocity
        Gmax,  ///< \f$G^{\max}\f$ Maximum gate position
        Gmin,  ///< \f$G^{\min}\f$ Minimum gate position
        Tw,    ///< \f$T_\mathrm{w}\f$ Water inertia time constant
        At,    ///< \f$A_\mathrm{t}\f$ Turbine gain
        Dturb, ///< \f$D_\mathrm{turb}\f$ Turbine damping coefficient
        Qnl,   ///< \f$q_\mathrm{NL}\f$ No-load flow at nominal head
        Tn,    ///< \f$T_\mathrm{n}\f$ Speed lead-lag numerator time constant
        Tnp,   ///< \f$T_\mathrm{np}\f$ Speed lead-lag denominator time constant
        db1,   ///< \f$D_\omega\f$ Type 1 speed deadband threshold
        db2,   ///< \f$D_2\f$ Gate backlash width
        Hdam,  ///< \f$H_\mathrm{dam}\f$ Head available at the dam
        Gv0,   ///< \f$G_V^{(0)}\f$ Gate point 0 of the gate curve
        Gv1,   ///< \f$G_V^{(1)}\f$ Gate point 1 of the gate curve
        Gv2,   ///< \f$G_V^{(2)}\f$ Gate point 2 of the gate curve
        Gv3,   ///< \f$G_V^{(3)}\f$ Gate point 3 of the gate curve
        Gv4,   ///< \f$G_V^{(4)}\f$ Gate point 4 of the gate curve
        Gv5,   ///< \f$G_V^{(5)}\f$ Gate point 5 of the gate curve
        Pgv0,  ///< \f$P_\mathrm{GV}^{(0)}\f$ Power point 0 of the gate curve
        Pgv1,  ///< \f$P_\mathrm{GV}^{(1)}\f$ Power point 1 of the gate curve
        Pgv2,  ///< \f$P_\mathrm{GV}^{(2)}\f$ Power point 2 of the gate curve
        Pgv3,  ///< \f$P_\mathrm{GV}^{(3)}\f$ Power point 3 of the gate curve
        Pgv4,  ///< \f$P_\mathrm{GV}^{(4)}\f$ Power point 4 of the gate curve
        Pgv5,  ///< \f$P_\mathrm{GV}^{(5)}\f$ Power point 5 of the gate curve
        dbH,   ///< \f$D_H\f$ Upper speed deadband
        dbL,   ///< \f$D_L\f$ Lower speed deadband
      };

      /// Buses for the HYGOVD governor model.
      enum class HygovdBuses : size_t
      {
      };

      /// Signal inputs for the HYGOVD governor model.
      enum class HygovdSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the HYGOVD governor model.
      enum class HygovdSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class HygovdMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power output (system base)
        filter,      ///< Governor error filter output (component base)
        desiredgate, ///< Desired gate position (component base)
        gate,        ///< Gate position (component base)
        flow,        ///< Turbine flow (component base)
        head,        ///< Turbine head (component base)
      };

      /// Initial values for the HYGOVD governor model.
      enum class HygovdInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for HYGOVD: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Hygovd
       */
      template <typename real_type, typename index_type>
      using HygovdData =
          ComponentData<real_type,
                        index_type,
                        HygovdParameters,
                        HygovdBuses,
                        HygovdSignalInputs,
                        HygovdSignalOutputs,
                        HygovdMonitorableVariables,
                        HygovdInitialValues>;

      /// Type of the manifest of the HYGOVD data
      using HygovdManifest = ComponentManifest<HygovdParameters,
                                               HygovdBuses,
                                               HygovdSignalInputs,
                                               HygovdSignalOutputs,
                                               HygovdMonitorableVariables,
                                               HygovdInitialValues>;

      /// Units, symbols and descriptions of the HYGOVD data
      inline constexpr HygovdManifest HYGOVD_MANIFEST{
          .class_name     = "Hygovd",
          .description    = "Hydro turbine-governor model with a speed deadband, temporary droop and a nonlinear penstock",
          .parameters     = {{
              {HygovdParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {HygovdParameters::Rperm, "p.u.", "R_\\mathrm{perm}", "Permanent droop"},
              {HygovdParameters::Rtemp, "p.u.", "R_\\mathrm{temp}", "Temporary droop"},
              {HygovdParameters::Tr, "s", "T_\\mathrm{r}", "Temporary-droop reset time constant"},
              {HygovdParameters::Tf, "s", "T_\\mathrm{f}", "Governor error filter time constant"},
              {HygovdParameters::Tg, "s", "T_\\mathrm{g}", "Gate servo time constant"},
              {HygovdParameters::Velm, "p.u./s", "V_\\mathrm{elm}", "Maximum desired-gate velocity"},
              {HygovdParameters::Gmax, "p.u.", "G^{\\max}", "Maximum gate position"},
              {HygovdParameters::Gmin, "p.u.", "G^{\\min}", "Minimum gate position"},
              {HygovdParameters::Tw, "s", "T_\\mathrm{w}", "Water inertia time constant"},
              {HygovdParameters::At, "p.u.", "A_\\mathrm{t}", "Turbine gain"},
              {HygovdParameters::Dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {HygovdParameters::Qnl, "p.u.", "q_\\mathrm{NL}", "No-load flow at nominal head"},
              {HygovdParameters::Tn, "s", "T_\\mathrm{n}", "Speed lead-lag numerator time constant"},
              {HygovdParameters::Tnp, "s", "T_\\mathrm{np}", "Speed lead-lag denominator time constant"},
              {HygovdParameters::db1, "p.u.", "D_\\omega", "Type 1 speed deadband threshold"},
              {HygovdParameters::db2, "p.u.", "D_2", "Gate backlash width"},
              {HygovdParameters::Hdam, "p.u.", "H_\\mathrm{dam}", "Head available at the dam"},
              {HygovdParameters::Gv0, "p.u.", "G_V^{(0)}", "Gate point 0 of the gate curve"},
              {HygovdParameters::Gv1, "p.u.", "G_V^{(1)}", "Gate point 1 of the gate curve"},
              {HygovdParameters::Gv2, "p.u.", "G_V^{(2)}", "Gate point 2 of the gate curve"},
              {HygovdParameters::Gv3, "p.u.", "G_V^{(3)}", "Gate point 3 of the gate curve"},
              {HygovdParameters::Gv4, "p.u.", "G_V^{(4)}", "Gate point 4 of the gate curve"},
              {HygovdParameters::Gv5, "p.u.", "G_V^{(5)}", "Gate point 5 of the gate curve"},
              {HygovdParameters::Pgv0, "p.u.", "P_\\mathrm{GV}^{(0)}", "Power point 0 of the gate curve"},
              {HygovdParameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Power point 1 of the gate curve"},
              {HygovdParameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Power point 2 of the gate curve"},
              {HygovdParameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Power point 3 of the gate curve"},
              {HygovdParameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Power point 4 of the gate curve"},
              {HygovdParameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Power point 5 of the gate curve"},
              {HygovdParameters::dbH, "p.u.", "D_H", "Upper speed deadband"},
              {HygovdParameters::dbL, "p.u.", "D_L", "Lower speed deadband"},
          }},
          .buses          = {},
          .inputs         = {{
              {HygovdSignalInputs::speed, "Machine speed deviation"},
              {HygovdSignalInputs::pref, "Active-power reference, system base"},
              {HygovdSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {HygovdSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {HygovdMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {HygovdMonitorableVariables::filter, "p.u.", "Governor error filter output, component base"},
              {HygovdMonitorableVariables::desiredgate, "p.u.", "Desired gate position, component base"},
              {HygovdMonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {HygovdMonitorableVariables::flow, "p.u.", "Turbine flow, component base"},
              {HygovdMonitorableVariables::head, "p.u.", "Turbine head, component base"},
          }},
          .initial_values = {{
              {HygovdInitialValues::pmech, "p.u.", "Mechanical power output"},
              {HygovdInitialValues::speed, "p.u.", "Machine speed deviation"},
              {HygovdInitialValues::paux, "p.u.", "Auxiliary power input"},
              {HygovdInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(HYGOVD_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
