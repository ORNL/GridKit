/**
 * @file HygovData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the HYGOV governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the HYGOV governor model.
      enum class HygovParameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Rperm, ///< \f$R_{\mathrm{perm}}\f$ Permanent droop
        Rtemp, ///< \f$R_{\mathrm{temp}}\f$ Temporary droop
        Tr,    ///< \f$T_r\f$ Temporary-droop reset time constant
        Tf,    ///< \f$T_f\f$ Governor error filter time constant
        Tg,    ///< \f$T_g\f$ Gate servo time constant
        Velm,  ///< \f$V_{\mathrm{elm}}\f$ Maximum desired-gate velocity magnitude
        Gmax,  ///< \f$G^{\max}\f$ Configured upper gate response limit
        Gmin,  ///< \f$G^{\min}\f$ Configured lower gate response limit
        Tw,    ///< \f$T_w\f$ Water inertia time constant
        At,    ///< \f$A_t\f$ Turbine gain
        Dturb, ///< \f$D_{\mathrm{turb}}\f$ Turbine damping coefficient
        Qnl,   ///< \f$q_{\mathrm{NL}}\f$ No-load flow at nominal head
        Tn,    ///< \f$T_n\f$ Speed lead-lag numerator time constant
        Tnp,   ///< \f$T_{\mathrm{np}}\f$ Speed lead-lag denominator time constant
        db1,   ///< \f$D_{\omega}\f$ Type 1 speed deadband threshold
        db2,   ///< \f$D_2\f$ Unsupported mechanical backlash. Nonzero values warn and are ignored
        Hdam,  ///< \f$H_{\mathrm{dam}}\f$ Head available at dam
        Gv0,   ///< \f$G_V^{(0)}\f$ Gate point 0
        Gv1,   ///< \f$G_V^{(1)}\f$ Gate point 1
        Gv2,   ///< \f$G_V^{(2)}\f$ Gate point 2
        Gv3,   ///< \f$G_V^{(3)}\f$ Gate point 3
        Gv4,   ///< \f$G_V^{(4)}\f$ Gate point 4
        Gv5,   ///< \f$G_V^{(5)}\f$ Gate point 5
        Pgv0,  ///< \f$P_{\mathrm{GV}}^{(0)}\f$ Power point 0
        Pgv1,  ///< \f$P_{\mathrm{GV}}^{(1)}\f$ Power point 1
        Pgv2,  ///< \f$P_{\mathrm{GV}}^{(2)}\f$ Power point 2
        Pgv3,  ///< \f$P_{\mathrm{GV}}^{(3)}\f$ Power point 3
        Pgv4,  ///< \f$P_{\mathrm{GV}}^{(4)}\f$ Power point 4
        Pgv5,  ///< \f$P_{\mathrm{GV}}^{(5)}\f$ Power point 5
      };

      /// Buses for the HYGOV governor model.
      enum class HygovBuses : size_t
      {
      };

      /// Signal inputs for the HYGOV governor model.
      enum class HygovSignalInputs : size_t
      {
        speed, ///< Optional machine speed-deviation signal ID
        pref,  ///< Optional active-power/load reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the HYGOV governor model.
      enum class HygovSignalOutputs : size_t
      {
        pmech, ///< Required mechanical-power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class HygovMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power output on system base
        filter,      ///< Governor error filter output on component base
        desiredgate, ///< Desired-gate position on component base
        gate,        ///< Gate position on component base
        flow,        ///< Turbine flow on component base
        head,        ///< Turbine head on component base
      };

      /// Initial values for the HYGOV governor model.
      enum class HygovInitialValues : size_t
      {
        pmech,
        speed,
        paux,
        pref,
        gate, ///< Gate position [p.u.]
      };

      /**
       * @brief Model data for HYGOV: parameters, optional input signals, the
       *        required mechanical-power output, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Hygov
       */
      template <typename real_type, typename index_type>
      using HygovData =
          ComponentData<real_type,
                        index_type,
                        HygovParameters,
                        HygovBuses,
                        HygovSignalInputs,
                        HygovSignalOutputs,
                        HygovMonitorableVariables,
                        HygovInitialValues>;

      /// Type of the manifest of the HYGOV data
      using HygovManifest = ComponentManifest<HygovParameters,
                                              HygovBuses,
                                              HygovSignalInputs,
                                              HygovSignalOutputs,
                                              HygovMonitorableVariables,
                                              HygovInitialValues>;

      /// Units, symbols and descriptions of the HYGOV data
      inline constexpr HygovManifest HYGOV_MANIFEST{
          .class_name     = "Hygov",
          .description    = "Hydro turbine-governor model with temporary droop and a single penstock",
          .parameters     = {{
              {HygovParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {HygovParameters::Rperm, "p.u.", "R_{\\mathrm{perm}}", "Permanent droop"},
              {HygovParameters::Rtemp, "p.u.", "R_{\\mathrm{temp}}", "Temporary droop"},
              {HygovParameters::Tr, "s", "T_\\mathrm{r}", "Temporary-droop reset time constant"},
              {HygovParameters::Tf, "s", "T_\\mathrm{f}", "Governor error filter time constant"},
              {HygovParameters::Tg, "s", "T_\\mathrm{g}", "Gate servo time constant"},
              {HygovParameters::Velm, "p.u./s", "V_{\\mathrm{elm}}", "Maximum desired-gate velocity magnitude"},
              {HygovParameters::Gmax, "p.u.", "G^{\\max}", "Configured upper gate response limit"},
              {HygovParameters::Gmin, "p.u.", "G^{\\min}", "Configured lower gate response limit"},
              {HygovParameters::Tw, "s", "T_\\mathrm{w}", "Water inertia time constant"},
              {HygovParameters::At, "p.u.", "A_\\mathrm{t}", "Turbine gain"},
              {HygovParameters::Dturb, "p.u.", "D_{\\mathrm{turb}}", "Turbine damping coefficient"},
              {HygovParameters::Qnl, "p.u.", "q_{\\mathrm{NL}}", "No-load flow at nominal head"},
              {HygovParameters::Tn, "s", "T_\\mathrm{n}", "Speed lead-lag numerator time constant"},
              {HygovParameters::Tnp, "s", "T_{\\mathrm{np}}", "Speed lead-lag denominator time constant"},
              {HygovParameters::db1, "p.u.", "D_{\\omega}", "Type 1 speed deadband threshold"},
              {HygovParameters::db2, "p.u.", "D_2", "Unsupported mechanical backlash deadband"},
              {HygovParameters::Hdam, "p.u.", "H_{\\mathrm{dam}}", "Configured dam head"},
              {HygovParameters::Gv0, "p.u.", "G_V^{(0)}", "Gate point 0 of the gate-power curve"},
              {HygovParameters::Gv1, "p.u.", "G_V^{(1)}", "Gate point 1 of the gate-power curve"},
              {HygovParameters::Gv2, "p.u.", "G_V^{(2)}", "Gate point 2 of the gate-power curve"},
              {HygovParameters::Gv3, "p.u.", "G_V^{(3)}", "Gate point 3 of the gate-power curve"},
              {HygovParameters::Gv4, "p.u.", "G_V^{(4)}", "Gate point 4 of the gate-power curve"},
              {HygovParameters::Gv5, "p.u.", "G_V^{(5)}", "Gate point 5 of the gate-power curve"},
              {HygovParameters::Pgv0, "p.u.", "P_{\\mathrm{GV}}^{(0)}", "Power point 0 of the gate-power curve"},
              {HygovParameters::Pgv1, "p.u.", "P_{\\mathrm{GV}}^{(1)}", "Power point 1 of the gate-power curve"},
              {HygovParameters::Pgv2, "p.u.", "P_{\\mathrm{GV}}^{(2)}", "Power point 2 of the gate-power curve"},
              {HygovParameters::Pgv3, "p.u.", "P_{\\mathrm{GV}}^{(3)}", "Power point 3 of the gate-power curve"},
              {HygovParameters::Pgv4, "p.u.", "P_{\\mathrm{GV}}^{(4)}", "Power point 4 of the gate-power curve"},
              {HygovParameters::Pgv5, "p.u.", "P_{\\mathrm{GV}}^{(5)}", "Power point 5 of the gate-power curve"},
          }},
          .buses          = {},
          .inputs         = {{
              {HygovSignalInputs::speed, "Machine speed deviation"},
              {HygovSignalInputs::pref, "Active-power/load reference on system base"},
              {HygovSignalInputs::paux, "Auxiliary power input on system base"},
          }},
          .outputs        = {{
              {HygovSignalOutputs::pmech, "Mechanical power output, system base"},
          }},
          .monitors       = {{
              {HygovMonitorableVariables::pmech, "p.u.", "Mechanical-power output, system base"},
              {HygovMonitorableVariables::filter, "p.u.", "Governor error filter output, component base"},
              {HygovMonitorableVariables::desiredgate, "p.u.", "Desired-gate position, component base"},
              {HygovMonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {HygovMonitorableVariables::flow, "p.u.", "Turbine flow, component base"},
              {HygovMonitorableVariables::head, "p.u.", "Turbine head, component base"},
          }},
          .initial_values = {{
              {HygovInitialValues::pmech, "p.u.", "Initial mechanical power on system base"},
              {HygovInitialValues::speed, "p.u.", "Machine speed deviation"},
              {HygovInitialValues::paux, "p.u.", "Auxiliary power on system base"},
              {HygovInitialValues::pref, "p.u.", "Active-power reference on system base"},
              {HygovInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(HYGOV_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
