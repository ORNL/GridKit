/**
 * @file HygovData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the HYGOV turbine-governor data.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ComponentManifest.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Parameters of a `Hygov`
      enum class HygovParameters : size_t
      {
        Trate, ///< Turbine-rating power base
        Rperm, ///< Permanent droop
        Rtemp, ///< Temporary droop
        Tr,    ///< Temporary-droop reset time constant
        Tf,    ///< Governor error filter time constant
        Tg,    ///< Gate servo time constant
        Velm,  ///< Maximum desired-gate velocity magnitude
        Gmax,  ///< Upper gate response limit
        Gmin,  ///< Lower gate response limit
        Tw,    ///< Water inertia time constant
        At,    ///< Turbine gain
        Dturb, ///< Turbine damping coefficient
        Qnl,   ///< No-load flow at nominal head
        Tn,    ///< Speed lead-lag numerator time constant
        Tnp,   ///< Speed lead-lag denominator time constant
        db1,   ///< Type 1 speed deadband threshold
        db2,   ///< Mechanical backlash, which is not supported
        Hdam,  ///< Head available at the dam
        Gv0,   ///< Gate point 0 of the gate-power curve
        Gv1,   ///< Gate point 1 of the gate-power curve
        Gv2,   ///< Gate point 2 of the gate-power curve
        Gv3,   ///< Gate point 3 of the gate-power curve
        Gv4,   ///< Gate point 4 of the gate-power curve
        Gv5,   ///< Gate point 5 of the gate-power curve
        Pgv0,  ///< Power point 0 of the gate-power curve
        Pgv1,  ///< Power point 1 of the gate-power curve
        Pgv2,  ///< Power point 2 of the gate-power curve
        Pgv3,  ///< Power point 3 of the gate-power curve
        Pgv4,  ///< Power point 4 of the gate-power curve
        Pgv5,  ///< Power point 5 of the gate-power curve
      };

      /// Buses of a `Hygov`
      enum class HygovBuses : size_t
      {
      };

      /// Signal inputs of a `Hygov`
      enum class HygovSignalInputs : size_t
      {
        speed, ///< Machine speed deviation
        pref,  ///< Active-power/load reference on system base
        paux,  ///< Auxiliary power on system base
      };

      /// Signal outputs of a `Hygov`
      enum class HygovSignalOutputs : size_t
      {
        pmech, ///< Mechanical power on system base
      };

      /// Monitorable variables of a `Hygov`
      enum class HygovMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power on system base
        filter,      ///< Governor error filter output on component base
        desiredgate, ///< Desired-gate position on component base
        gate,        ///< Gate position on component base
        flow,        ///< Turbine flow on component base
        head,        ///< Turbine head on component base
      };

      /// Initial values of a `Hygov`
      enum class HygovInitialValues : size_t
      {
        speed, ///< Machine speed deviation
        pref,  ///< Active-power/load reference on system base
        paux,  ///< Auxiliary power on system base
        pmech, ///< Mechanical power on system base
        gate,  ///< Gate position on the turbine base
      };

      /// Type of the manifest of a `Hygov`
      using HygovManifest = ComponentManifest<HygovParameters,
                                              HygovBuses,
                                              HygovSignalInputs,
                                              HygovSignalOutputs,
                                              HygovMonitorableVariables,
                                              HygovInitialValues>;

      /// Units, symbols and descriptions of a `Hygov`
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
              {HygovParameters::Gmax, "p.u.", "G^{\\max}", "Upper gate response limit"},
              {HygovParameters::Gmin, "p.u.", "G^{\\min}", "Lower gate response limit"},
              {HygovParameters::Tw, "s", "T_\\mathrm{w}", "Water inertia time constant"},
              {HygovParameters::At, "p.u.", "A_\\mathrm{t}", "Turbine gain"},
              {HygovParameters::Dturb, "p.u.", "D_{\\mathrm{turb}}", "Turbine damping coefficient"},
              {HygovParameters::Qnl, "p.u.", "q_{\\mathrm{NL}}", "No-load flow at nominal head"},
              {HygovParameters::Tn, "s", "T_\\mathrm{n}", "Speed lead-lag numerator time constant"},
              {HygovParameters::Tnp, "s", "T_{\\mathrm{np}}", "Speed lead-lag denominator time constant"},
              {HygovParameters::db1, "p.u.", "D_{\\omega}", "Type 1 speed deadband threshold"},
              {HygovParameters::db2, "p.u.", "D_2", "Mechanical backlash, which is not supported"},
              {HygovParameters::Hdam, "p.u.", "H_{\\mathrm{dam}}", "Head available at the dam"},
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
              {HygovSignalInputs::paux, "Auxiliary power on system base"},
          }},
          .outputs        = {{
              {HygovSignalOutputs::pmech, "Mechanical power on system base"},
          }},
          .monitors       = {{
              {HygovMonitorableVariables::pmech, "p.u.", "Mechanical power on system base"},
              {HygovMonitorableVariables::filter, "p.u.", "Governor error filter output on component base"},
              {HygovMonitorableVariables::desiredgate, "p.u.", "Desired-gate position on component base"},
              {HygovMonitorableVariables::gate, "p.u.", "Gate position on component base"},
              {HygovMonitorableVariables::flow, "p.u.", "Turbine flow on component base"},
              {HygovMonitorableVariables::head, "p.u.", "Turbine head on component base"},
          }},
          .initial_values = {{
              {HygovInitialValues::speed, "p.u.", "Machine speed deviation"},
              {HygovInitialValues::pref, "p.u.", "Active-power/load reference on system base"},
              {HygovInitialValues::paux, "p.u.", "Auxiliary power on system base"},
              {HygovInitialValues::pmech, "p.u.", "Mechanical power on system base"},
              {HygovInitialValues::gate, "p.u.", "Gate position on the turbine base"},
          }},
      };

      static_assert(HYGOV_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
