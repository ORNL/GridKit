/**
 * @file TpshData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the TPSH governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the TPSH governor model.
      enum class TpshParameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Tg,    ///< \f$T_\mathrm{g}\f$ Gate servo time constant
        Tw11,  ///< \f$T_{w11}\f$ Water time constant of the turbine penstock
        Tw12,  ///< \f$T_{w12}\f$ Water time constant of the shared penstock, turbine to pump
        Tw22,  ///< \f$T_{w22}\f$ Water time constant of the pump penstock
        Tw21,  ///< \f$T_{w21}\f$ Water time constant of the shared penstock, pump to turbine
        At,    ///< \f$A_\mathrm{t}\f$ Turbine gain
        Dturb, ///< \f$D_\mathrm{turb}\f$ Turbine damping coefficient
        qNL,   ///< \f$q_\mathrm{NL}\f$ No-load flow at nominal head
        H0,    ///< \f$H_\mathrm{dam}\f$ Head available at the dam
        R,     ///< \f$R_\mathrm{perm}\f$ Permanent droop
        r,     ///< \f$R_\mathrm{temp}\f$ Temporary droop
        Tf,    ///< \f$T_\mathrm{f}\f$ Governor error filter time constant
        Tr,    ///< \f$T_\mathrm{r}\f$ Temporary-droop reset time constant
        Gmax,  ///< \f$G^{\max}\f$ Maximum gate opening
        Gmin,  ///< \f$G^{\min}\f$ Minimum gate opening
        db1,   ///< \f$D_\omega\f$ Type 1 speed deadband threshold
      };

      /// Buses for the TPSH governor model.
      enum class TpshBuses : size_t
      {
      };

      /// Signal inputs for the TPSH governor model.
      enum class TpshSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional power order of the unit signal ID
        kd,    ///< Optional distribution coefficient signal ID
        velm,  ///< Optional maximum gate velocity signal ID
      };

      /// Signal outputs for the TPSH governor model.
      enum class TpshSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class TpshMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power output (system base)
        pmech_t,     ///< Turbine mechanical power (component base)
        pmech_p,     ///< Pump mechanical power (component base)
        desiredgate, ///< Desired turbine gate position
        gate_t,      ///< Turbine gate position
        gate_p,      ///< Pump gate position
        flow_t,      ///< Turbine flow (component base)
        flow_p,      ///< Pump flow (component base)
        head_t,      ///< Turbine head
        head_p,      ///< Pump head
      };

      /// Initial values for the TPSH governor model.
      enum class TpshInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pref,  ///< Power order of the unit
        kd,    ///< Distribution coefficient
        velm,  ///< Maximum gate velocity
      };

      /**
       * @brief Model data for TPSH: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Tpsh
       */
      template <typename real_type, typename index_type>
      using TpshData =
          ComponentData<real_type,
                        index_type,
                        TpshParameters,
                        TpshBuses,
                        TpshSignalInputs,
                        TpshSignalOutputs,
                        TpshMonitorableVariables,
                        TpshInitialValues>;

      /// Type of the manifest of the TPSH data
      using TpshManifest = ComponentManifest<TpshParameters,
                                             TpshBuses,
                                             TpshSignalInputs,
                                             TpshSignalOutputs,
                                             TpshMonitorableVariables,
                                             TpshInitialValues>;

      /// Units, symbols and descriptions of the TPSH data
      inline constexpr TpshManifest TPSH_MANIFEST{
          .class_name     = "Tpsh",
          .description    = "TPSH is the turbine-governor model of a ternary pumped storage hydro unit, a turbine and a pump on one shaft with a shared penstock",
          .parameters     = {{
              {TpshParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {TpshParameters::Tg, "s", "T_\\mathrm{g}", "Gate servo time constant"},
              {TpshParameters::Tw11, "s", "T_{w11}", "Water time constant of the turbine penstock"},
              {TpshParameters::Tw12, "s", "T_{w12}", "Water time constant of the shared penstock, turbine to pump"},
              {TpshParameters::Tw22, "s", "T_{w22}", "Water time constant of the pump penstock"},
              {TpshParameters::Tw21, "s", "T_{w21}", "Water time constant of the shared penstock, pump to turbine"},
              {TpshParameters::At, "p.u.", "A_\\mathrm{t}", "Turbine gain"},
              {TpshParameters::Dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {TpshParameters::qNL, "p.u.", "q_\\mathrm{NL}", "No-load flow at nominal head"},
              {TpshParameters::H0, "p.u.", "H_\\mathrm{dam}", "Head available at the dam"},
              {TpshParameters::R, "p.u.", "R_\\mathrm{perm}", "Permanent droop"},
              {TpshParameters::r, "p.u.", "R_\\mathrm{temp}", "Temporary droop"},
              {TpshParameters::Tf, "s", "T_\\mathrm{f}", "Governor error filter time constant"},
              {TpshParameters::Tr, "s", "T_\\mathrm{r}", "Temporary-droop reset time constant"},
              {TpshParameters::Gmax, "p.u.", "G^{\\max}", "Maximum gate opening"},
              {TpshParameters::Gmin, "p.u.", "G^{\\min}", "Minimum gate opening"},
              {TpshParameters::db1, "p.u.", "D_\\omega", "Type 1 speed deadband threshold"},
          }},
          .buses          = {},
          .inputs         = {{
              {TpshSignalInputs::speed, "Machine speed deviation"},
              {TpshSignalInputs::pref, "Power order of the unit, system base"},
              {TpshSignalInputs::kd, "Distribution coefficient"},
              {TpshSignalInputs::velm, "Maximum gate velocity"},
          }},
          .outputs        = {{
              {TpshSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {TpshMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {TpshMonitorableVariables::pmech_t, "p.u.", "Turbine mechanical power, component base"},
              {TpshMonitorableVariables::pmech_p, "p.u.", "Pump mechanical power, component base"},
              {TpshMonitorableVariables::desiredgate, "p.u.", "Desired turbine gate position"},
              {TpshMonitorableVariables::gate_t, "p.u.", "Turbine gate position"},
              {TpshMonitorableVariables::gate_p, "p.u.", "Pump gate position"},
              {TpshMonitorableVariables::flow_t, "p.u.", "Turbine flow, component base"},
              {TpshMonitorableVariables::flow_p, "p.u.", "Pump flow, component base"},
              {TpshMonitorableVariables::head_t, "p.u.", "Turbine head"},
              {TpshMonitorableVariables::head_p, "p.u.", "Pump head"},
          }},
          .initial_values = {{
              {TpshInitialValues::pmech, "p.u.", "Mechanical power output"},
              {TpshInitialValues::speed, "p.u.", "Machine speed deviation"},
              {TpshInitialValues::pref, "p.u.", "Power order of the unit"},
              {TpshInitialValues::kd, "-", "Distribution coefficient"},
              {TpshInitialValues::velm, "p.u./s", "Maximum gate velocity"},
          }},
      };

      static_assert(TPSH_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
