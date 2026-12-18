/**
 * @file GastPtiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GASTPTI governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for GASTPTI; all are optional with documented defaults.
      enum class GastPtiParameters : size_t
      {
        R,     ///< \f$R\f$ Speed-deviation droop per component-power deviation [p.u.]
        T1,    ///< \f$T_1\f$ Fuel-valve time constant [sec]
        T2,    ///< \f$T_2\f$ Fuel-flow time constant [sec]
        T3,    ///< \f$T_3\f$ Exhaust-temperature time constant [sec]
        At,    ///< \f$A_T\f$ Ambient-temperature load limit on component base [p.u.]
        Kt,    ///< \f$K_T\f$ Exhaust-temperature feedback gain [p.u.]
        Vmax,  ///< \f$V^{\max}\f$ Configured upper valve limit on component base [p.u.]
        Vmin,  ///< \f$V^{\min}\f$ Configured lower valve limit on component base [p.u.]
        Dturb, ///< \f$D^\mathrm{turb}\f$ Component-base power per speed deviation [p.u.]
        Trate  ///< \f$T^\mathrm{rate}\f$ MW rating defining the component base [MW]
      };

      /// Buses for the GASTPTI governor model.
      enum class GastPtiBuses : size_t
      {
      };

      /// Signal inputs for the GASTPTI governor model.
      enum class GastPtiSignalInputs : size_t
      {
        speed, ///< \f$\omega\f$ Optional Known machine speed-deviation input [p.u.]
        pref,  ///< \f$P^\mathrm{ref}\f$ Optional Unknown load-reference input on system base [p.u.]
      };

      /// Signal outputs for the GASTPTI governor model.
      enum class GastPtiSignalOutputs : size_t
      {
        pmech, ///< \f$P_{\text{m}}\f$ Required Known mechanical-power output on system base [p.u.]
      };

      /// Variables available through the monitor interface.
      enum class GastPtiMonitorableVariables : size_t
      {
        pmech,  ///< \f$P_{\text{m}}\f$ Mechanical-power output on system base [p.u.]
        xvalve, ///< \f$x_V\f$ Fuel-valve state on component base [p.u.]
        xflow,  ///< \f$x_F\f$ Fuel-flow state on component base [p.u.]
        xtemp,  ///< \f$x_T\f$ Exhaust-temperature feedback state on component base [p.u.]
        vload,  ///< \f$V_D\f$ Speed/load fuel demand on component base [p.u.]
        vtemp,  ///< \f$V_T\f$ Temperature-limit fuel demand on component base [p.u.]
      };

      /// Initial values for the GASTPTI governor model.
      enum class GastPtiInitialValues : size_t
      {
        pmech,
        speed,
        pref,
      };

      /**
       * @brief Model data for GASTPTI parameters, signal ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see GastPti
       */
      template <typename real_type, typename index_type>
      using GastPtiData =
          ComponentData<real_type,
                        index_type,
                        GastPtiParameters,
                        GastPtiBuses,
                        GastPtiSignalInputs,
                        GastPtiSignalOutputs,
                        GastPtiMonitorableVariables,
                        GastPtiInitialValues>;

      /// Type of the manifest of the GASTPTI data
      using GastPtiManifest = ComponentManifest<GastPtiParameters,
                                                GastPtiBuses,
                                                GastPtiSignalInputs,
                                                GastPtiSignalOutputs,
                                                GastPtiMonitorableVariables,
                                                GastPtiInitialValues>;

      /// Units, symbols and descriptions of the GASTPTI data
      inline constexpr GastPtiManifest GASTPTI_MANIFEST{
          .class_name     = "GastPti",
          .description    = "Gas turbine-governor model with exhaust-temperature limiting",
          .parameters     = {{
              {GastPtiParameters::R, "p.u.", "R", "Permanent speed droop"},
              {GastPtiParameters::T1, "s", "T_1", "Fuel-valve time constant"},
              {GastPtiParameters::T2, "s", "T_2", "Fuel-flow time constant"},
              {GastPtiParameters::T3, "s", "T_3", "Exhaust-temperature time constant"},
              {GastPtiParameters::At, "p.u.", "A_T", "Ambient-temperature load limit"},
              {GastPtiParameters::Kt, "p.u.", "K_T", "Exhaust-temperature feedback gain"},
              {GastPtiParameters::Vmax, "p.u.", "V^{\\max}", "Upper valve response limit"},
              {GastPtiParameters::Vmin, "p.u.", "V^{\\min}", "Lower valve response limit"},
              {GastPtiParameters::Dturb, "p.u.", "D^\\mathrm{turb}", "Turbine damping coefficient"},
              {GastPtiParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine rating"},
          }},
          .buses          = {},
          .inputs         = {{
              {GastPtiSignalInputs::speed, "Optional machine speed deviation, defaults to zero"},
              {GastPtiSignalInputs::pref, "Optional load reference on system base, held at its initialized value when unconnected"},
          }},
          .outputs        = {{
              {GastPtiSignalOutputs::pmech, "Required mechanical power output, system base"},
          }},
          .monitors       = {{
              {GastPtiMonitorableVariables::pmech, "p.u.", "Mechanical-power output, system base"},
              {GastPtiMonitorableVariables::xvalve, "p.u.", "Fuel-valve state, component base"},
              {GastPtiMonitorableVariables::xflow, "p.u.", "Fuel-flow state, component base"},
              {GastPtiMonitorableVariables::xtemp, "p.u.", "Exhaust-temperature feedback state, component base"},
              {GastPtiMonitorableVariables::vload, "p.u.", "Speed/load fuel demand, component base"},
              {GastPtiMonitorableVariables::vtemp, "p.u.", "Temperature-limit fuel demand, component base"},
          }},
          .initial_values = {{
              {GastPtiInitialValues::pmech, "p.u.", "Initial mechanical power on system base"},
              {GastPtiInitialValues::speed, "p.u.", "Machine speed deviation"},
              {GastPtiInitialValues::pref, "p.u.", "Load reference on system base"},
          }},
      };

      static_assert(GASTPTI_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
