/**
 * @file GastPtiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the GASTPTI turbine-governor data.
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
      /// Parameters of a `GastPti`
      enum class GastPtiParameters : size_t
      {
        R,     ///< Permanent speed droop
        T1,    ///< Fuel-valve time constant
        T2,    ///< Fuel-flow time constant
        T3,    ///< Exhaust-temperature time constant
        At,    ///< Ambient-temperature load limit
        Kt,    ///< Exhaust-temperature feedback gain
        Vmax,  ///< Upper valve response limit
        Vmin,  ///< Lower valve response limit
        Dturb, ///< Turbine damping coefficient
        Trate, ///< Turbine rating
      };

      /// Buses of a `GastPti`
      enum class GastPtiBuses : size_t
      {
      };

      /// Signal inputs of a `GastPti`
      enum class GastPtiSignalInputs : size_t
      {
        speed, ///< Machine speed deviation
        pref,  ///< Load reference on system base
      };

      /// Signal outputs of a `GastPti`
      enum class GastPtiSignalOutputs : size_t
      {
        pmech, ///< Mechanical power on system base
      };

      /// Monitorable variables of a `GastPti`
      enum class GastPtiMonitorableVariables : size_t
      {
        pmech,  ///< Mechanical power on system base
        xvalve, ///< Fuel-valve state on component base
        xflow,  ///< Fuel-flow state on component base
        xtemp,  ///< Exhaust-temperature feedback state on component base
        vload,  ///< Speed/load fuel demand on component base
        vtemp,  ///< Temperature-limit fuel demand on component base
      };

      /// Initial values of a `GastPti`
      enum class GastPtiInitialValues : size_t
      {
        speed, ///< Machine speed deviation
        pref,  ///< Load reference on system base
        pmech, ///< Mechanical power on system base
      };

      /// Type of the manifest of a `GastPti`
      using GastPtiManifest = ComponentManifest<GastPtiParameters,
                                                GastPtiBuses,
                                                GastPtiSignalInputs,
                                                GastPtiSignalOutputs,
                                                GastPtiMonitorableVariables,
                                                GastPtiInitialValues>;

      /// Units, symbols and descriptions of a `GastPti`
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
              {GastPtiSignalInputs::speed, "Machine speed deviation"},
              {GastPtiSignalInputs::pref, "Load reference on system base"},
          }},
          .outputs        = {{
              {GastPtiSignalOutputs::pmech, "Mechanical power on system base"},
          }},
          .monitors       = {{
              {GastPtiMonitorableVariables::pmech, "p.u.", "Mechanical power on system base"},
              {GastPtiMonitorableVariables::xvalve, "p.u.", "Fuel-valve state on component base"},
              {GastPtiMonitorableVariables::xflow, "p.u.", "Fuel-flow state on component base"},
              {GastPtiMonitorableVariables::xtemp, "p.u.", "Exhaust-temperature feedback state on component base"},
              {GastPtiMonitorableVariables::vload, "p.u.", "Speed/load fuel demand on component base"},
              {GastPtiMonitorableVariables::vtemp, "p.u.", "Temperature-limit fuel demand on component base"},
          }},
          .initial_values = {{
              {GastPtiInitialValues::speed, "p.u.", "Machine speed deviation"},
              {GastPtiInitialValues::pref, "p.u.", "Load reference on system base"},
              {GastPtiInitialValues::pmech, "p.u.", "Mechanical power on system base"},
          }},
      };

      static_assert(GASTPTI_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
