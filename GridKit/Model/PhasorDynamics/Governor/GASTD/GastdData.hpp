/**
 * @file GastdData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GASTD governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the GASTD governor model.
      enum class GastdParameters : size_t
      {
        R,     ///< \f$R\f$ Permanent droop
        T1,    ///< \f$T_1\f$ Fuel-valve time constant
        T2,    ///< \f$T_2\f$ Fuel-flow time constant
        T3,    ///< \f$T_3\f$ Exhaust-temperature time constant
        At,    ///< \f$A_T\f$ Ambient-temperature load limit
        Kt,    ///< \f$K_T\f$ Exhaust-temperature feedback gain
        Vmax,  ///< \f$V^{\max}\f$ Upper valve response limit
        Vmin,  ///< \f$V^{\min}\f$ Lower valve response limit
        Dturb, ///< \f$D^\mathrm{turb}\f$ Turbine damping coefficient
        dbH,   ///< \f$D_H\f$ Upper speed deadband
        dbL,   ///< \f$D_L\f$ Lower speed deadband
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
      };

      /// Buses for the GASTD governor model.
      enum class GastdBuses : size_t
      {
      };

      /// Signal inputs for the GASTD governor model.
      enum class GastdSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
      };

      /// Signal outputs for the GASTD governor model.
      enum class GastdSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class GastdMonitorableVariables : size_t
      {
        pmech,  ///< Mechanical power output (system base)
        xvalve, ///< Fuel-valve state (component base)
        xflow,  ///< Fuel-flow state (component base)
        xtemp,  ///< Exhaust-temperature state (component base)
        vload,  ///< Speed/load fuel demand (component base)
        vtemp,  ///< Temperature-limit fuel demand (component base)
      };

      /// Initial values for the GASTD governor model.
      enum class GastdInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for GASTD: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Gastd
       */
      template <typename real_type, typename index_type>
      using GastdData =
          ComponentData<real_type,
                        index_type,
                        GastdParameters,
                        GastdBuses,
                        GastdSignalInputs,
                        GastdSignalOutputs,
                        GastdMonitorableVariables,
                        GastdInitialValues>;

      /// Type of the manifest of the GASTD data
      using GastdManifest = ComponentManifest<GastdParameters,
                                              GastdBuses,
                                              GastdSignalInputs,
                                              GastdSignalOutputs,
                                              GastdMonitorableVariables,
                                              GastdInitialValues>;

      /// Units, symbols and descriptions of the GASTD data
      inline constexpr GastdManifest GASTD_MANIFEST{
          .class_name     = "Gastd",
          .description    = "Gas turbine-governor model with exhaust-temperature limiting and a speed deadband",
          .parameters     = {{
              {GastdParameters::R, "p.u.", "R", "Permanent droop"},
              {GastdParameters::T1, "s", "T_1", "Fuel-valve time constant"},
              {GastdParameters::T2, "s", "T_2", "Fuel-flow time constant"},
              {GastdParameters::T3, "s", "T_3", "Exhaust-temperature time constant"},
              {GastdParameters::At, "p.u.", "A_T", "Ambient-temperature load limit"},
              {GastdParameters::Kt, "p.u.", "K_T", "Exhaust-temperature feedback gain"},
              {GastdParameters::Vmax, "p.u.", "V^{\\max}", "Upper valve response limit"},
              {GastdParameters::Vmin, "p.u.", "V^{\\min}", "Lower valve response limit"},
              {GastdParameters::Dturb, "p.u.", "D^\\mathrm{turb}", "Turbine damping coefficient"},
              {GastdParameters::dbH, "p.u.", "D_H", "Upper speed deadband"},
              {GastdParameters::dbL, "p.u.", "D_L", "Lower speed deadband"},
              {GastdParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
          }},
          .buses          = {},
          .inputs         = {{
              {GastdSignalInputs::speed, "Machine speed deviation"},
              {GastdSignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {GastdSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {GastdMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {GastdMonitorableVariables::xvalve, "p.u.", "Fuel-valve state, component base"},
              {GastdMonitorableVariables::xflow, "p.u.", "Fuel-flow state, component base"},
              {GastdMonitorableVariables::xtemp, "p.u.", "Exhaust-temperature state, component base"},
              {GastdMonitorableVariables::vload, "p.u.", "Speed/load fuel demand, component base"},
              {GastdMonitorableVariables::vtemp, "p.u.", "Temperature-limit fuel demand, component base"},
          }},
          .initial_values = {{
              {GastdInitialValues::pmech, "p.u.", "Mechanical power output"},
              {GastdInitialValues::speed, "p.u.", "Machine speed deviation"},
              {GastdInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(GASTD_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
