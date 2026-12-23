/**
 * @file WtgaraData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WTGARA aerodynamic model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WTGARA aerodynamic model.
      enum class WtgaraParameters : size_t
      {
        Ka,      ///< \f$K_a\f$ Aerodynamic gain factor
        Theta,   ///< \f$\theta_0\f$ Initial pitch angle
        MVABase, ///< \f$S^\mathrm{base}\f$ Component power base
      };

      /// Buses for the WTGARA aerodynamic model.
      enum class WtgaraBuses : size_t
      {
      };

      /// Signal inputs for the WTGARA aerodynamic model.
      enum class WtgaraSignalInputs : size_t
      {
        theta, ///< Optional blade pitch angle signal ID
        pm0,   ///< Optional mechanical power at the initial pitch signal ID
      };

      /// Signal outputs for the WTGARA aerodynamic model.
      enum class WtgaraSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class WtgaraMonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
      };

      /// Initial values for the WTGARA aerodynamic model.
      enum class WtgaraInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        theta, ///< Blade pitch angle
        pm0,   ///< Mechanical power at the initial pitch
      };

      /**
       * @brief Model data for WTGARA: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wtgara
       */
      template <typename real_type, typename index_type>
      using WtgaraData =
          ComponentData<real_type,
                        index_type,
                        WtgaraParameters,
                        WtgaraBuses,
                        WtgaraSignalInputs,
                        WtgaraSignalOutputs,
                        WtgaraMonitorableVariables,
                        WtgaraInitialValues>;

      /// Type of the manifest of the WTGARA data
      using WtgaraManifest = ComponentManifest<WtgaraParameters,
                                               WtgaraBuses,
                                               WtgaraSignalInputs,
                                               WtgaraSignalOutputs,
                                               WtgaraMonitorableVariables,
                                               WtgaraInitialValues>;

      /// Units, symbols and descriptions of the WTGARA data
      inline constexpr WtgaraManifest WTGARA_MANIFEST{
          .class_name     = "Wtgara",
          .description    = "Linearized wind-turbine aerodynamic model",
          .parameters     = {{
              {WtgaraParameters::Ka, "p.u./deg^2", "K_a", "Aerodynamic gain factor"},
              {WtgaraParameters::Theta, "deg", "\\theta_0", "Initial pitch angle"},
              {WtgaraParameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
          }},
          .buses          = {},
          .inputs         = {{
              {WtgaraSignalInputs::theta, "Blade pitch angle"},
              {WtgaraSignalInputs::pm0, "Mechanical power at the initial pitch, system base"},
          }},
          .outputs        = {{
              {WtgaraSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {WtgaraMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
          }},
          .initial_values = {{
              {WtgaraInitialValues::pmech, "p.u.", "Mechanical power output"},
              {WtgaraInitialValues::theta, "deg", "Blade pitch angle"},
              {WtgaraInitialValues::pm0, "p.u.", "Mechanical power at the initial pitch"},
          }},
      };

      static_assert(WTGARA_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
