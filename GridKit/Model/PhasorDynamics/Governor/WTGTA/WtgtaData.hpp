/**
 * @file WtgtaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WTGTA drive-train model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WTGTA drive-train model.
      enum class WtgtaParameters : size_t
      {
        Ht,     ///< \f$H_t\f$ Turbine inertia
        Hg,     ///< \f$H_g\f$ Generator inertia
        Dshaft, ///< \f$D_\mathrm{shaft}\f$ Shaft damping coefficient
        Kshaft, ///< \f$K_\mathrm{shaft}\f$ Shaft spring constant
        MWCap,  ///< \f$S^\mathrm{base}\f$ Component power base
        W0,     ///< \f$\omega_0\f$ Initial speed
      };

      /// Buses for the WTGTA drive-train model.
      enum class WtgtaBuses : size_t
      {
      };

      /// Signal inputs for the WTGTA drive-train model.
      enum class WtgtaSignalInputs : size_t
      {
        pmech, ///< Optional mechanical power signal ID
        pelec, ///< Required electrical power signal ID
      };

      /// Signal outputs for the WTGTA drive-train model.
      enum class WtgtaSignalOutputs : size_t
      {
        speedt, ///< Optional turbine speed output, absolute per unit signal ID
        speedg, ///< Optional generator speed output, absolute per unit signal ID
      };

      /// Variables available through the monitor interface.
      enum class WtgtaMonitorableVariables : size_t
      {
        speedt, ///< Turbine speed (absolute)
        speedg, ///< Generator speed (absolute)
        twist,  ///< Shaft angle
        deltag, ///< Generator angle
      };

      /// Initial values for the WTGTA drive-train model.
      enum class WtgtaInitialValues : size_t
      {
        speedt, ///< Turbine speed output, absolute per unit
        speedg, ///< Generator speed output, absolute per unit
        pelec,  ///< Electrical power
        pmech,  ///< Mechanical power
      };

      /**
       * @brief Model data for WTGTA: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wtgta
       */
      template <typename real_type, typename index_type>
      using WtgtaData =
          ComponentData<real_type,
                        index_type,
                        WtgtaParameters,
                        WtgtaBuses,
                        WtgtaSignalInputs,
                        WtgtaSignalOutputs,
                        WtgtaMonitorableVariables,
                        WtgtaInitialValues>;

      /// Type of the manifest of the WTGTA data
      using WtgtaManifest = ComponentManifest<WtgtaParameters,
                                              WtgtaBuses,
                                              WtgtaSignalInputs,
                                              WtgtaSignalOutputs,
                                              WtgtaMonitorableVariables,
                                              WtgtaInitialValues>;

      /// Units, symbols and descriptions of the WTGTA data
      inline constexpr WtgtaManifest WTGTA_MANIFEST{
          .class_name     = "Wtgta",
          .description    = "Two-mass wind-turbine drive-train model",
          .parameters     = {{
              {WtgtaParameters::Ht, "s", "H_t", "Turbine inertia"},
              {WtgtaParameters::Hg, "s", "H_g", "Generator inertia"},
              {WtgtaParameters::Dshaft, "p.u.", "D_\\mathrm{shaft}", "Shaft damping coefficient"},
              {WtgtaParameters::Kshaft, "p.u./s", "K_\\mathrm{shaft}", "Shaft spring constant"},
              {WtgtaParameters::MWCap, "MVA", "S^\\mathrm{base}", "Component power base"},
              {WtgtaParameters::W0, "p.u.", "\\omega_0", "Initial speed"},
          }},
          .buses          = {},
          .inputs         = {{
              {WtgtaSignalInputs::pmech, "Mechanical power, system base"},
              {WtgtaSignalInputs::pelec, "Electrical power, system base"},
          }},
          .outputs        = {{
              {WtgtaSignalOutputs::speedt, "Turbine speed output, absolute per unit"},
              {WtgtaSignalOutputs::speedg, "Generator speed output, absolute per unit"},
          }},
          .monitors       = {{
              {WtgtaMonitorableVariables::speedt, "p.u.", "Turbine speed, absolute"},
              {WtgtaMonitorableVariables::speedg, "p.u.", "Generator speed, absolute"},
              {WtgtaMonitorableVariables::twist, "rad", "Shaft angle"},
              {WtgtaMonitorableVariables::deltag, "rad", "Generator angle"},
          }},
          .initial_values = {{
              {WtgtaInitialValues::speedt, "p.u.", "Turbine speed output, absolute per unit"},
              {WtgtaInitialValues::speedg, "p.u.", "Generator speed output, absolute per unit"},
              {WtgtaInitialValues::pelec, "p.u.", "Electrical power"},
              {WtgtaInitialValues::pmech, "p.u.", "Mechanical power"},
          }},
      };

      static_assert(WTGTA_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
