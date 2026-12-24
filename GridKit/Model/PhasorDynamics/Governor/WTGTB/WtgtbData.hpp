/**
 * @file WtgtbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WTGTB drive-train model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WTGTB drive-train model.
      enum class WtgtbParameters : size_t
      {
        Ht,     ///< \f$H_t\f$ Turbine inertia
        Hg,     ///< \f$H_g\f$ Generator inertia
        DShaft, ///< \f$D_\mathrm{shaft}\f$ Shaft damping coefficient
        KShaft, ///< \f$K_\mathrm{shaft}\f$ Shaft spring constant
        MWCap,  ///< \f$S^\mathrm{base}\f$ Component power base
        W0,     ///< \f$\omega_0\f$ Initial speed
        Tp,     ///< \f$T_p\f$ Time constant from electrical to mechanical power
        Damp,   ///< \f$D\f$ Damping coefficient of the generator mass
      };

      /// Buses for the WTGTB drive-train model.
      enum class WtgtbBuses : size_t
      {
      };

      /// Signal inputs for the WTGTB drive-train model.
      enum class WtgtbSignalInputs : size_t
      {
        pmech, ///< Optional mechanical power signal ID
        pelec, ///< Required electrical power signal ID
      };

      /// Signal outputs for the WTGTB drive-train model.
      enum class WtgtbSignalOutputs : size_t
      {
        speedt, ///< Optional turbine speed output, absolute per unit signal ID
        speedg, ///< Optional generator speed output, absolute per unit signal ID
      };

      /// Variables available through the monitor interface.
      enum class WtgtbMonitorableVariables : size_t
      {
        speedt, ///< Turbine speed (absolute)
        speedg, ///< Generator speed (absolute)
        twist,  ///< Shaft angle
        deltag, ///< Generator angle
      };

      /// Initial values for the WTGTB drive-train model.
      enum class WtgtbInitialValues : size_t
      {
        speedt, ///< Turbine speed output, absolute per unit
        speedg, ///< Generator speed output, absolute per unit
        pelec,  ///< Electrical power
        pmech,  ///< Mechanical power
      };

      /**
       * @brief Model data for WTGTB: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wtgtb
       */
      template <typename real_type, typename index_type>
      using WtgtbData =
          ComponentData<real_type,
                        index_type,
                        WtgtbParameters,
                        WtgtbBuses,
                        WtgtbSignalInputs,
                        WtgtbSignalOutputs,
                        WtgtbMonitorableVariables,
                        WtgtbInitialValues>;

      /// Type of the manifest of the WTGTB data
      using WtgtbManifest = ComponentManifest<WtgtbParameters,
                                              WtgtbBuses,
                                              WtgtbSignalInputs,
                                              WtgtbSignalOutputs,
                                              WtgtbMonitorableVariables,
                                              WtgtbInitialValues>;

      /// Units, symbols and descriptions of the WTGTB data
      inline constexpr WtgtbManifest WTGTB_MANIFEST{
          .class_name     = "Wtgtb",
          .description    = "Two-mass wind-turbine drive-train model with generator damping and optional mechanical power from the electrical power",
          .parameters     = {{
              {WtgtbParameters::Ht, "s", "H_t", "Turbine inertia"},
              {WtgtbParameters::Hg, "s", "H_g", "Generator inertia"},
              {WtgtbParameters::DShaft, "p.u.", "D_\\mathrm{shaft}", "Shaft damping coefficient"},
              {WtgtbParameters::KShaft, "p.u./s", "K_\\mathrm{shaft}", "Shaft spring constant"},
              {WtgtbParameters::MWCap, "MVA", "S^\\mathrm{base}", "Component power base"},
              {WtgtbParameters::W0, "p.u.", "\\omega_0", "Initial speed"},
              {WtgtbParameters::Tp, "s", "T_p", "Time constant from electrical to mechanical power"},
              {WtgtbParameters::Damp, "p.u.", "D", "Damping coefficient of the generator mass"},
          }},
          .buses          = {},
          .inputs         = {{
              {WtgtbSignalInputs::pmech, "Mechanical power, system base"},
              {WtgtbSignalInputs::pelec, "Electrical power, system base"},
          }},
          .outputs        = {{
              {WtgtbSignalOutputs::speedt, "Turbine speed output, absolute per unit"},
              {WtgtbSignalOutputs::speedg, "Generator speed output, absolute per unit"},
          }},
          .monitors       = {{
              {WtgtbMonitorableVariables::speedt, "p.u.", "Turbine speed, absolute"},
              {WtgtbMonitorableVariables::speedg, "p.u.", "Generator speed, absolute"},
              {WtgtbMonitorableVariables::twist, "rad", "Shaft angle"},
              {WtgtbMonitorableVariables::deltag, "rad", "Generator angle"},
          }},
          .initial_values = {{
              {WtgtbInitialValues::speedt, "p.u.", "Turbine speed output, absolute per unit"},
              {WtgtbInitialValues::speedg, "p.u.", "Generator speed output, absolute per unit"},
              {WtgtbInitialValues::pelec, "p.u.", "Electrical power"},
              {WtgtbInitialValues::pmech, "p.u.", "Mechanical power"},
          }},
      };

      static_assert(WTGTB_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
