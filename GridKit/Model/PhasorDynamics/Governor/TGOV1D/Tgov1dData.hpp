/**
 * @file Tgov1dData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the TGOV1D governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the TGOV1D governor model.
      enum class Tgov1dParameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        R,     ///< \f$R\f$ Permanent droop
        T1,    ///< \f$T_1\f$ Steam-bowl time constant
        T2,    ///< \f$T_2\f$ Turbine numerator time constant
        T3,    ///< \f$T_3\f$ Reheater time constant
        Pvmax, ///< \f$P_\mathrm{v}^{\max}\f$ Maximum valve position
        Pvmin, ///< \f$P_\mathrm{v}^{\min}\f$ Minimum valve position
        Dt,    ///< \f$D_\mathrm{t}\f$ Turbine damping coefficient
        dbH,   ///< \f$D_H\f$ Upper speed deadband
        dbL,   ///< \f$D_L\f$ Lower speed deadband
      };

      /// Buses for the TGOV1D governor model.
      enum class Tgov1dBuses : size_t
      {
      };

      /// Signal inputs for the TGOV1D governor model.
      enum class Tgov1dSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional governor reference signal ID
      };

      /// Signal outputs for the TGOV1D governor model.
      enum class Tgov1dSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Tgov1dMonitorableVariables : size_t
      {
        pmech,   ///< Mechanical power output (system base)
        valve,   ///< Valve position (component base)
        turbine, ///< Turbine lead-lag state (component base)
      };

      /// Initial values for the TGOV1D governor model.
      enum class Tgov1dInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pref,  ///< Governor reference
      };

      /**
       * @brief Model data for TGOV1D: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Tgov1d
       */
      template <typename real_type, typename index_type>
      using Tgov1dData =
          ComponentData<real_type,
                        index_type,
                        Tgov1dParameters,
                        Tgov1dBuses,
                        Tgov1dSignalInputs,
                        Tgov1dSignalOutputs,
                        Tgov1dMonitorableVariables,
                        Tgov1dInitialValues>;

      /// Type of the manifest of the TGOV1D data
      using Tgov1dManifest = ComponentManifest<Tgov1dParameters,
                                               Tgov1dBuses,
                                               Tgov1dSignalInputs,
                                               Tgov1dSignalOutputs,
                                               Tgov1dMonitorableVariables,
                                               Tgov1dInitialValues>;

      /// Units, symbols and descriptions of the TGOV1D data
      inline constexpr Tgov1dManifest TGOV1D_MANIFEST{
          .class_name     = "Tgov1d",
          .description    = "Steam turbine-governor model with a speed deadband",
          .parameters     = {{
              {Tgov1dParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Tgov1dParameters::R, "p.u.", "R", "Permanent droop"},
              {Tgov1dParameters::T1, "s", "T_1", "Steam-bowl time constant"},
              {Tgov1dParameters::T2, "s", "T_2", "Turbine numerator time constant"},
              {Tgov1dParameters::T3, "s", "T_3", "Reheater time constant"},
              {Tgov1dParameters::Pvmax, "p.u.", "P_\\mathrm{v}^{\\max}", "Maximum valve position"},
              {Tgov1dParameters::Pvmin, "p.u.", "P_\\mathrm{v}^{\\min}", "Minimum valve position"},
              {Tgov1dParameters::Dt, "p.u.", "D_\\mathrm{t}", "Turbine damping coefficient"},
              {Tgov1dParameters::dbH, "p.u.", "D_H", "Upper speed deadband"},
              {Tgov1dParameters::dbL, "p.u.", "D_L", "Lower speed deadband"},
          }},
          .buses          = {},
          .inputs         = {{
              {Tgov1dSignalInputs::speed, "Machine speed deviation"},
              {Tgov1dSignalInputs::pref, "Governor reference, system base"},
          }},
          .outputs        = {{
              {Tgov1dSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Tgov1dMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Tgov1dMonitorableVariables::valve, "p.u.", "Valve position, component base"},
              {Tgov1dMonitorableVariables::turbine, "p.u.", "Turbine lead-lag state, component base"},
          }},
          .initial_values = {{
              {Tgov1dInitialValues::pmech, "p.u.", "Mechanical power output"},
              {Tgov1dInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Tgov1dInitialValues::pref, "p.u.", "Governor reference"},
          }},
      };

      static_assert(TGOV1D_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
