/**
 * @file Tgov1Data.hpp
 * @author Wiktoria Zielinska (zielinskawa@ORNL.gov)
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for TGOV1
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /**
       * @brief Parameter keys for TGOV1 Governor model.
       *
       * These enum values serve as keys for the parameters map in ComponentData.
       */
      enum class Tgov1Parameters : size_t
      {
        Trate, ///< \f$T_\mathrm{rate}\f$ Turbine-rating power base
        R,     ///< \f$R\f$ Permanent droop
        T1,    ///< \f$T_1\f$ Steam-bowl time constant
        T2,    ///< \f$T_2\f$ Turbine numerator time constant
        T3,    ///< \f$T_3\f$ Reheater time constant
        Pvmax, ///< \f$P_v^\mathrm{max}\f$ Maximum valve position
        Pvmin, ///< \f$P_v^\mathrm{min}\f$ Minimum valve position
        Dt,    ///< \f$D_t\f$ Turbine damping coefficient
      };

      /**
       * @brief Placeholder enum for TGOV1 bus keys.
       */
      enum class Tgov1Buses : size_t
      {
      };

      /**
       * @brief TGOV1 signal inputs.
       */
      enum class Tgov1SignalInputs : size_t
      {
        speed, ///< \f$\omega\f$ Optional machine speed-deviation signal ID
        pref,  ///< \f$P_\mathrm{ref}\f$ Optional governor-reference signal ID
      };

      /**
       * @brief TGOV1 signal outputs.
       */
      enum class Tgov1SignalOutputs : size_t
      {
        pmech, ///< \f$P_m\f$ Required mechanical-power output signal ID
      };

      /**
       * @brief Placeholder enum for TGOV1 monitorable variables.
       */
      enum class Tgov1MonitorableVariables : size_t
      {
      };

      /**
       * @brief TGOV1 initial values.
       */
      enum class Tgov1InitialValues : size_t
      {
        pmech,
        speed,
        pref,
      };

      /**
       * @brief Modeling data for TGOV1 Governor using ComponentData base.
       *
       * @tparam real_type  Real number type (e.g., double)
       * @tparam index_type Index type (e.g., size_t)
       */
      template <typename real_type, typename index_type>
      using Tgov1Data =
          ComponentData<real_type,
                        index_type,
                        Tgov1Parameters,
                        Tgov1Buses,
                        Tgov1SignalInputs,
                        Tgov1SignalOutputs,
                        Tgov1MonitorableVariables,
                        Tgov1InitialValues>;

      /// Type of the manifest of the TGOV1 data
      using Tgov1Manifest = ComponentManifest<Tgov1Parameters,
                                              Tgov1Buses,
                                              Tgov1SignalInputs,
                                              Tgov1SignalOutputs,
                                              Tgov1MonitorableVariables,
                                              Tgov1InitialValues>;

      /// Units, symbols and descriptions of the TGOV1 data
      inline constexpr Tgov1Manifest TGOV1_MANIFEST{
          .class_name     = "Tgov1",
          .description    = "Steam turbine-governor model",
          .parameters     = {{
              {Tgov1Parameters::Trate, "MVA", "T_{\\mathrm{rate}}", "Governor component power base"},
              {Tgov1Parameters::R, "p.u.", "R", "Permanent droop"},
              {Tgov1Parameters::T1, "s", "T_1", "Steam-bowl time constant"},
              {Tgov1Parameters::T2, "s", "T_2", "Turbine numerator time constant"},
              {Tgov1Parameters::T3, "s", "T_3", "Reheater time constant"},
              {Tgov1Parameters::Pvmax, "p.u.", "P_\\mathrm{v}^{\\max}", "Maximum valve position"},
              {Tgov1Parameters::Pvmin, "p.u.", "P_\\mathrm{v}^{\\min}", "Minimum valve position"},
              {Tgov1Parameters::Dt, "p.u.", "D_\\mathrm{t}", "Turbine damping coefficient"},
          }},
          .buses          = {},
          .inputs         = {{
              {Tgov1SignalInputs::speed, "Optional machine speed deviation, defaults to zero"},
              {Tgov1SignalInputs::pref, "Optional governor reference on component base"},
          }},
          .outputs        = {{
              {Tgov1SignalOutputs::pmech, "Mechanical-power signal seeded by the machine, system base"},
          }},
          .monitors       = {},
          .initial_values = {{
              {Tgov1InitialValues::pmech, "p.u.", "Initial mechanical power on system base"},
              {Tgov1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Tgov1InitialValues::pref, "p.u.", "Governor reference on system base"},
          }},
      };

      static_assert(TGOV1_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
