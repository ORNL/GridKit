/**
 * @file BpaegData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAEG exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAEG exciter model.
      enum class BpaegParameters : size_t
      {
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Ta1,   ///< \f$T_\mathrm{A1}\f$ Regulator output time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum field voltage
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum field voltage
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
      };

      /// Buses for the BPAEG exciter model.
      enum class BpaegBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAEG exciter model.
      enum class BpaegSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAEG exciter model.
      enum class BpaegSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpaegMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        va,  ///< Voltage-regulator amplifier output
      };

      /// Initial values for the BPAEG exciter model.
      enum class BpaegInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAEG: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpaeg
       */
      template <typename real_type, typename index_type>
      using BpaegData =
          ComponentData<real_type,
                        index_type,
                        BpaegParameters,
                        BpaegBuses,
                        BpaegSignalInputs,
                        BpaegSignalOutputs,
                        BpaegMonitorableVariables,
                        BpaegInitialValues>;

      /// Type of the manifest of the BPAEG data
      using BpaegManifest = ComponentManifest<BpaegParameters,
                                              BpaegBuses,
                                              BpaegSignalInputs,
                                              BpaegSignalOutputs,
                                              BpaegMonitorableVariables,
                                              BpaegInitialValues>;

      /// Units, symbols and descriptions of the BPAEG data
      inline constexpr BpaegManifest BPAEG_MANIFEST{
          .class_name     = "Bpaeg",
          .description    = "BPA type EG SCR equivalent excitation-system model",
          .parameters     = {{
              {BpaegParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpaegParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpaegParameters::Ta1, "s", "T_\\mathrm{A1}", "Regulator output time constant"},
              {BpaegParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage"},
              {BpaegParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage"},
              {BpaegParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpaegParameters::Tf, "s", "T_F", "Rate feedback time constant"},
          }},
          .buses          = {{
              {BpaegBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpaegSignalInputs::vref, "Voltage-control reference"},
              {BpaegSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpaegSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpaegMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpaegMonitorableVariables::va, "p.u.", "Voltage-regulator amplifier output"},
          }},
          .initial_values = {{
              {BpaegInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpaegInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpaegInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAEG_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
