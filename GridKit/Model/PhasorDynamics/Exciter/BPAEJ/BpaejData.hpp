/**
 * @file BpaejData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAEJ exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAEJ exciter model.
      enum class BpaejParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Ta1,    ///< \f$T_\mathrm{A1}\f$ Regulator output time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Efdmax, ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage at rated terminal voltage
        Efdmin, ///< \f$E_\mathrm{fd}^{\min}\f$ Minimum field voltage at rated terminal voltage
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
      };

      /// Buses for the BPAEJ exciter model.
      enum class BpaejBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAEJ exciter model.
      enum class BpaejSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAEJ exciter model.
      enum class BpaejSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpaejMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        va,  ///< Voltage-regulator amplifier output
      };

      /// Initial values for the BPAEJ exciter model.
      enum class BpaejInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAEJ: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpaej
       */
      template <typename real_type, typename index_type>
      using BpaejData =
          ComponentData<real_type,
                        index_type,
                        BpaejParameters,
                        BpaejBuses,
                        BpaejSignalInputs,
                        BpaejSignalOutputs,
                        BpaejMonitorableVariables,
                        BpaejInitialValues>;

      /// Type of the manifest of the BPAEJ data
      using BpaejManifest = ComponentManifest<BpaejParameters,
                                              BpaejBuses,
                                              BpaejSignalInputs,
                                              BpaejSignalOutputs,
                                              BpaejMonitorableVariables,
                                              BpaejInitialValues>;

      /// Units, symbols and descriptions of the BPAEJ data
      inline constexpr BpaejManifest BPAEJ_MANIFEST{
          .class_name     = "Bpaej",
          .description    = "BPA type EJ Westinghouse static Grand Couple PP#3 excitation-system model",
          .parameters     = {{
              {BpaejParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpaejParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpaejParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpaejParameters::Ta1, "s", "T_\\mathrm{A1}", "Regulator output time constant"},
              {BpaejParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {BpaejParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {BpaejParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage at rated terminal voltage"},
              {BpaejParameters::Efdmin, "p.u.", "E_\\mathrm{fd}^{\\min}", "Minimum field voltage at rated terminal voltage"},
              {BpaejParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpaejParameters::Tf, "s", "T_F", "Rate feedback time constant"},
          }},
          .buses          = {{
              {BpaejBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpaejSignalInputs::vref, "Voltage-control reference"},
              {BpaejSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpaejSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpaejMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpaejMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {BpaejMonitorableVariables::va, "p.u.", "Voltage-regulator amplifier output"},
          }},
          .initial_values = {{
              {BpaejInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpaejInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpaejInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAEJ_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
