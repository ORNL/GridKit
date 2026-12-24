/**
 * @file SexsgeData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the SEXSGE exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the SEXSGE exciter model.
      enum class SexsgeParameters : size_t
      {
        Ta,     ///< \f$T_A\f$ Lead-lag numerator time constant
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        K,      ///< \f$K\f$ Exciter gain
        Te,     ///< \f$T_E\f$ Exciter time constant
        Emin,   ///< \f$E^{\min}\f$ Minimum output of the exciter lag
        Emax,   ///< \f$E^{\max}\f$ Maximum output of the exciter lag
        Kc,     ///< \f$K_C\f$ Gain of the proportional-integral stage
        Tc,     ///< \f$T_C\f$ Reset time of the proportional-integral stage
        Efdmin, ///< \f$E_\mathrm{fd}^{\min}\f$ Minimum field voltage
        Efdmax, ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
      };

      /// Buses for the SEXSGE exciter model.
      enum class SexsgeBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the SEXSGE exciter model.
      enum class SexsgeSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the SEXSGE exciter model.
      enum class SexsgeSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class SexsgeMonitorableVariables : size_t
      {
        efd,  ///< Field-voltage output
        efdp, ///< Exciter lag output
      };

      /// Initial values for the SEXSGE exciter model.
      enum class SexsgeInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for SEXSGE: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Sexsge
       */
      template <typename real_type, typename index_type>
      using SexsgeData =
          ComponentData<real_type,
                        index_type,
                        SexsgeParameters,
                        SexsgeBuses,
                        SexsgeSignalInputs,
                        SexsgeSignalOutputs,
                        SexsgeMonitorableVariables,
                        SexsgeInitialValues>;

      /// Type of the manifest of the SEXSGE data
      using SexsgeManifest = ComponentManifest<SexsgeParameters,
                                               SexsgeBuses,
                                               SexsgeSignalInputs,
                                               SexsgeSignalOutputs,
                                               SexsgeMonitorableVariables,
                                               SexsgeInitialValues>;

      /// Units, symbols and descriptions of the SEXSGE data
      inline constexpr SexsgeManifest SEXSGE_MANIFEST{
          .class_name     = "Sexsge",
          .description    = "PSLF form of the simplified excitation-system model",
          .parameters     = {{
              {SexsgeParameters::Ta, "s", "T_A", "Lead-lag numerator time constant"},
              {SexsgeParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {SexsgeParameters::K, "p.u.", "K", "Exciter gain"},
              {SexsgeParameters::Te, "s", "T_E", "Exciter time constant"},
              {SexsgeParameters::Emin, "p.u.", "E^{\\min}", "Minimum output of the exciter lag"},
              {SexsgeParameters::Emax, "p.u.", "E^{\\max}", "Maximum output of the exciter lag"},
              {SexsgeParameters::Kc, "p.u.", "K_C", "Gain of the proportional-integral stage"},
              {SexsgeParameters::Tc, "s", "T_C", "Reset time of the proportional-integral stage"},
              {SexsgeParameters::Efdmin, "p.u.", "E_\\mathrm{fd}^{\\min}", "Minimum field voltage"},
              {SexsgeParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {SexsgeParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
          }},
          .buses          = {{
              {SexsgeBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {SexsgeSignalInputs::vref, "Voltage-control reference"},
              {SexsgeSignalInputs::vs, "Stabilizer input signal"},
              {SexsgeSignalInputs::vuel, "Under-excitation limiter input"},
              {SexsgeSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {SexsgeSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {SexsgeMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {SexsgeMonitorableVariables::efdp, "p.u.", "Exciter lag output"},
          }},
          .initial_values = {{
              {SexsgeInitialValues::efd, "p.u.", "Field-voltage output"},
              {SexsgeInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {SexsgeInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {SexsgeInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {SexsgeInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(SEXSGE_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
