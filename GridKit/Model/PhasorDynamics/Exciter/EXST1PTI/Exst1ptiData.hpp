/**
 * @file Exst1ptiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXST1PTI exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXST1PTI exciter model.
      enum class Exst1ptiParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        ViMax, ///< \f$V_I^{\max}\f$ Maximum voltage error
        ViMin, ///< \f$V_I^{\min}\f$ Minimum voltage error
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum field voltage at rated terminal voltage
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum field voltage at rated terminal voltage
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
      };

      /// Buses for the EXST1PTI exciter model.
      enum class Exst1ptiBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXST1PTI exciter model.
      enum class Exst1ptiSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXST1PTI exciter model.
      enum class Exst1ptiSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exst1ptiMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        va,  ///< Voltage-regulator output
        vi,  ///< Limited voltage error
      };

      /// Initial values for the EXST1PTI exciter model.
      enum class Exst1ptiInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXST1PTI: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exst1pti
       */
      template <typename real_type, typename index_type>
      using Exst1ptiData =
          ComponentData<real_type,
                        index_type,
                        Exst1ptiParameters,
                        Exst1ptiBuses,
                        Exst1ptiSignalInputs,
                        Exst1ptiSignalOutputs,
                        Exst1ptiMonitorableVariables,
                        Exst1ptiInitialValues>;

      /// Type of the manifest of the EXST1PTI data
      using Exst1ptiManifest = ComponentManifest<Exst1ptiParameters,
                                                 Exst1ptiBuses,
                                                 Exst1ptiSignalInputs,
                                                 Exst1ptiSignalOutputs,
                                                 Exst1ptiMonitorableVariables,
                                                 Exst1ptiInitialValues>;

      /// Units, symbols and descriptions of the EXST1PTI data
      inline constexpr Exst1ptiManifest EXST1PTI_MANIFEST{
          .class_name     = "Exst1pti",
          .description    = "IEEE type ST1 potential-source static excitation-system model, PSS/E form",
          .parameters     = {{
              {Exst1ptiParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exst1ptiParameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {Exst1ptiParameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {Exst1ptiParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exst1ptiParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exst1ptiParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exst1ptiParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exst1ptiParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage at rated terminal voltage"},
              {Exst1ptiParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage at rated terminal voltage"},
              {Exst1ptiParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exst1ptiParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Exst1ptiParameters::Tf, "s", "T_F", "Rate feedback time constant"},
          }},
          .buses          = {{
              {Exst1ptiBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exst1ptiSignalInputs::ifd, "Machine field current"},
              {Exst1ptiSignalInputs::vref, "Voltage-control reference"},
              {Exst1ptiSignalInputs::vs, "Stabilizer input signal"},
              {Exst1ptiSignalInputs::vuel, "Under-excitation limiter input"},
              {Exst1ptiSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exst1ptiSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exst1ptiMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exst1ptiMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
              {Exst1ptiMonitorableVariables::vi, "p.u.", "Limited voltage error"},
          }},
          .initial_values = {{
              {Exst1ptiInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exst1ptiInitialValues::ifd, "p.u.", "Machine field current"},
              {Exst1ptiInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exst1ptiInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exst1ptiInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exst1ptiInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXST1PTI_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
