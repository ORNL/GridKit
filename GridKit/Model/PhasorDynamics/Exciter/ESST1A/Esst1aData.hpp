/**
 * @file Esst1aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESST1A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESST1A exciter model.
      enum class Esst1aParameters : size_t
      {
        UEL,   ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        VOS,   ///< \f$I_\mathrm{vos}\f$ Stabilizer input location
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        ViMax, ///< \f$V_I^{\max}\f$ Maximum voltage error
        ViMin, ///< \f$V_I^{\min}\f$ Minimum voltage error
        Tc,    ///< \f$T_C\f$ First lead-lag numerator time constant
        Tb,    ///< \f$T_B\f$ First lead-lag denominator time constant
        Tc1,   ///< \f$T_{C1}\f$ Second lead-lag numerator time constant
        Tb1,   ///< \f$T_{B1}\f$ Second lead-lag denominator time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        VaMax, ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin, ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum field voltage at rated terminal voltage
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum field voltage at rated terminal voltage
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
        Klr,   ///< \f$K_\mathrm{LR}\f$ Field-current limiter gain
        Ilr,   ///< \f$I_\mathrm{LR}\f$ Field-current limit
      };

      /// Buses for the ESST1A exciter model.
      enum class Esst1aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESST1A exciter model.
      enum class Esst1aSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the ESST1A exciter model.
      enum class Esst1aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esst1aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        va,  ///< Voltage-regulator output
        vi,  ///< Limited voltage error
        vlv, ///< Low-value gate output
      };

      /// Initial values for the ESST1A exciter model.
      enum class Esst1aInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for ESST1A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esst1a
       */
      template <typename real_type, typename index_type>
      using Esst1aData =
          ComponentData<real_type,
                        index_type,
                        Esst1aParameters,
                        Esst1aBuses,
                        Esst1aSignalInputs,
                        Esst1aSignalOutputs,
                        Esst1aMonitorableVariables,
                        Esst1aInitialValues>;

      /// Type of the manifest of the ESST1A data
      using Esst1aManifest = ComponentManifest<Esst1aParameters,
                                               Esst1aBuses,
                                               Esst1aSignalInputs,
                                               Esst1aSignalOutputs,
                                               Esst1aMonitorableVariables,
                                               Esst1aInitialValues>;

      /// Units, symbols and descriptions of the ESST1A data
      inline constexpr Esst1aManifest ESST1A_MANIFEST{
          .class_name     = "Esst1a",
          .description    = "IEEE ST1A potential-source static excitation-system model",
          .parameters     = {{
              {Esst1aParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Esst1aParameters::VOS, "integer", "I_\\mathrm{vos}", "Stabilizer input location"},
              {Esst1aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esst1aParameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {Esst1aParameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {Esst1aParameters::Tc, "s", "T_C", "First lead-lag numerator time constant"},
              {Esst1aParameters::Tb, "s", "T_B", "First lead-lag denominator time constant"},
              {Esst1aParameters::Tc1, "s", "T_{C1}", "Second lead-lag numerator time constant"},
              {Esst1aParameters::Tb1, "s", "T_{B1}", "Second lead-lag denominator time constant"},
              {Esst1aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Esst1aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Esst1aParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Esst1aParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Esst1aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage at rated terminal voltage"},
              {Esst1aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage at rated terminal voltage"},
              {Esst1aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Esst1aParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Esst1aParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Esst1aParameters::Klr, "p.u.", "K_\\mathrm{LR}", "Field-current limiter gain"},
              {Esst1aParameters::Ilr, "p.u.", "I_\\mathrm{LR}", "Field-current limit"},
          }},
          .buses          = {{
              {Esst1aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esst1aSignalInputs::ifd, "Machine field current"},
              {Esst1aSignalInputs::vref, "Voltage-control reference"},
              {Esst1aSignalInputs::vs, "Stabilizer input signal"},
              {Esst1aSignalInputs::vuel, "Under-excitation limiter input"},
              {Esst1aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Esst1aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esst1aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esst1aMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
              {Esst1aMonitorableVariables::vi, "p.u.", "Limited voltage error"},
              {Esst1aMonitorableVariables::vlv, "p.u.", "Low-value gate output"},
          }},
          .initial_values = {{
              {Esst1aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esst1aInitialValues::ifd, "p.u.", "Machine field current"},
              {Esst1aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esst1aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esst1aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esst1aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESST1A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
