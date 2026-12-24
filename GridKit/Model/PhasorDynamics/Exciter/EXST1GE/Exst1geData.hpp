/**
 * @file Exst1geData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXST1GE exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXST1GE exciter model.
      enum class Exst1geParameters : size_t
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
        Tc1,   ///< \f$T_{C1}\f$ Second lead-lag numerator time constant
        Tb1,   ///< \f$T_{B1}\f$ Second lead-lag denominator time constant
        VaMax, ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin, ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Xe,    ///< \f$X_E\f$ Excitation transformer effective reactance
        Ilr,   ///< \f$I_\mathrm{LR}\f$ Field-current limit
        Klr,   ///< \f$K_\mathrm{LR}\f$ Field-current limiter gain
      };

      /// Buses for the EXST1GE exciter model.
      enum class Exst1geBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXST1GE exciter model.
      enum class Exst1geSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXST1GE exciter model.
      enum class Exst1geSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exst1geMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        va,  ///< Voltage-regulator output
        vi,  ///< Limited voltage error
      };

      /// Initial values for the EXST1GE exciter model.
      enum class Exst1geInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXST1GE: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exst1ge
       */
      template <typename real_type, typename index_type>
      using Exst1geData =
          ComponentData<real_type,
                        index_type,
                        Exst1geParameters,
                        Exst1geBuses,
                        Exst1geSignalInputs,
                        Exst1geSignalOutputs,
                        Exst1geMonitorableVariables,
                        Exst1geInitialValues>;

      /// Type of the manifest of the EXST1GE data
      using Exst1geManifest = ComponentManifest<Exst1geParameters,
                                                Exst1geBuses,
                                                Exst1geSignalInputs,
                                                Exst1geSignalOutputs,
                                                Exst1geMonitorableVariables,
                                                Exst1geInitialValues>;

      /// Units, symbols and descriptions of the EXST1GE data
      inline constexpr Exst1geManifest EXST1GE_MANIFEST{
          .class_name     = "Exst1ge",
          .description    = "IEEE type ST1 potential-source static excitation-system model, PSLF form",
          .parameters     = {{
              {Exst1geParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exst1geParameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {Exst1geParameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {Exst1geParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exst1geParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exst1geParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exst1geParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exst1geParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage at rated terminal voltage"},
              {Exst1geParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage at rated terminal voltage"},
              {Exst1geParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exst1geParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Exst1geParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Exst1geParameters::Tc1, "s", "T_{C1}", "Second lead-lag numerator time constant"},
              {Exst1geParameters::Tb1, "s", "T_{B1}", "Second lead-lag denominator time constant"},
              {Exst1geParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Exst1geParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Exst1geParameters::Xe, "p.u.", "X_E", "Excitation transformer effective reactance"},
              {Exst1geParameters::Ilr, "p.u.", "I_\\mathrm{LR}", "Field-current limit"},
              {Exst1geParameters::Klr, "p.u.", "K_\\mathrm{LR}", "Field-current limiter gain"},
          }},
          .buses          = {{
              {Exst1geBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exst1geSignalInputs::ifd, "Machine field current"},
              {Exst1geSignalInputs::vref, "Voltage-control reference"},
              {Exst1geSignalInputs::vs, "Stabilizer input signal"},
              {Exst1geSignalInputs::vuel, "Under-excitation limiter input"},
              {Exst1geSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exst1geSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exst1geMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exst1geMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
              {Exst1geMonitorableVariables::vi, "p.u.", "Limited voltage error"},
          }},
          .initial_values = {{
              {Exst1geInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exst1geInitialValues::ifd, "p.u.", "Machine field current"},
              {Exst1geInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exst1geInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exst1geInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exst1geInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXST1GE_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
