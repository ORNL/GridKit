/**
 * @file St1cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ST1C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ST1C exciter model.
      enum class St1cParameters : size_t
      {
        OEL,   ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,   ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,   ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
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

      /// Buses for the ST1C exciter model.
      enum class St1cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ST1C exciter model.
      enum class St1cSignalInputs : size_t
      {
        ifd,     ///< Optional machine field current signal ID
        vref,    ///< Optional voltage-control reference signal ID
        vs,      ///< Optional stabilizer input signal signal ID
        vuel,    ///< Optional under-excitation limiter input signal ID
        voel,    ///< Optional over-excitation limiter input signal ID
        vscl,    ///< Optional stator-current limiter summation input signal ID
        vscluel, ///< Optional stator-current limiter under-excitation gate input signal ID
        vscloel, ///< Optional stator-current limiter over-excitation gate input signal ID
      };

      /// Signal outputs for the ST1C exciter model.
      enum class St1cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class St1cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        va,  ///< Voltage-regulator output
        vi,  ///< Limited voltage error
        vlv, ///< Low-value gate output
      };

      /// Initial values for the ST1C exciter model.
      enum class St1cInitialValues : size_t
      {
        efd,     ///< Field-voltage output
        ifd,     ///< Machine field current
        vs,      ///< Stabilizer input signal
        vuel,    ///< Under-excitation limiter input
        voel,    ///< Over-excitation limiter input
        vscl,    ///< Stator-current limiter summation input
        vscluel, ///< Stator-current limiter under-excitation gate input
        vscloel, ///< Stator-current limiter over-excitation gate input
        vref,    ///< Voltage-control reference
      };

      /**
       * @brief Model data for ST1C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see St1c
       */
      template <typename real_type, typename index_type>
      using St1cData =
          ComponentData<real_type,
                        index_type,
                        St1cParameters,
                        St1cBuses,
                        St1cSignalInputs,
                        St1cSignalOutputs,
                        St1cMonitorableVariables,
                        St1cInitialValues>;

      /// Type of the manifest of the ST1C data
      using St1cManifest = ComponentManifest<St1cParameters,
                                             St1cBuses,
                                             St1cSignalInputs,
                                             St1cSignalOutputs,
                                             St1cMonitorableVariables,
                                             St1cInitialValues>;

      /// Units, symbols and descriptions of the ST1C data
      inline constexpr St1cManifest ST1C_MANIFEST{
          .class_name     = "St1c",
          .description    = "IEEE ST1C potential-source static excitation-system model with selectable limiter inputs",
          .parameters     = {{
              {St1cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {St1cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {St1cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {St1cParameters::VOS, "integer", "I_\\mathrm{vos}", "Stabilizer input location"},
              {St1cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {St1cParameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {St1cParameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {St1cParameters::Tc, "s", "T_C", "First lead-lag numerator time constant"},
              {St1cParameters::Tb, "s", "T_B", "First lead-lag denominator time constant"},
              {St1cParameters::Tc1, "s", "T_{C1}", "Second lead-lag numerator time constant"},
              {St1cParameters::Tb1, "s", "T_{B1}", "Second lead-lag denominator time constant"},
              {St1cParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {St1cParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {St1cParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {St1cParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {St1cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage at rated terminal voltage"},
              {St1cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage at rated terminal voltage"},
              {St1cParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {St1cParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {St1cParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {St1cParameters::Klr, "p.u.", "K_\\mathrm{LR}", "Field-current limiter gain"},
              {St1cParameters::Ilr, "p.u.", "I_\\mathrm{LR}", "Field-current limit"},
          }},
          .buses          = {{
              {St1cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {St1cSignalInputs::ifd, "Machine field current"},
              {St1cSignalInputs::vref, "Voltage-control reference"},
              {St1cSignalInputs::vs, "Stabilizer input signal"},
              {St1cSignalInputs::vuel, "Under-excitation limiter input"},
              {St1cSignalInputs::voel, "Over-excitation limiter input"},
              {St1cSignalInputs::vscl, "Stator-current limiter summation input"},
              {St1cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {St1cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {St1cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {St1cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {St1cMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
              {St1cMonitorableVariables::vi, "p.u.", "Limited voltage error"},
              {St1cMonitorableVariables::vlv, "p.u.", "Low-value gate output"},
          }},
          .initial_values = {{
              {St1cInitialValues::efd, "p.u.", "Field-voltage output"},
              {St1cInitialValues::ifd, "p.u.", "Machine field current"},
              {St1cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {St1cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {St1cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {St1cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {St1cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {St1cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {St1cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ST1C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
