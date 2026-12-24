/**
 * @file St7cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ST7C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ST7C exciter model.
      enum class St7cParameters : size_t
      {
        OEL,   ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,   ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,   ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Tg,    ///< \f$T_G\f$ Input lead-lag numerator time constant
        Tf,    ///< \f$T_F\f$ Input lead-lag denominator time constant
        Vmax,  ///< \f$V^{\max}\f$ Maximum voltage reference signal
        Vmin,  ///< \f$V^{\min}\f$ Minimum voltage reference signal
        Kpa,   ///< \f$K_\mathrm{PA}\f$ Regulator proportional gain
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum field voltage at rated terminal voltage
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum field voltage at rated terminal voltage
        Kh,    ///< \f$K_H\f$ High-value gate feedback gain
        Kl,    ///< \f$K_L\f$ Low-value gate feedback gain
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Kia,   ///< \f$K_\mathrm{IA}\f$ Feedback gain
        Tia,   ///< \f$T_\mathrm{IA}\f$ Feedback time constant
        Ta,    ///< \f$T_A\f$ Rectifier firing time constant
      };

      /// Buses for the ST7C exciter model.
      enum class St7cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ST7C exciter model.
      enum class St7cSignalInputs : size_t
      {
        vref,    ///< Optional voltage-control reference signal ID
        vs,      ///< Optional stabilizer input signal signal ID
        vuel,    ///< Optional under-excitation limiter input signal ID
        voel,    ///< Optional over-excitation limiter input signal ID
        vscl,    ///< Optional stator-current limiter summation input signal ID
        vscluel, ///< Optional stator-current limiter under-excitation gate input signal ID
        vscloel, ///< Optional stator-current limiter over-excitation gate input signal ID
      };

      /// Signal outputs for the ST7C exciter model.
      enum class St7cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class St7cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vfb, ///< Limited reference signal
        vpi, ///< Regulator output
      };

      /// Initial values for the ST7C exciter model.
      enum class St7cInitialValues : size_t
      {
        efd,     ///< Field-voltage output
        vs,      ///< Stabilizer input signal
        vuel,    ///< Under-excitation limiter input
        voel,    ///< Over-excitation limiter input
        vscl,    ///< Stator-current limiter summation input
        vscluel, ///< Stator-current limiter under-excitation gate input
        vscloel, ///< Stator-current limiter over-excitation gate input
        vref,    ///< Voltage-control reference
      };

      /**
       * @brief Model data for ST7C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see St7c
       */
      template <typename real_type, typename index_type>
      using St7cData =
          ComponentData<real_type,
                        index_type,
                        St7cParameters,
                        St7cBuses,
                        St7cSignalInputs,
                        St7cSignalOutputs,
                        St7cMonitorableVariables,
                        St7cInitialValues>;

      /// Type of the manifest of the ST7C data
      using St7cManifest = ComponentManifest<St7cParameters,
                                             St7cBuses,
                                             St7cSignalInputs,
                                             St7cSignalOutputs,
                                             St7cMonitorableVariables,
                                             St7cInitialValues>;

      /// Units, symbols and descriptions of the ST7C data
      inline constexpr St7cManifest ST7C_MANIFEST{
          .class_name     = "St7c",
          .description    = "IEEE ST7C static excitation-system model with a proportional-integral regulator and selectable limiter inputs",
          .parameters     = {{
              {St7cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {St7cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {St7cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {St7cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {St7cParameters::Tg, "s", "T_G", "Input lead-lag numerator time constant"},
              {St7cParameters::Tf, "s", "T_F", "Input lead-lag denominator time constant"},
              {St7cParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage reference signal"},
              {St7cParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage reference signal"},
              {St7cParameters::Kpa, "p.u.", "K_\\mathrm{PA}", "Regulator proportional gain"},
              {St7cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage at rated terminal voltage"},
              {St7cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage at rated terminal voltage"},
              {St7cParameters::Kh, "p.u.", "K_H", "High-value gate feedback gain"},
              {St7cParameters::Kl, "p.u.", "K_L", "Low-value gate feedback gain"},
              {St7cParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {St7cParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {St7cParameters::Kia, "p.u.", "K_\\mathrm{IA}", "Feedback gain"},
              {St7cParameters::Tia, "s", "T_\\mathrm{IA}", "Feedback time constant"},
              {St7cParameters::Ta, "s", "T_A", "Rectifier firing time constant"},
          }},
          .buses          = {{
              {St7cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {St7cSignalInputs::vref, "Voltage-control reference"},
              {St7cSignalInputs::vs, "Stabilizer input signal"},
              {St7cSignalInputs::vuel, "Under-excitation limiter input"},
              {St7cSignalInputs::voel, "Over-excitation limiter input"},
              {St7cSignalInputs::vscl, "Stator-current limiter summation input"},
              {St7cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {St7cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {St7cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {St7cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {St7cMonitorableVariables::vfb, "p.u.", "Limited reference signal"},
              {St7cMonitorableVariables::vpi, "p.u.", "Regulator output"},
          }},
          .initial_values = {{
              {St7cInitialValues::efd, "p.u.", "Field-voltage output"},
              {St7cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {St7cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {St7cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {St7cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {St7cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {St7cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {St7cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ST7C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
