/**
 * @file Esst7bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESST7B exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESST7B exciter model.
      enum class Esst7bParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Kpa,   ///< \f$K_{PA}\f$ Regulator proportional gain
        Kia,   ///< \f$K_{IA}\f$ Feedback gain
        Tia,   ///< \f$T_{IA}\f$ Feedback time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Tf,    ///< \f$T_F\f$ Input lead-lag denominator time constant
        Tg,    ///< \f$T_G\f$ Input lead-lag numerator time constant
        Kl,    ///< \f$K_L\f$ Low-value gate feedback gain
        Kh,    ///< \f$K_H\f$ High-value gate feedback gain
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum field voltage at rated terminal voltage
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum field voltage at rated terminal voltage
        Vmax,  ///< \f$V^{\max}\f$ Maximum voltage reference signal
        Vmin,  ///< \f$V^{\min}\f$ Minimum voltage reference signal
        UEL,   ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        OEL,   ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        Ts,    ///< \f$T_S\f$ Rectifier firing time constant
      };

      /// Buses for the ESST7B exciter model.
      enum class Esst7bBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESST7B exciter model.
      enum class Esst7bSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
        vscl, ///< Optional stator-current limiter input signal ID
      };

      /// Signal outputs for the ESST7B exciter model.
      enum class Esst7bSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esst7bMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vrf, ///< Limited reference signal
        vpi, ///< Regulator output
        vr,  ///< Limited field-voltage command
      };

      /// Initial values for the ESST7B exciter model.
      enum class Esst7bInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vscl, ///< Stator-current limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for ESST7B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esst7b
       */
      template <typename real_type, typename index_type>
      using Esst7bData =
          ComponentData<real_type,
                        index_type,
                        Esst7bParameters,
                        Esst7bBuses,
                        Esst7bSignalInputs,
                        Esst7bSignalOutputs,
                        Esst7bMonitorableVariables,
                        Esst7bInitialValues>;

      /// Type of the manifest of the ESST7B data
      using Esst7bManifest = ComponentManifest<Esst7bParameters,
                                               Esst7bBuses,
                                               Esst7bSignalInputs,
                                               Esst7bSignalOutputs,
                                               Esst7bMonitorableVariables,
                                               Esst7bInitialValues>;

      /// Units, symbols and descriptions of the ESST7B data
      inline constexpr Esst7bManifest ESST7B_MANIFEST{
          .class_name     = "Esst7b",
          .description    = "IEEE ST7B static excitation-system model with a proportional-integral regulator and selectable limiter inputs",
          .parameters     = {{
              {Esst7bParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esst7bParameters::Kpa, "p.u.", "K_{PA}", "Regulator proportional gain"},
              {Esst7bParameters::Kia, "p.u.", "K_{IA}", "Feedback gain"},
              {Esst7bParameters::Tia, "s", "T_{IA}", "Feedback time constant"},
              {Esst7bParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Esst7bParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Esst7bParameters::Tf, "s", "T_F", "Input lead-lag denominator time constant"},
              {Esst7bParameters::Tg, "s", "T_G", "Input lead-lag numerator time constant"},
              {Esst7bParameters::Kl, "p.u.", "K_L", "Low-value gate feedback gain"},
              {Esst7bParameters::Kh, "p.u.", "K_H", "High-value gate feedback gain"},
              {Esst7bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage at rated terminal voltage"},
              {Esst7bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage at rated terminal voltage"},
              {Esst7bParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage reference signal"},
              {Esst7bParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage reference signal"},
              {Esst7bParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Esst7bParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Esst7bParameters::Ts, "s", "T_S", "Rectifier firing time constant"},
          }},
          .buses          = {{
              {Esst7bBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esst7bSignalInputs::vref, "Voltage-control reference"},
              {Esst7bSignalInputs::vs, "Stabilizer input signal"},
              {Esst7bSignalInputs::vuel, "Under-excitation limiter input"},
              {Esst7bSignalInputs::voel, "Over-excitation limiter input"},
              {Esst7bSignalInputs::vscl, "Stator-current limiter input"},
          }},
          .outputs        = {{
              {Esst7bSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esst7bMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esst7bMonitorableVariables::vrf, "p.u.", "Limited reference signal"},
              {Esst7bMonitorableVariables::vpi, "p.u.", "Regulator output"},
              {Esst7bMonitorableVariables::vr, "p.u.", "Limited field-voltage command"},
          }},
          .initial_values = {{
              {Esst7bInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esst7bInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esst7bInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esst7bInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esst7bInitialValues::vscl, "p.u.", "Stator-current limiter input"},
              {Esst7bInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESST7B_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
