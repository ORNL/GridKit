/**
 * @file Esdc2aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESDC2A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESDC2A exciter model.
      enum class Esdc2aParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum regulator output at rated terminal voltage
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum regulator output at rated terminal voltage
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf1,    ///< \f$T_{F1}\f$ Rate feedback time constant
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        UEL,    ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        exclim, ///< \f$s_\mathrm{lim}\f$ Exciter-voltage lower-limit flag
      };

      /// Buses for the ESDC2A exciter model.
      enum class Esdc2aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESDC2A exciter model.
      enum class Esdc2aSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
      };

      /// Signal outputs for the ESDC2A exciter model.
      enum class Esdc2aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esdc2aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vc,  ///< Filtered terminal voltage
        vr,  ///< Limited regulator output
        vf,  ///< Rate feedback signal
        se,  ///< Saturation contribution
        vfe, ///< Exciter feedback signal
      };

      /// Initial values for the ESDC2A exciter model.
      enum class Esdc2aInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        vref,  ///< Voltage-control reference
      };

      /**
       * @brief Model data for ESDC2A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esdc2a
       */
      template <typename real_type, typename index_type>
      using Esdc2aData =
          ComponentData<real_type,
                        index_type,
                        Esdc2aParameters,
                        Esdc2aBuses,
                        Esdc2aSignalInputs,
                        Esdc2aSignalOutputs,
                        Esdc2aMonitorableVariables,
                        Esdc2aInitialValues>;

      /// Type of the manifest of the ESDC2A data
      using Esdc2aManifest = ComponentManifest<Esdc2aParameters,
                                               Esdc2aBuses,
                                               Esdc2aSignalInputs,
                                               Esdc2aSignalOutputs,
                                               Esdc2aMonitorableVariables,
                                               Esdc2aInitialValues>;

      /// Units, symbols and descriptions of the ESDC2A data
      inline constexpr Esdc2aManifest ESDC2A_MANIFEST{
          .class_name     = "Esdc2a",
          .description    = "IEEE DC2A DC-commutator excitation-system model with a bus-fed regulator",
          .parameters     = {{
              {Esdc2aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esdc2aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Esdc2aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Esdc2aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Esdc2aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Esdc2aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output at rated terminal voltage"},
              {Esdc2aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output at rated terminal voltage"},
              {Esdc2aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Esdc2aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esdc2aParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Esdc2aParameters::Tf1, "s", "T_{F1}", "Rate feedback time constant"},
              {Esdc2aParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
              {Esdc2aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esdc2aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esdc2aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esdc2aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Esdc2aParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Esdc2aParameters::exclim, "boolean", "s_\\mathrm{lim}", "Exciter-voltage lower-limit flag"},
          }},
          .buses          = {{
              {Esdc2aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esdc2aSignalInputs::speed, "Machine speed deviation"},
              {Esdc2aSignalInputs::vref, "Voltage-control reference"},
              {Esdc2aSignalInputs::vs, "Stabilizer input signal"},
              {Esdc2aSignalInputs::vuel, "Under-excitation limiter input"},
          }},
          .outputs        = {{
              {Esdc2aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esdc2aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esdc2aMonitorableVariables::vc, "p.u.", "Filtered terminal voltage"},
              {Esdc2aMonitorableVariables::vr, "p.u.", "Limited regulator output"},
              {Esdc2aMonitorableVariables::vf, "p.u.", "Rate feedback signal"},
              {Esdc2aMonitorableVariables::se, "p.u.", "Saturation contribution"},
              {Esdc2aMonitorableVariables::vfe, "p.u.", "Exciter feedback signal"},
          }},
          .initial_values = {{
              {Esdc2aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esdc2aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Esdc2aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esdc2aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esdc2aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESDC2A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
