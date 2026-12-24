/**
 * @file Esac2aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESAC2A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESAC2A exciter model.
      enum class Esac2aParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Kb,     ///< \f$K_B\f$ Exciter field-current controller gain
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum exciter field voltage
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum exciter field voltage
        Te,     ///< \f$T_E\f$ Exciter time constant
        Vfemax, ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        Kh,     ///< \f$K_H\f$ Exciter field-current feedback gain
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the ESAC2A exciter model.
      enum class Esac2aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESAC2A exciter model.
      enum class Esac2aSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the ESAC2A exciter model.
      enum class Esac2aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esac2aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        va,  ///< Voltage-regulator output
        vr,  ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the ESAC2A exciter model.
      enum class Esac2aInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        ifd,   ///< Machine field current
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
        ve,    ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for ESAC2A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esac2a
       */
      template <typename real_type, typename index_type>
      using Esac2aData =
          ComponentData<real_type,
                        index_type,
                        Esac2aParameters,
                        Esac2aBuses,
                        Esac2aSignalInputs,
                        Esac2aSignalOutputs,
                        Esac2aMonitorableVariables,
                        Esac2aInitialValues>;

      /// Type of the manifest of the ESAC2A data
      using Esac2aManifest = ComponentManifest<Esac2aParameters,
                                               Esac2aBuses,
                                               Esac2aSignalInputs,
                                               Esac2aSignalOutputs,
                                               Esac2aMonitorableVariables,
                                               Esac2aInitialValues>;

      /// Units, symbols and descriptions of the ESAC2A data
      inline constexpr Esac2aManifest ESAC2A_MANIFEST{
          .class_name     = "Esac2a",
          .description    = "IEEE AC2A high-initial-response alternator-rectifier excitation-system model",
          .parameters     = {{
              {Esac2aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esac2aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Esac2aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Esac2aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Esac2aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Esac2aParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Esac2aParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Esac2aParameters::Kb, "p.u.", "K_B", "Exciter field-current controller gain"},
              {Esac2aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum exciter field voltage"},
              {Esac2aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum exciter field voltage"},
              {Esac2aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esac2aParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Esac2aParameters::Kh, "p.u.", "K_H", "Exciter field-current feedback gain"},
              {Esac2aParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Esac2aParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Esac2aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Esac2aParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Esac2aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Esac2aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esac2aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esac2aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esac2aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Esac2aParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Esac2aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esac2aSignalInputs::speed, "Machine speed deviation"},
              {Esac2aSignalInputs::ifd, "Machine field current"},
              {Esac2aSignalInputs::vref, "Voltage-control reference"},
              {Esac2aSignalInputs::vs, "Stabilizer input signal"},
              {Esac2aSignalInputs::vuel, "Under-excitation limiter input"},
              {Esac2aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Esac2aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esac2aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esac2aMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Esac2aMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
              {Esac2aMonitorableVariables::vr, "p.u.", "Exciter field voltage"},
              {Esac2aMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Esac2aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esac2aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Esac2aInitialValues::ifd, "p.u.", "Machine field current"},
              {Esac2aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esac2aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esac2aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esac2aInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Esac2aInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(ESAC2A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
