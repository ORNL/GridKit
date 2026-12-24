/**
 * @file Esac1aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESAC1A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESAC1A exciter model.
      enum class Esac1aParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        VrMax,  ///< \f$V_R^{\max}\f$ Maximum exciter field voltage
        VrMin,  ///< \f$V_R^{\min}\f$ Minimum exciter field voltage
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the ESAC1A exciter model.
      enum class Esac1aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESAC1A exciter model.
      enum class Esac1aSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the ESAC1A exciter model.
      enum class Esac1aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esac1aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the ESAC1A exciter model.
      enum class Esac1aInitialValues : size_t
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
       * @brief Model data for ESAC1A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esac1a
       */
      template <typename real_type, typename index_type>
      using Esac1aData =
          ComponentData<real_type,
                        index_type,
                        Esac1aParameters,
                        Esac1aBuses,
                        Esac1aSignalInputs,
                        Esac1aSignalOutputs,
                        Esac1aMonitorableVariables,
                        Esac1aInitialValues>;

      /// Type of the manifest of the ESAC1A data
      using Esac1aManifest = ComponentManifest<Esac1aParameters,
                                               Esac1aBuses,
                                               Esac1aSignalInputs,
                                               Esac1aSignalOutputs,
                                               Esac1aMonitorableVariables,
                                               Esac1aInitialValues>;

      /// Units, symbols and descriptions of the ESAC1A data
      inline constexpr Esac1aManifest ESAC1A_MANIFEST{
          .class_name     = "Esac1a",
          .description    = "IEEE AC1A alternator-rectifier excitation-system model",
          .parameters     = {{
              {Esac1aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esac1aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Esac1aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Esac1aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Esac1aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Esac1aParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Esac1aParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Esac1aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esac1aParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Esac1aParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Esac1aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Esac1aParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Esac1aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Esac1aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esac1aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esac1aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esac1aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Esac1aParameters::VrMax, "p.u.", "V_R^{\\max}", "Maximum exciter field voltage"},
              {Esac1aParameters::VrMin, "p.u.", "V_R^{\\min}", "Minimum exciter field voltage"},
              {Esac1aParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Esac1aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esac1aSignalInputs::speed, "Machine speed deviation"},
              {Esac1aSignalInputs::ifd, "Machine field current"},
              {Esac1aSignalInputs::vref, "Voltage-control reference"},
              {Esac1aSignalInputs::vs, "Stabilizer input signal"},
              {Esac1aSignalInputs::vuel, "Under-excitation limiter input"},
              {Esac1aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Esac1aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esac1aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esac1aMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Esac1aMonitorableVariables::vr, "p.u.", "Exciter field voltage"},
              {Esac1aMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Esac1aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esac1aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Esac1aInitialValues::ifd, "p.u.", "Machine field current"},
              {Esac1aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esac1aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esac1aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esac1aInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Esac1aInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(ESAC1A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
