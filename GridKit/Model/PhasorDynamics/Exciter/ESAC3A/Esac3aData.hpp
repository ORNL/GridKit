/**
 * @file Esac3aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESAC3A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESAC3A exciter model.
      enum class Esac3aParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Te,     ///< \f$T_E\f$ Exciter time constant
        Vfemin, ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        Kr,     ///< \f$K_R\f$ Field-voltage feedback gain
        Kf,     ///< \f$K_F\f$ Rate feedback gain below the break level
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Kn,     ///< \f$K_N\f$ Rate feedback gain above the break level
        Efdn,   ///< \f$E_\mathrm{fdn}\f$ Rate feedback break level
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Vfemax, ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the ESAC3A exciter model.
      enum class Esac3aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESAC3A exciter model.
      enum class Esac3aSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the ESAC3A exciter model.
      enum class Esac3aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esac3aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the ESAC3A exciter model.
      enum class Esac3aInitialValues : size_t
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
       * @brief Model data for ESAC3A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esac3a
       */
      template <typename real_type, typename index_type>
      using Esac3aData =
          ComponentData<real_type,
                        index_type,
                        Esac3aParameters,
                        Esac3aBuses,
                        Esac3aSignalInputs,
                        Esac3aSignalOutputs,
                        Esac3aMonitorableVariables,
                        Esac3aInitialValues>;

      /// Type of the manifest of the ESAC3A data
      using Esac3aManifest = ComponentManifest<Esac3aParameters,
                                               Esac3aBuses,
                                               Esac3aSignalInputs,
                                               Esac3aSignalOutputs,
                                               Esac3aMonitorableVariables,
                                               Esac3aInitialValues>;

      /// Units, symbols and descriptions of the ESAC3A data
      inline constexpr Esac3aManifest ESAC3A_MANIFEST{
          .class_name     = "Esac3a",
          .description    = "IEEE AC3A self-excited alternator-rectifier excitation-system model",
          .parameters     = {{
              {Esac3aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esac3aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Esac3aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Esac3aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Esac3aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Esac3aParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Esac3aParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Esac3aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esac3aParameters::Vfemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Esac3aParameters::Kr, "p.u.", "K_R", "Field-voltage feedback gain"},
              {Esac3aParameters::Kf, "p.u.", "K_F", "Rate feedback gain below the break level"},
              {Esac3aParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Esac3aParameters::Kn, "p.u.", "K_N", "Rate feedback gain above the break level"},
              {Esac3aParameters::Efdn, "p.u.", "E_\\mathrm{fdn}", "Rate feedback break level"},
              {Esac3aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Esac3aParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Esac3aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Esac3aParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Esac3aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esac3aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esac3aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esac3aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Esac3aParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Esac3aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esac3aSignalInputs::speed, "Machine speed deviation"},
              {Esac3aSignalInputs::ifd, "Machine field current"},
              {Esac3aSignalInputs::vref, "Voltage-control reference"},
              {Esac3aSignalInputs::vs, "Stabilizer input signal"},
              {Esac3aSignalInputs::vuel, "Under-excitation limiter input"},
              {Esac3aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Esac3aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esac3aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esac3aMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Esac3aMonitorableVariables::vr, "p.u.", "Exciter field voltage"},
              {Esac3aMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Esac3aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esac3aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Esac3aInitialValues::ifd, "p.u.", "Machine field current"},
              {Esac3aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esac3aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esac3aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esac3aInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Esac3aInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(ESAC3A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
