/**
 * @file Esac8bgeData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESAC8BGE exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESAC8BGE exciter model.
      enum class Esac8bgeParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Kpr,    ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,    ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        Kdr,    ///< \f$K_\mathrm{DR}\f$ Voltage-regulator derivative gain
        Tdr,    ///< \f$T_\mathrm{DR}\f$ Voltage-regulator derivative time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum amplifier output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum amplifier output
        Ka,     ///< \f$K_A\f$ Amplifier gain
        Ta,     ///< \f$T_A\f$ Amplifier time constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        Vfemax, ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        Vemin,  ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        VTMult, ///< \f$s_\mathrm{VT}\f$ Terminal-voltage multiplier flag of the amplifier limits
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the ESAC8BGE exciter model.
      enum class Esac8bgeBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESAC8BGE exciter model.
      enum class Esac8bgeSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the ESAC8BGE exciter model.
      enum class Esac8bgeSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esac8bgeMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Amplifier output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the ESAC8BGE exciter model.
      enum class Esac8bgeInitialValues : size_t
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
       * @brief Model data for ESAC8BGE: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esac8bge
       */
      template <typename real_type, typename index_type>
      using Esac8bgeData =
          ComponentData<real_type,
                        index_type,
                        Esac8bgeParameters,
                        Esac8bgeBuses,
                        Esac8bgeSignalInputs,
                        Esac8bgeSignalOutputs,
                        Esac8bgeMonitorableVariables,
                        Esac8bgeInitialValues>;

      /// Type of the manifest of the ESAC8BGE data
      using Esac8bgeManifest = ComponentManifest<Esac8bgeParameters,
                                                 Esac8bgeBuses,
                                                 Esac8bgeSignalInputs,
                                                 Esac8bgeSignalOutputs,
                                                 Esac8bgeMonitorableVariables,
                                                 Esac8bgeInitialValues>;

      /// Units, symbols and descriptions of the ESAC8BGE data
      inline constexpr Esac8bgeManifest ESAC8BGE_MANIFEST{
          .class_name     = "Esac8bge",
          .description    = "IEEE AC8B excitation-system model with optional speed multiplier and terminal-voltage limits",
          .parameters     = {{
              {Esac8bgeParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esac8bgeParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {Esac8bgeParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {Esac8bgeParameters::Kdr, "s", "K_\\mathrm{DR}", "Voltage-regulator derivative gain"},
              {Esac8bgeParameters::Tdr, "s", "T_\\mathrm{DR}", "Voltage-regulator derivative time constant"},
              {Esac8bgeParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum amplifier output"},
              {Esac8bgeParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum amplifier output"},
              {Esac8bgeParameters::Ka, "p.u.", "K_A", "Amplifier gain"},
              {Esac8bgeParameters::Ta, "s", "T_A", "Amplifier time constant"},
              {Esac8bgeParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esac8bgeParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Esac8bgeParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Esac8bgeParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Esac8bgeParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Esac8bgeParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Esac8bgeParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esac8bgeParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esac8bgeParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esac8bgeParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Esac8bgeParameters::VTMult, "boolean", "s_\\mathrm{VT}", "Terminal-voltage multiplier flag of the amplifier limits"},
              {Esac8bgeParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Esac8bgeBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esac8bgeSignalInputs::speed, "Machine speed deviation"},
              {Esac8bgeSignalInputs::ifd, "Machine field current"},
              {Esac8bgeSignalInputs::vref, "Voltage-control reference"},
              {Esac8bgeSignalInputs::vs, "Stabilizer input signal"},
              {Esac8bgeSignalInputs::vuel, "Under-excitation limiter input"},
              {Esac8bgeSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Esac8bgeSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esac8bgeMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esac8bgeMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Esac8bgeMonitorableVariables::vr, "p.u.", "Amplifier output"},
              {Esac8bgeMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Esac8bgeInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esac8bgeInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Esac8bgeInitialValues::ifd, "p.u.", "Machine field current"},
              {Esac8bgeInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esac8bgeInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esac8bgeInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esac8bgeInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Esac8bgeInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(ESAC8BGE_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
