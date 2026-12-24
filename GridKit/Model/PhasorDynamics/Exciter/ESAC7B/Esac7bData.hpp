/**
 * @file Esac7bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESAC7B exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESAC7B exciter model.
      enum class Esac7bParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Kpr,    ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,    ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        Kdr,    ///< \f$K_\mathrm{DR}\f$ Voltage-regulator derivative gain
        Tdr,    ///< \f$T_\mathrm{DR}\f$ Voltage-regulator derivative time constant
        Vrmax,  ///< \f$V_\mathrm{PID}^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_\mathrm{PID}^{\min}\f$ Minimum voltage-regulator output
        Kpa,    ///< \f$K_\mathrm{PA}\f$ Amplifier proportional gain
        Kia,    ///< \f$K_\mathrm{IA}\f$ Amplifier integral gain
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum amplifier output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum amplifier output
        Kp,     ///< \f$K_P\f$ Potential source gain
        Kl,     ///< \f$K_L\f$ Exciter field-voltage lower-limit gain
        Te,     ///< \f$T_E\f$ Exciter time constant
        Vfemax, ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        Vemin,  ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        KF1,    ///< \f$K_\mathrm{F1}\f$ Field-voltage feedback gain
        KF2,    ///< \f$K_\mathrm{F2}\f$ Exciter field-current feedback gain
        KF3,    ///< \f$K_\mathrm{F3}\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the ESAC7B exciter model.
      enum class Esac7bBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESAC7B exciter model.
      enum class Esac7bSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the ESAC7B exciter model.
      enum class Esac7bSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esac7bMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        va,  ///< Amplifier output
        vr,  ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the ESAC7B exciter model.
      enum class Esac7bInitialValues : size_t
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
       * @brief Model data for ESAC7B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esac7b
       */
      template <typename real_type, typename index_type>
      using Esac7bData =
          ComponentData<real_type,
                        index_type,
                        Esac7bParameters,
                        Esac7bBuses,
                        Esac7bSignalInputs,
                        Esac7bSignalOutputs,
                        Esac7bMonitorableVariables,
                        Esac7bInitialValues>;

      /// Type of the manifest of the ESAC7B data
      using Esac7bManifest = ComponentManifest<Esac7bParameters,
                                               Esac7bBuses,
                                               Esac7bSignalInputs,
                                               Esac7bSignalOutputs,
                                               Esac7bMonitorableVariables,
                                               Esac7bInitialValues>;

      /// Units, symbols and descriptions of the ESAC7B data
      inline constexpr Esac7bManifest ESAC7B_MANIFEST{
          .class_name     = "Esac7b",
          .description    = "IEEE AC7B alternator-rectifier excitation-system model with PID and PI regulators",
          .parameters     = {{
              {Esac7bParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esac7bParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {Esac7bParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {Esac7bParameters::Kdr, "s", "K_\\mathrm{DR}", "Voltage-regulator derivative gain"},
              {Esac7bParameters::Tdr, "s", "T_\\mathrm{DR}", "Voltage-regulator derivative time constant"},
              {Esac7bParameters::Vrmax, "p.u.", "V_\\mathrm{PID}^{\\max}", "Maximum voltage-regulator output"},
              {Esac7bParameters::Vrmin, "p.u.", "V_\\mathrm{PID}^{\\min}", "Minimum voltage-regulator output"},
              {Esac7bParameters::Kpa, "p.u.", "K_\\mathrm{PA}", "Amplifier proportional gain"},
              {Esac7bParameters::Kia, "p.u./s", "K_\\mathrm{IA}", "Amplifier integral gain"},
              {Esac7bParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum amplifier output"},
              {Esac7bParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum amplifier output"},
              {Esac7bParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Esac7bParameters::Kl, "p.u.", "K_L", "Exciter field-voltage lower-limit gain"},
              {Esac7bParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esac7bParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Esac7bParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Esac7bParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Esac7bParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Esac7bParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Esac7bParameters::KF1, "p.u.", "K_\\mathrm{F1}", "Field-voltage feedback gain"},
              {Esac7bParameters::KF2, "p.u.", "K_\\mathrm{F2}", "Exciter field-current feedback gain"},
              {Esac7bParameters::KF3, "p.u.", "K_\\mathrm{F3}", "Rate feedback gain"},
              {Esac7bParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Esac7bParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esac7bParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esac7bParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esac7bParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Esac7bParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Esac7bBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esac7bSignalInputs::speed, "Machine speed deviation"},
              {Esac7bSignalInputs::ifd, "Machine field current"},
              {Esac7bSignalInputs::vref, "Voltage-control reference"},
              {Esac7bSignalInputs::vs, "Stabilizer input signal"},
              {Esac7bSignalInputs::vuel, "Under-excitation limiter input"},
              {Esac7bSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Esac7bSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esac7bMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esac7bMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Esac7bMonitorableVariables::va, "p.u.", "Amplifier output"},
              {Esac7bMonitorableVariables::vr, "p.u.", "Exciter field voltage"},
              {Esac7bMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Esac7bInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esac7bInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Esac7bInitialValues::ifd, "p.u.", "Machine field current"},
              {Esac7bInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esac7bInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esac7bInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esac7bInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Esac7bInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(ESAC7B_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
