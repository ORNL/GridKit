/**
 * @file Esdc4bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESDC4B exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESDC4B exciter model.
      enum class Esdc4bParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Amplifier gain
        Ta,     ///< \f$T_A\f$ Amplifier time constant
        Kp,     ///< \f$K_P\f$ Regulator proportional gain
        Ki,     ///< \f$K_I\f$ Regulator integral gain
        Kd,     ///< \f$K_D\f$ Regulator derivative gain
        Td,     ///< \f$T_D\f$ Regulator derivative time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum amplifier output at rated voltage
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum amplifier output at rated voltage
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Vemin,  ///< \f$V_E^{\min}\f$ Minimum exciter voltage
        OEL,    ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,    ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the ESDC4B exciter model.
      enum class Esdc4bBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESDC4B exciter model.
      enum class Esdc4bSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the ESDC4B exciter model.
      enum class Esdc4bSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esdc4bMonitorableVariables : size_t
      {
        efd,  ///< Field-voltage output
        ve,   ///< Exciter voltage
        vr,   ///< Limited amplifier output
        vpid, ///< Limited PID regulator output
      };

      /// Initial values for the ESDC4B exciter model.
      enum class Esdc4bInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
      };

      /**
       * @brief Model data for ESDC4B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esdc4b
       */
      template <typename real_type, typename index_type>
      using Esdc4bData =
          ComponentData<real_type,
                        index_type,
                        Esdc4bParameters,
                        Esdc4bBuses,
                        Esdc4bSignalInputs,
                        Esdc4bSignalOutputs,
                        Esdc4bMonitorableVariables,
                        Esdc4bInitialValues>;

      /// Type of the manifest of the ESDC4B data
      using Esdc4bManifest = ComponentManifest<Esdc4bParameters,
                                               Esdc4bBuses,
                                               Esdc4bSignalInputs,
                                               Esdc4bSignalOutputs,
                                               Esdc4bMonitorableVariables,
                                               Esdc4bInitialValues>;

      /// Units, symbols and descriptions of the ESDC4B data
      inline constexpr Esdc4bManifest ESDC4B_MANIFEST{
          .class_name     = "Esdc4b",
          .description    = "IEEE DC4B DC-commutator excitation-system model with a PID regulator",
          .parameters     = {{
              {Esdc4bParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esdc4bParameters::Ka, "p.u.", "K_A", "Amplifier gain"},
              {Esdc4bParameters::Ta, "s", "T_A", "Amplifier time constant"},
              {Esdc4bParameters::Kp, "p.u.", "K_P", "Regulator proportional gain"},
              {Esdc4bParameters::Ki, "p.u./s", "K_I", "Regulator integral gain"},
              {Esdc4bParameters::Kd, "s", "K_D", "Regulator derivative gain"},
              {Esdc4bParameters::Td, "s", "T_D", "Regulator derivative time constant"},
              {Esdc4bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum amplifier output at rated voltage"},
              {Esdc4bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum amplifier output at rated voltage"},
              {Esdc4bParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Esdc4bParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esdc4bParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Esdc4bParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Esdc4bParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esdc4bParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esdc4bParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esdc4bParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Esdc4bParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum exciter voltage"},
              {Esdc4bParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Esdc4bParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Esdc4bParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Esdc4bBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esdc4bSignalInputs::speed, "Machine speed deviation"},
              {Esdc4bSignalInputs::vref, "Voltage-control reference"},
              {Esdc4bSignalInputs::vs, "Stabilizer input signal"},
              {Esdc4bSignalInputs::vuel, "Under-excitation limiter input"},
              {Esdc4bSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Esdc4bSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esdc4bMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esdc4bMonitorableVariables::ve, "p.u.", "Exciter voltage"},
              {Esdc4bMonitorableVariables::vr, "p.u.", "Limited amplifier output"},
              {Esdc4bMonitorableVariables::vpid, "p.u.", "Limited PID regulator output"},
          }},
          .initial_values = {{
              {Esdc4bInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esdc4bInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Esdc4bInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esdc4bInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esdc4bInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esdc4bInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESDC4B_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
