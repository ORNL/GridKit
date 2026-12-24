/**
 * @file Exac1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXAC1 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXAC1 exciter model.
      enum class Exac1Parameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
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
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the EXAC1 exciter model.
      enum class Exac1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXAC1 exciter model.
      enum class Exac1SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXAC1 exciter model.
      enum class Exac1SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exac1MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vc,  ///< Filtered terminal voltage
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXAC1 exciter model.
      enum class Exac1InitialValues : size_t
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
       * @brief Model data for EXAC1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exac1
       */
      template <typename real_type, typename index_type>
      using Exac1Data =
          ComponentData<real_type,
                        index_type,
                        Exac1Parameters,
                        Exac1Buses,
                        Exac1SignalInputs,
                        Exac1SignalOutputs,
                        Exac1MonitorableVariables,
                        Exac1InitialValues>;

      /// Type of the manifest of the EXAC1 data
      using Exac1Manifest = ComponentManifest<Exac1Parameters,
                                              Exac1Buses,
                                              Exac1SignalInputs,
                                              Exac1SignalOutputs,
                                              Exac1MonitorableVariables,
                                              Exac1InitialValues>;

      /// Units, symbols and descriptions of the EXAC1 data
      inline constexpr Exac1Manifest EXAC1_MANIFEST{
          .class_name     = "Exac1",
          .description    = "IEEE AC1 alternator-rectifier excitation-system model",
          .parameters     = {{
              {Exac1Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exac1Parameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exac1Parameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exac1Parameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exac1Parameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exac1Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Exac1Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Exac1Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Exac1Parameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Exac1Parameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Exac1Parameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exac1Parameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Exac1Parameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Exac1Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exac1Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exac1Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exac1Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Exac1Parameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Exac1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exac1SignalInputs::speed, "Machine speed deviation"},
              {Exac1SignalInputs::ifd, "Machine field current"},
              {Exac1SignalInputs::vref, "Voltage-control reference"},
              {Exac1SignalInputs::vs, "Stabilizer input signal"},
              {Exac1SignalInputs::vuel, "Under-excitation limiter input"},
              {Exac1SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exac1SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exac1MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exac1MonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Exac1MonitorableVariables::vc, "p.u.", "Filtered terminal voltage"},
              {Exac1MonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Exac1MonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Exac1InitialValues::efd, "p.u.", "Field-voltage output"},
              {Exac1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exac1InitialValues::ifd, "p.u.", "Machine field current"},
              {Exac1InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exac1InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exac1InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exac1InitialValues::vref, "p.u.", "Voltage-control reference"},
              {Exac1InitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(EXAC1_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
