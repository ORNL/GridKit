/**
 * @file Exdc1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXDC1 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXDC1 exciter model.
      enum class Exdc1Parameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ke,    ///< \f$K_E\f$ Exciter field resistance line slope margin
        Te,    ///< \f$T_E\f$ Exciter time constant
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf1,   ///< \f$T_\mathrm{F1}\f$ Rate feedback time constant
        Tf2,   ///< \f$T_\mathrm{F2}\f$ Second rate feedback time constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the EXDC1 exciter model.
      enum class Exdc1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXDC1 exciter model.
      enum class Exdc1SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXDC1 exciter model.
      enum class Exdc1SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exdc1MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXDC1 exciter model.
      enum class Exdc1InitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXDC1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exdc1
       */
      template <typename real_type, typename index_type>
      using Exdc1Data =
          ComponentData<real_type,
                        index_type,
                        Exdc1Parameters,
                        Exdc1Buses,
                        Exdc1SignalInputs,
                        Exdc1SignalOutputs,
                        Exdc1MonitorableVariables,
                        Exdc1InitialValues>;

      /// Type of the manifest of the EXDC1 data
      using Exdc1Manifest = ComponentManifest<Exdc1Parameters,
                                              Exdc1Buses,
                                              Exdc1SignalInputs,
                                              Exdc1SignalOutputs,
                                              Exdc1MonitorableVariables,
                                              Exdc1InitialValues>;

      /// Units, symbols and descriptions of the EXDC1 data
      inline constexpr Exdc1Manifest EXDC1_MANIFEST{
          .class_name     = "Exdc1",
          .description    = "IEEE type DC1 DC-commutator excitation-system model",
          .parameters     = {{
              {Exdc1Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exdc1Parameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exdc1Parameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exdc1Parameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exdc1Parameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exdc1Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Exdc1Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Exdc1Parameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
              {Exdc1Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Exdc1Parameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Exdc1Parameters::Tf1, "s", "T_\\mathrm{F1}", "Rate feedback time constant"},
              {Exdc1Parameters::Tf2, "s", "T_\\mathrm{F2}", "Second rate feedback time constant"},
              {Exdc1Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exdc1Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exdc1Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exdc1Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Exdc1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exdc1SignalInputs::speed, "Machine speed deviation"},
              {Exdc1SignalInputs::vref, "Voltage-control reference"},
              {Exdc1SignalInputs::vs, "Stabilizer input signal"},
              {Exdc1SignalInputs::vuel, "Under-excitation limiter input"},
              {Exdc1SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exdc1SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exdc1MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exdc1MonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Exdc1MonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Exdc1InitialValues::efd, "p.u.", "Field-voltage output"},
              {Exdc1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exdc1InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exdc1InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exdc1InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exdc1InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXDC1_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
