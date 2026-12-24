/**
 * @file Ieeex1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEEX1 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IEEEX1 exciter model.
      enum class Ieeex1Parameters : size_t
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
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the IEEEX1 exciter model.
      enum class Ieeex1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEEEX1 exciter model.
      enum class Ieeex1SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the IEEEX1 exciter model.
      enum class Ieeex1SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeex1MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the IEEEX1 exciter model.
      enum class Ieeex1InitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for IEEEX1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeex1
       */
      template <typename real_type, typename index_type>
      using Ieeex1Data =
          ComponentData<real_type,
                        index_type,
                        Ieeex1Parameters,
                        Ieeex1Buses,
                        Ieeex1SignalInputs,
                        Ieeex1SignalOutputs,
                        Ieeex1MonitorableVariables,
                        Ieeex1InitialValues>;

      /// Type of the manifest of the IEEEX1 data
      using Ieeex1Manifest = ComponentManifest<Ieeex1Parameters,
                                               Ieeex1Buses,
                                               Ieeex1SignalInputs,
                                               Ieeex1SignalOutputs,
                                               Ieeex1MonitorableVariables,
                                               Ieeex1InitialValues>;

      /// Units, symbols and descriptions of the IEEEX1 data
      inline constexpr Ieeex1Manifest IEEEX1_MANIFEST{
          .class_name     = "Ieeex1",
          .description    = "IEEE type 1 excitation-system model with a lead-lag",
          .parameters     = {{
              {Ieeex1Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ieeex1Parameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ieeex1Parameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Ieeex1Parameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Ieeex1Parameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Ieeex1Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Ieeex1Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Ieeex1Parameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
              {Ieeex1Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Ieeex1Parameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Ieeex1Parameters::Tf1, "s", "T_\\mathrm{F1}", "Rate feedback time constant"},
              {Ieeex1Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ieeex1Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ieeex1Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ieeex1Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Ieeex1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ieeex1SignalInputs::vref, "Voltage-control reference"},
              {Ieeex1SignalInputs::vs, "Stabilizer input signal"},
              {Ieeex1SignalInputs::vuel, "Under-excitation limiter input"},
              {Ieeex1SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Ieeex1SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ieeex1MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ieeex1MonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Ieeex1MonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Ieeex1InitialValues::efd, "p.u.", "Field-voltage output"},
              {Ieeex1InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ieeex1InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ieeex1InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ieeex1InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IEEEX1_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
