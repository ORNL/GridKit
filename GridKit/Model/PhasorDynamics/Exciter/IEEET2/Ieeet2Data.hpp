/**
 * @file Ieeet2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEET2 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IEEET2 exciter model.
      enum class Ieeet2Parameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ke,    ///< \f$K_E\f$ Exciter field resistance line slope margin
        Te,    ///< \f$T_E\f$ Exciter time constant
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf1,   ///< \f$T_\mathrm{F1}\f$ First rate feedback time constant
        Tf2,   ///< \f$T_\mathrm{F2}\f$ Second rate feedback time constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the IEEET2 exciter model.
      enum class Ieeet2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEEET2 exciter model.
      enum class Ieeet2SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the IEEET2 exciter model.
      enum class Ieeet2SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeet2MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the IEEET2 exciter model.
      enum class Ieeet2InitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for IEEET2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeet2
       */
      template <typename real_type, typename index_type>
      using Ieeet2Data =
          ComponentData<real_type,
                        index_type,
                        Ieeet2Parameters,
                        Ieeet2Buses,
                        Ieeet2SignalInputs,
                        Ieeet2SignalOutputs,
                        Ieeet2MonitorableVariables,
                        Ieeet2InitialValues>;

      /// Type of the manifest of the IEEET2 data
      using Ieeet2Manifest = ComponentManifest<Ieeet2Parameters,
                                               Ieeet2Buses,
                                               Ieeet2SignalInputs,
                                               Ieeet2SignalOutputs,
                                               Ieeet2MonitorableVariables,
                                               Ieeet2InitialValues>;

      /// Units, symbols and descriptions of the IEEET2 data
      inline constexpr Ieeet2Manifest IEEET2_MANIFEST{
          .class_name     = "Ieeet2",
          .description    = "IEEE type 2 brushless excitation-system model",
          .parameters     = {{
              {Ieeet2Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ieeet2Parameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ieeet2Parameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Ieeet2Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Ieeet2Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Ieeet2Parameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
              {Ieeet2Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Ieeet2Parameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Ieeet2Parameters::Tf1, "s", "T_\\mathrm{F1}", "First rate feedback time constant"},
              {Ieeet2Parameters::Tf2, "s", "T_\\mathrm{F2}", "Second rate feedback time constant"},
              {Ieeet2Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ieeet2Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ieeet2Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ieeet2Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Ieeet2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ieeet2SignalInputs::vref, "Voltage-control reference"},
              {Ieeet2SignalInputs::vs, "Stabilizer input signal"},
              {Ieeet2SignalInputs::vuel, "Under-excitation limiter input"},
              {Ieeet2SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Ieeet2SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ieeet2MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ieeet2MonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Ieeet2MonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Ieeet2InitialValues::efd, "p.u.", "Field-voltage output"},
              {Ieeet2InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ieeet2InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ieeet2InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ieeet2InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IEEET2_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
