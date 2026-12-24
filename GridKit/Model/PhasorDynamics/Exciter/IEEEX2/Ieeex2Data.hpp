/**
 * @file Ieeex2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEEX2 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IEEEX2 exciter model.
      enum class Ieeex2Parameters : size_t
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
        Tf1,   ///< \f$T_\mathrm{F1}\f$ First rate feedback time constant
        Tf2,   ///< \f$T_\mathrm{F2}\f$ Second rate feedback time constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the IEEEX2 exciter model.
      enum class Ieeex2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEEEX2 exciter model.
      enum class Ieeex2SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the IEEEX2 exciter model.
      enum class Ieeex2SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeex2MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the IEEEX2 exciter model.
      enum class Ieeex2InitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for IEEEX2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeex2
       */
      template <typename real_type, typename index_type>
      using Ieeex2Data =
          ComponentData<real_type,
                        index_type,
                        Ieeex2Parameters,
                        Ieeex2Buses,
                        Ieeex2SignalInputs,
                        Ieeex2SignalOutputs,
                        Ieeex2MonitorableVariables,
                        Ieeex2InitialValues>;

      /// Type of the manifest of the IEEEX2 data
      using Ieeex2Manifest = ComponentManifest<Ieeex2Parameters,
                                               Ieeex2Buses,
                                               Ieeex2SignalInputs,
                                               Ieeex2SignalOutputs,
                                               Ieeex2MonitorableVariables,
                                               Ieeex2InitialValues>;

      /// Units, symbols and descriptions of the IEEEX2 data
      inline constexpr Ieeex2Manifest IEEEX2_MANIFEST{
          .class_name     = "Ieeex2",
          .description    = "IEEE type 2 brushless excitation-system model with a lead-lag",
          .parameters     = {{
              {Ieeex2Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ieeex2Parameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ieeex2Parameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Ieeex2Parameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Ieeex2Parameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Ieeex2Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Ieeex2Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Ieeex2Parameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
              {Ieeex2Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Ieeex2Parameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Ieeex2Parameters::Tf1, "s", "T_\\mathrm{F1}", "First rate feedback time constant"},
              {Ieeex2Parameters::Tf2, "s", "T_\\mathrm{F2}", "Second rate feedback time constant"},
              {Ieeex2Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ieeex2Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ieeex2Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ieeex2Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Ieeex2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ieeex2SignalInputs::vref, "Voltage-control reference"},
              {Ieeex2SignalInputs::vs, "Stabilizer input signal"},
              {Ieeex2SignalInputs::vuel, "Under-excitation limiter input"},
              {Ieeex2SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Ieeex2SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ieeex2MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ieeex2MonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Ieeex2MonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Ieeex2InitialValues::efd, "p.u.", "Field-voltage output"},
              {Ieeex2InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ieeex2InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ieeex2InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ieeex2InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IEEEX2_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
