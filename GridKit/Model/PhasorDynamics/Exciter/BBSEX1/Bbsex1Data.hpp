/**
 * @file Bbsex1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BBSEX1 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BBSEX1 exciter model.
      enum class Bbsex1Parameters : size_t
      {
        Tf,     ///< \f$T_F\f$ Voltage transducer time constant
        K,      ///< \f$K\f$ Steady-state regulator gain
        T1,     ///< \f$T_1\f$ Regulator denominator time constant
        T2,     ///< \f$T_2\f$ Regulator numerator time constant
        T3,     ///< \f$T_3\f$ Lead-lag numerator time constant
        T4,     ///< \f$T_4\f$ Lead-lag denominator time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum regulator output
        Eefmax, ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage at rated terminal voltage
        Eefmin, ///< \f$E_\mathrm{fd}^{\min}\f$ Minimum field voltage at rated terminal voltage
        Switch, ///< \f$I_\mathrm{sw}\f$ Stabilizer signal routing
      };

      /// Buses for the BBSEX1 exciter model.
      enum class Bbsex1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BBSEX1 exciter model.
      enum class Bbsex1SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the BBSEX1 exciter model.
      enum class Bbsex1SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Bbsex1MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
      };

      /// Initial values for the BBSEX1 exciter model.
      enum class Bbsex1InitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BBSEX1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bbsex1
       */
      template <typename real_type, typename index_type>
      using Bbsex1Data =
          ComponentData<real_type,
                        index_type,
                        Bbsex1Parameters,
                        Bbsex1Buses,
                        Bbsex1SignalInputs,
                        Bbsex1SignalOutputs,
                        Bbsex1MonitorableVariables,
                        Bbsex1InitialValues>;

      /// Type of the manifest of the BBSEX1 data
      using Bbsex1Manifest = ComponentManifest<Bbsex1Parameters,
                                               Bbsex1Buses,
                                               Bbsex1SignalInputs,
                                               Bbsex1SignalOutputs,
                                               Bbsex1MonitorableVariables,
                                               Bbsex1InitialValues>;

      /// Units, symbols and descriptions of the BBSEX1 data
      inline constexpr Bbsex1Manifest BBSEX1_MANIFEST{
          .class_name     = "Bbsex1",
          .description    = "Transformer-fed excitation-system model with transient gain reduction in the regulator feedback",
          .parameters     = {{
              {Bbsex1Parameters::Tf, "s", "T_F", "Voltage transducer time constant"},
              {Bbsex1Parameters::K, "p.u.", "K", "Steady-state regulator gain"},
              {Bbsex1Parameters::T1, "s", "T_1", "Regulator denominator time constant"},
              {Bbsex1Parameters::T2, "s", "T_2", "Regulator numerator time constant"},
              {Bbsex1Parameters::T3, "s", "T_3", "Lead-lag numerator time constant"},
              {Bbsex1Parameters::T4, "s", "T_4", "Lead-lag denominator time constant"},
              {Bbsex1Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Bbsex1Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Bbsex1Parameters::Eefmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage at rated terminal voltage"},
              {Bbsex1Parameters::Eefmin, "p.u.", "E_\\mathrm{fd}^{\\min}", "Minimum field voltage at rated terminal voltage"},
              {Bbsex1Parameters::Switch, "integer", "I_\\mathrm{sw}", "Stabilizer signal routing"},
          }},
          .buses          = {{
              {Bbsex1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Bbsex1SignalInputs::vref, "Voltage-control reference"},
              {Bbsex1SignalInputs::vs, "Stabilizer input signal"},
              {Bbsex1SignalInputs::vuel, "Under-excitation limiter input"},
              {Bbsex1SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Bbsex1SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Bbsex1MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Bbsex1MonitorableVariables::vr, "p.u.", "Regulator output"},
          }},
          .initial_values = {{
              {Bbsex1InitialValues::efd, "p.u.", "Field-voltage output"},
              {Bbsex1InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Bbsex1InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Bbsex1InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Bbsex1InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BBSEX1_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
