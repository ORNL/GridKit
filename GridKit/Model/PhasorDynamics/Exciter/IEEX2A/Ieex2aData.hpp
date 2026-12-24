/**
 * @file Ieex2aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEX2A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IEEX2A exciter model.
      enum class Ieex2aParameters : size_t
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

      /// Buses for the IEEX2A exciter model.
      enum class Ieex2aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEEX2A exciter model.
      enum class Ieex2aSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the IEEX2A exciter model.
      enum class Ieex2aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieex2aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the IEEX2A exciter model.
      enum class Ieex2aInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for IEEX2A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieex2a
       */
      template <typename real_type, typename index_type>
      using Ieex2aData =
          ComponentData<real_type,
                        index_type,
                        Ieex2aParameters,
                        Ieex2aBuses,
                        Ieex2aSignalInputs,
                        Ieex2aSignalOutputs,
                        Ieex2aMonitorableVariables,
                        Ieex2aInitialValues>;

      /// Type of the manifest of the IEEX2A data
      using Ieex2aManifest = ComponentManifest<Ieex2aParameters,
                                               Ieex2aBuses,
                                               Ieex2aSignalInputs,
                                               Ieex2aSignalOutputs,
                                               Ieex2aMonitorableVariables,
                                               Ieex2aInitialValues>;

      /// Units, symbols and descriptions of the IEEX2A data
      inline constexpr Ieex2aManifest IEEX2A_MANIFEST{
          .class_name     = "Ieex2a",
          .description    = "IEEE type 2A brushless excitation-system model",
          .parameters     = {{
              {Ieex2aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ieex2aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ieex2aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Ieex2aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Ieex2aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Ieex2aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Ieex2aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Ieex2aParameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
              {Ieex2aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ieex2aParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Ieex2aParameters::Tf1, "s", "T_\\mathrm{F1}", "Rate feedback time constant"},
              {Ieex2aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ieex2aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ieex2aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ieex2aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Ieex2aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ieex2aSignalInputs::vref, "Voltage-control reference"},
              {Ieex2aSignalInputs::vs, "Stabilizer input signal"},
              {Ieex2aSignalInputs::vuel, "Under-excitation limiter input"},
              {Ieex2aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Ieex2aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ieex2aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ieex2aMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Ieex2aMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Ieex2aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ieex2aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ieex2aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ieex2aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ieex2aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IEEX2A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
