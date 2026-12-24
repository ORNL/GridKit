/**
 * @file Exdc2aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXDC2A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXDC2A exciter model.
      enum class Exdc2aParameters : size_t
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

      /// Buses for the EXDC2A exciter model.
      enum class Exdc2aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXDC2A exciter model.
      enum class Exdc2aSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXDC2A exciter model.
      enum class Exdc2aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exdc2aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Limited voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXDC2A exciter model.
      enum class Exdc2aInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXDC2A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exdc2a
       */
      template <typename real_type, typename index_type>
      using Exdc2aData =
          ComponentData<real_type,
                        index_type,
                        Exdc2aParameters,
                        Exdc2aBuses,
                        Exdc2aSignalInputs,
                        Exdc2aSignalOutputs,
                        Exdc2aMonitorableVariables,
                        Exdc2aInitialValues>;

      /// Type of the manifest of the EXDC2A data
      using Exdc2aManifest = ComponentManifest<Exdc2aParameters,
                                               Exdc2aBuses,
                                               Exdc2aSignalInputs,
                                               Exdc2aSignalOutputs,
                                               Exdc2aMonitorableVariables,
                                               Exdc2aInitialValues>;

      /// Units, symbols and descriptions of the EXDC2A data
      inline constexpr Exdc2aManifest EXDC2A_MANIFEST{
          .class_name     = "Exdc2a",
          .description    = "IEEE type DC2 DC-commutator excitation-system model with a single rate feedback lag",
          .parameters     = {{
              {Exdc2aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exdc2aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exdc2aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exdc2aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exdc2aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exdc2aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Exdc2aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Exdc2aParameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
              {Exdc2aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Exdc2aParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Exdc2aParameters::Tf1, "s", "T_\\mathrm{F1}", "Rate feedback time constant"},
              {Exdc2aParameters::Tf2, "s", "T_\\mathrm{F2}", "Second rate feedback time constant"},
              {Exdc2aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exdc2aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exdc2aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exdc2aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Exdc2aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exdc2aSignalInputs::speed, "Machine speed deviation"},
              {Exdc2aSignalInputs::vref, "Voltage-control reference"},
              {Exdc2aSignalInputs::vs, "Stabilizer input signal"},
              {Exdc2aSignalInputs::vuel, "Under-excitation limiter input"},
              {Exdc2aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exdc2aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exdc2aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exdc2aMonitorableVariables::vr, "p.u.", "Limited voltage-regulator output"},
              {Exdc2aMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Exdc2aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exdc2aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exdc2aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exdc2aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exdc2aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exdc2aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXDC2A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
