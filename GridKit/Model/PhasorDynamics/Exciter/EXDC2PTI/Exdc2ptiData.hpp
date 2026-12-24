/**
 * @file Exdc2ptiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXDC2PTI exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXDC2PTI exciter model.
      enum class Exdc2ptiParameters : size_t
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

      /// Buses for the EXDC2PTI exciter model.
      enum class Exdc2ptiBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXDC2PTI exciter model.
      enum class Exdc2ptiSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXDC2PTI exciter model.
      enum class Exdc2ptiSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exdc2ptiMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Limited voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXDC2PTI exciter model.
      enum class Exdc2ptiInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXDC2PTI: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exdc2pti
       */
      template <typename real_type, typename index_type>
      using Exdc2ptiData =
          ComponentData<real_type,
                        index_type,
                        Exdc2ptiParameters,
                        Exdc2ptiBuses,
                        Exdc2ptiSignalInputs,
                        Exdc2ptiSignalOutputs,
                        Exdc2ptiMonitorableVariables,
                        Exdc2ptiInitialValues>;

      /// Type of the manifest of the EXDC2PTI data
      using Exdc2ptiManifest = ComponentManifest<Exdc2ptiParameters,
                                                 Exdc2ptiBuses,
                                                 Exdc2ptiSignalInputs,
                                                 Exdc2ptiSignalOutputs,
                                                 Exdc2ptiMonitorableVariables,
                                                 Exdc2ptiInitialValues>;

      /// Units, symbols and descriptions of the EXDC2PTI data
      inline constexpr Exdc2ptiManifest EXDC2PTI_MANIFEST{
          .class_name     = "Exdc2pti",
          .description    = "PSS/E form of the IEEE type DC2 DC-commutator excitation-system model",
          .parameters     = {{
              {Exdc2ptiParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exdc2ptiParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exdc2ptiParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exdc2ptiParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exdc2ptiParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exdc2ptiParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Exdc2ptiParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Exdc2ptiParameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
              {Exdc2ptiParameters::Te, "s", "T_E", "Exciter time constant"},
              {Exdc2ptiParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Exdc2ptiParameters::Tf1, "s", "T_\\mathrm{F1}", "Rate feedback time constant"},
              {Exdc2ptiParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exdc2ptiParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exdc2ptiParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exdc2ptiParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Exdc2ptiBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exdc2ptiSignalInputs::speed, "Machine speed deviation"},
              {Exdc2ptiSignalInputs::vref, "Voltage-control reference"},
              {Exdc2ptiSignalInputs::vs, "Stabilizer input signal"},
              {Exdc2ptiSignalInputs::vuel, "Under-excitation limiter input"},
              {Exdc2ptiSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exdc2ptiSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exdc2ptiMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exdc2ptiMonitorableVariables::vr, "p.u.", "Limited voltage-regulator output"},
              {Exdc2ptiMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Exdc2ptiInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exdc2ptiInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exdc2ptiInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exdc2ptiInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exdc2ptiInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exdc2ptiInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXDC2PTI_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
