/**
 * @file Exac1aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXAC1A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXAC1A exciter model.
      enum class Exac1aParameters : size_t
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

      /// Buses for the EXAC1A exciter model.
      enum class Exac1aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXAC1A exciter model.
      enum class Exac1aSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXAC1A exciter model.
      enum class Exac1aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exac1aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXAC1A exciter model.
      enum class Exac1aInitialValues : size_t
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
       * @brief Model data for EXAC1A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exac1a
       */
      template <typename real_type, typename index_type>
      using Exac1aData =
          ComponentData<real_type,
                        index_type,
                        Exac1aParameters,
                        Exac1aBuses,
                        Exac1aSignalInputs,
                        Exac1aSignalOutputs,
                        Exac1aMonitorableVariables,
                        Exac1aInitialValues>;

      /// Type of the manifest of the EXAC1A data
      using Exac1aManifest = ComponentManifest<Exac1aParameters,
                                               Exac1aBuses,
                                               Exac1aSignalInputs,
                                               Exac1aSignalOutputs,
                                               Exac1aMonitorableVariables,
                                               Exac1aInitialValues>;

      /// Units, symbols and descriptions of the EXAC1A data
      inline constexpr Exac1aManifest EXAC1A_MANIFEST{
          .class_name     = "Exac1a",
          .description    = "Modified IEEE type AC1 alternator-rectifier excitation-system model",
          .parameters     = {{
              {Exac1aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exac1aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exac1aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exac1aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exac1aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exac1aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Exac1aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Exac1aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Exac1aParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Exac1aParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Exac1aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exac1aParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Exac1aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Exac1aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exac1aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exac1aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exac1aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Exac1aParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Exac1aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exac1aSignalInputs::speed, "Machine speed deviation"},
              {Exac1aSignalInputs::ifd, "Machine field current"},
              {Exac1aSignalInputs::vref, "Voltage-control reference"},
              {Exac1aSignalInputs::vs, "Stabilizer input signal"},
              {Exac1aSignalInputs::vuel, "Under-excitation limiter input"},
              {Exac1aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exac1aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exac1aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exac1aMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Exac1aMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Exac1aMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Exac1aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exac1aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exac1aInitialValues::ifd, "p.u.", "Machine field current"},
              {Exac1aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exac1aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exac1aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exac1aInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Exac1aInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(EXAC1A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
