/**
 * @file Emac1tData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMAC1T exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EMAC1T exciter model.
      enum class Emac1tParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        T4,    ///< \f$T_4\f$ First regulator lead-lag denominator time constant
        T3,    ///< \f$T_3\f$ First regulator lead-lag numerator time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Te,    ///< \f$T_E\f$ Exciter time constant
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
        Kd,    ///< \f$K_D\f$ Demagnetizing factor
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        T6,    ///< \f$T_6\f$ Second regulator lead-lag denominator time constant
        T5,    ///< \f$T_5\f$ Second regulator lead-lag numerator time constant
        T2,    ///< \f$T_2\f$ Sensed-voltage lead-lag denominator time constant
        T1,    ///< \f$T_1\f$ Sensed-voltage lead-lag numerator time constant
        Kfe,   ///< \f$K_\mathrm{FE}\f$ Alternator-voltage rate feedback gain
        Tfe,   ///< \f$T_\mathrm{FE}\f$ Alternator-voltage rate feedback time constant
      };

      /// Buses for the EMAC1T exciter model.
      enum class Emac1tBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EMAC1T exciter model.
      enum class Emac1tSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EMAC1T exciter model.
      enum class Emac1tSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Emac1tMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EMAC1T exciter model.
      enum class Emac1tInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
        ve,   ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for EMAC1T: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Emac1t
       */
      template <typename real_type, typename index_type>
      using Emac1tData =
          ComponentData<real_type,
                        index_type,
                        Emac1tParameters,
                        Emac1tBuses,
                        Emac1tSignalInputs,
                        Emac1tSignalOutputs,
                        Emac1tMonitorableVariables,
                        Emac1tInitialValues>;

      /// Type of the manifest of the EMAC1T data
      using Emac1tManifest = ComponentManifest<Emac1tParameters,
                                               Emac1tBuses,
                                               Emac1tSignalInputs,
                                               Emac1tSignalOutputs,
                                               Emac1tMonitorableVariables,
                                               Emac1tInitialValues>;

      /// Units, symbols and descriptions of the EMAC1T data
      inline constexpr Emac1tManifest EMAC1T_MANIFEST{
          .class_name     = "Emac1t",
          .description    = "Modified IEEE AC1 alternator-rectifier excitation-system model with three lead-lags",
          .parameters     = {{
              {Emac1tParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Emac1tParameters::T4, "s", "T_4", "First regulator lead-lag denominator time constant"},
              {Emac1tParameters::T3, "s", "T_3", "First regulator lead-lag numerator time constant"},
              {Emac1tParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Emac1tParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Emac1tParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Emac1tParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Emac1tParameters::Te, "s", "T_E", "Exciter time constant"},
              {Emac1tParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Emac1tParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Emac1tParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Emac1tParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Emac1tParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Emac1tParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Emac1tParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Emac1tParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Emac1tParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Emac1tParameters::T6, "s", "T_6", "Second regulator lead-lag denominator time constant"},
              {Emac1tParameters::T5, "s", "T_5", "Second regulator lead-lag numerator time constant"},
              {Emac1tParameters::T2, "s", "T_2", "Sensed-voltage lead-lag denominator time constant"},
              {Emac1tParameters::T1, "s", "T_1", "Sensed-voltage lead-lag numerator time constant"},
              {Emac1tParameters::Kfe, "p.u.", "K_\\mathrm{FE}", "Alternator-voltage rate feedback gain"},
              {Emac1tParameters::Tfe, "s", "T_\\mathrm{FE}", "Alternator-voltage rate feedback time constant"},
          }},
          .buses          = {{
              {Emac1tBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Emac1tSignalInputs::ifd, "Machine field current"},
              {Emac1tSignalInputs::vref, "Voltage-control reference"},
              {Emac1tSignalInputs::vs, "Stabilizer input signal"},
              {Emac1tSignalInputs::vuel, "Under-excitation limiter input"},
              {Emac1tSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Emac1tSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Emac1tMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Emac1tMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Emac1tMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Emac1tMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Emac1tInitialValues::efd, "p.u.", "Field-voltage output"},
              {Emac1tInitialValues::ifd, "p.u.", "Machine field current"},
              {Emac1tInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Emac1tInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Emac1tInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Emac1tInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Emac1tInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(EMAC1T_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
