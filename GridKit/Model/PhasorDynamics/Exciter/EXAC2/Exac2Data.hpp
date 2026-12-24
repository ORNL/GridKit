/**
 * @file Exac2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXAC2 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXAC2 exciter model.
      enum class Exac2Parameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,     ///< \f$K_A\f$ Voltage-amplifier gain
        Ta,     ///< \f$T_A\f$ Voltage-amplifier time constant
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum voltage-amplifier output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum voltage-amplifier output
        Kb,     ///< \f$K_B\f$ Exciter field-current controller gain
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum exciter field voltage
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum exciter field voltage
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kl,     ///< \f$K_L\f$ Exciter field-current limiter gain
        Kh,     ///< \f$K_H\f$ Exciter field-current feedback gain
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        VLr,    ///< \f$V_\mathrm{lr}\f$ Exciter field-current limit reference
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the EXAC2 exciter model.
      enum class Exac2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXAC2 exciter model.
      enum class Exac2SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXAC2 exciter model.
      enum class Exac2SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exac2MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vc,  ///< Filtered terminal voltage
        va,  ///< Voltage-amplifier output
        vr,  ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXAC2 exciter model.
      enum class Exac2InitialValues : size_t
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
       * @brief Model data for EXAC2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exac2
       */
      template <typename real_type, typename index_type>
      using Exac2Data =
          ComponentData<real_type,
                        index_type,
                        Exac2Parameters,
                        Exac2Buses,
                        Exac2SignalInputs,
                        Exac2SignalOutputs,
                        Exac2MonitorableVariables,
                        Exac2InitialValues>;

      /// Type of the manifest of the EXAC2 data
      using Exac2Manifest = ComponentManifest<Exac2Parameters,
                                              Exac2Buses,
                                              Exac2SignalInputs,
                                              Exac2SignalOutputs,
                                              Exac2MonitorableVariables,
                                              Exac2InitialValues>;

      /// Units, symbols and descriptions of the EXAC2 data
      inline constexpr Exac2Manifest EXAC2_MANIFEST{
          .class_name     = "Exac2",
          .description    = "IEEE AC2 high-initial-response alternator-rectifier excitation-system model",
          .parameters     = {{
              {Exac2Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exac2Parameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exac2Parameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exac2Parameters::Ka, "p.u.", "K_A", "Voltage-amplifier gain"},
              {Exac2Parameters::Ta, "s", "T_A", "Voltage-amplifier time constant"},
              {Exac2Parameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-amplifier output"},
              {Exac2Parameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-amplifier output"},
              {Exac2Parameters::Kb, "p.u.", "K_B", "Exciter field-current controller gain"},
              {Exac2Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum exciter field voltage"},
              {Exac2Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum exciter field voltage"},
              {Exac2Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Exac2Parameters::Kl, "p.u.", "K_L", "Exciter field-current limiter gain"},
              {Exac2Parameters::Kh, "p.u.", "K_H", "Exciter field-current feedback gain"},
              {Exac2Parameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Exac2Parameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Exac2Parameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exac2Parameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Exac2Parameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Exac2Parameters::VLr, "p.u.", "V_\\mathrm{lr}", "Exciter field-current limit reference"},
              {Exac2Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exac2Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exac2Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exac2Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Exac2Parameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Exac2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exac2SignalInputs::speed, "Machine speed deviation"},
              {Exac2SignalInputs::ifd, "Machine field current"},
              {Exac2SignalInputs::vref, "Voltage-control reference"},
              {Exac2SignalInputs::vs, "Stabilizer input signal"},
              {Exac2SignalInputs::vuel, "Under-excitation limiter input"},
              {Exac2SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exac2SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exac2MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exac2MonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Exac2MonitorableVariables::vc, "p.u.", "Filtered terminal voltage"},
              {Exac2MonitorableVariables::va, "p.u.", "Voltage-amplifier output"},
              {Exac2MonitorableVariables::vr, "p.u.", "Exciter field voltage"},
              {Exac2MonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Exac2InitialValues::efd, "p.u.", "Field-voltage output"},
              {Exac2InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exac2InitialValues::ifd, "p.u.", "Machine field current"},
              {Exac2InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exac2InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exac2InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exac2InitialValues::vref, "p.u.", "Voltage-control reference"},
              {Exac2InitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(EXAC2_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
