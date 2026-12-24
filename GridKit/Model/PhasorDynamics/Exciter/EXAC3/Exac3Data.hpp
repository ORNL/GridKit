/**
 * @file Exac3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXAC3 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXAC3 exciter model.
      enum class Exac3Parameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Te,     ///< \f$T_E\f$ Exciter time constant
        Klv,    ///< \f$K_\mathrm{LV}\f$ Minimum field-voltage limiter gain
        Kr,     ///< \f$K_R\f$ Field-voltage feedback gain
        Kf,     ///< \f$K_F\f$ Rate feedback gain below the break level
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Kn,     ///< \f$K_N\f$ Rate feedback gain above the break level
        Efdn,   ///< \f$E_\mathrm{fdn}\f$ Rate feedback break level
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Vlv,    ///< \f$V_\mathrm{LV}\f$ Minimum field voltage
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Vfemax, ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the EXAC3 exciter model.
      enum class Exac3Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXAC3 exciter model.
      enum class Exac3SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXAC3 exciter model.
      enum class Exac3SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exac3MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXAC3 exciter model.
      enum class Exac3InitialValues : size_t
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
       * @brief Model data for EXAC3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exac3
       */
      template <typename real_type, typename index_type>
      using Exac3Data =
          ComponentData<real_type,
                        index_type,
                        Exac3Parameters,
                        Exac3Buses,
                        Exac3SignalInputs,
                        Exac3SignalOutputs,
                        Exac3MonitorableVariables,
                        Exac3InitialValues>;

      /// Type of the manifest of the EXAC3 data
      using Exac3Manifest = ComponentManifest<Exac3Parameters,
                                              Exac3Buses,
                                              Exac3SignalInputs,
                                              Exac3SignalOutputs,
                                              Exac3MonitorableVariables,
                                              Exac3InitialValues>;

      /// Units, symbols and descriptions of the EXAC3 data
      inline constexpr Exac3Manifest EXAC3_MANIFEST{
          .class_name     = "Exac3",
          .description    = "IEEE type AC3 self-excited alternator-rectifier excitation-system model",
          .parameters     = {{
              {Exac3Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exac3Parameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exac3Parameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exac3Parameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exac3Parameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exac3Parameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Exac3Parameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Exac3Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Exac3Parameters::Klv, "p.u.", "K_\\mathrm{LV}", "Minimum field-voltage limiter gain"},
              {Exac3Parameters::Kr, "p.u.", "K_R", "Field-voltage feedback gain"},
              {Exac3Parameters::Kf, "p.u.", "K_F", "Rate feedback gain below the break level"},
              {Exac3Parameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Exac3Parameters::Kn, "p.u.", "K_N", "Rate feedback gain above the break level"},
              {Exac3Parameters::Efdn, "p.u.", "E_\\mathrm{fdn}", "Rate feedback break level"},
              {Exac3Parameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exac3Parameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Exac3Parameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Exac3Parameters::Vlv, "p.u.", "V_\\mathrm{LV}", "Minimum field voltage"},
              {Exac3Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exac3Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exac3Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exac3Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Exac3Parameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Exac3Parameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Exac3Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exac3SignalInputs::speed, "Machine speed deviation"},
              {Exac3SignalInputs::ifd, "Machine field current"},
              {Exac3SignalInputs::vref, "Voltage-control reference"},
              {Exac3SignalInputs::vs, "Stabilizer input signal"},
              {Exac3SignalInputs::vuel, "Under-excitation limiter input"},
              {Exac3SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exac3SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exac3MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exac3MonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Exac3MonitorableVariables::vr, "p.u.", "Exciter field voltage"},
              {Exac3MonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Exac3InitialValues::efd, "p.u.", "Field-voltage output"},
              {Exac3InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exac3InitialValues::ifd, "p.u.", "Machine field current"},
              {Exac3InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exac3InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exac3InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exac3InitialValues::vref, "p.u.", "Voltage-control reference"},
              {Exac3InitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(EXAC3_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
