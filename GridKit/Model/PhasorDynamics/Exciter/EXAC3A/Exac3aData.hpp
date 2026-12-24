/**
 * @file Exac3aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXAC3A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXAC3A exciter model.
      enum class Exac3aParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        VaMax, ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin, ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Te,    ///< \f$T_E\f$ Exciter time constant
        Klv,   ///< \f$K_\mathrm{LV}\f$ Minimum field-voltage limiter gain
        Kr,    ///< \f$K_R\f$ Field-voltage feedback gain
        Kf,    ///< \f$K_F\f$ Rate feedback gain below the break level
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
        Kn,    ///< \f$K_N\f$ Rate feedback gain above the break level
        Efdn,  ///< \f$E_\mathrm{fdn}\f$ Rate feedback break level
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
        Kd,    ///< \f$K_D\f$ Demagnetizing factor
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
        Vlv,   ///< \f$V_\mathrm{LV}\f$ Minimum field voltage
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Kl1,   ///< \f$K_{L1}\f$ Field-current limit terminal-voltage gain
        Kfa,   ///< \f$K_{FA}\f$ Field-current limit feedback gain
      };

      /// Buses for the EXAC3A exciter model.
      enum class Exac3aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXAC3A exciter model.
      enum class Exac3aSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXAC3A exciter model.
      enum class Exac3aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exac3aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXAC3A exciter model.
      enum class Exac3aInitialValues : size_t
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
       * @brief Model data for EXAC3A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exac3a
       */
      template <typename real_type, typename index_type>
      using Exac3aData =
          ComponentData<real_type,
                        index_type,
                        Exac3aParameters,
                        Exac3aBuses,
                        Exac3aSignalInputs,
                        Exac3aSignalOutputs,
                        Exac3aMonitorableVariables,
                        Exac3aInitialValues>;

      /// Type of the manifest of the EXAC3A data
      using Exac3aManifest = ComponentManifest<Exac3aParameters,
                                               Exac3aBuses,
                                               Exac3aSignalInputs,
                                               Exac3aSignalOutputs,
                                               Exac3aMonitorableVariables,
                                               Exac3aInitialValues>;

      /// Units, symbols and descriptions of the EXAC3A data
      inline constexpr Exac3aManifest EXAC3A_MANIFEST{
          .class_name     = "Exac3a",
          .description    = "IEEE type AC3 excitation-system model with a voltage-dependent field-current limit",
          .parameters     = {{
              {Exac3aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exac3aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exac3aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exac3aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exac3aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exac3aParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Exac3aParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Exac3aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Exac3aParameters::Klv, "p.u.", "K_\\mathrm{LV}", "Minimum field-voltage limiter gain"},
              {Exac3aParameters::Kr, "p.u.", "K_R", "Field-voltage feedback gain"},
              {Exac3aParameters::Kf, "p.u.", "K_F", "Rate feedback gain below the break level"},
              {Exac3aParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Exac3aParameters::Kn, "p.u.", "K_N", "Rate feedback gain above the break level"},
              {Exac3aParameters::Efdn, "p.u.", "E_\\mathrm{fdn}", "Rate feedback break level"},
              {Exac3aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exac3aParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Exac3aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Exac3aParameters::Vlv, "p.u.", "V_\\mathrm{LV}", "Minimum field voltage"},
              {Exac3aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exac3aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exac3aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exac3aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Exac3aParameters::Kl1, "p.u.", "K_{L1}", "Field-current limit terminal-voltage gain"},
              {Exac3aParameters::Kfa, "p.u.", "K_{FA}", "Field-current limit feedback gain"},
          }},
          .buses          = {{
              {Exac3aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exac3aSignalInputs::speed, "Machine speed deviation"},
              {Exac3aSignalInputs::ifd, "Machine field current"},
              {Exac3aSignalInputs::vref, "Voltage-control reference"},
              {Exac3aSignalInputs::vs, "Stabilizer input signal"},
              {Exac3aSignalInputs::vuel, "Under-excitation limiter input"},
              {Exac3aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exac3aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exac3aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exac3aMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Exac3aMonitorableVariables::vr, "p.u.", "Exciter field voltage"},
              {Exac3aMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Exac3aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exac3aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exac3aInitialValues::ifd, "p.u.", "Machine field current"},
              {Exac3aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exac3aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exac3aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exac3aInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Exac3aInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(EXAC3A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
