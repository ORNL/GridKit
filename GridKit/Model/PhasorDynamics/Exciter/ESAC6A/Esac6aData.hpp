/**
 * @file Esac6aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESAC6A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESAC6A exciter model.
      enum class Esac6aParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ First lead-lag denominator time constant
        Tk,     ///< \f$T_K\f$ First lead-lag numerator time constant
        Tb,     ///< \f$T_B\f$ Second lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Second lead-lag numerator time constant
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum exciter field voltage at rated terminal voltage
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum exciter field voltage at rated terminal voltage
        Te,     ///< \f$T_E\f$ Exciter time constant
        Vfelim, ///< \f$V_\mathrm{FE}^\mathrm{lim}\f$ Exciter field-current limiter reference
        Kh,     ///< \f$K_H\f$ Exciter field-current limiter gain
        Vhmax,  ///< \f$V_H^{\max}\f$ Maximum exciter field-current limiter signal
        Th,     ///< \f$T_H\f$ Field-current limiter denominator time constant
        Tj,     ///< \f$T_J\f$ Field-current limiter numerator time constant
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the ESAC6A exciter model.
      enum class Esac6aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESAC6A exciter model.
      enum class Esac6aSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
      };

      /// Signal outputs for the ESAC6A exciter model.
      enum class Esac6aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esac6aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vc,  ///< Filtered terminal voltage
        va,  ///< Voltage-regulator output
        vr,  ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the ESAC6A exciter model.
      enum class Esac6aInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        ifd,   ///< Machine field current
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        vref,  ///< Voltage-control reference
        ve,    ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for ESAC6A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esac6a
       */
      template <typename real_type, typename index_type>
      using Esac6aData =
          ComponentData<real_type,
                        index_type,
                        Esac6aParameters,
                        Esac6aBuses,
                        Esac6aSignalInputs,
                        Esac6aSignalOutputs,
                        Esac6aMonitorableVariables,
                        Esac6aInitialValues>;

      /// Type of the manifest of the ESAC6A data
      using Esac6aManifest = ComponentManifest<Esac6aParameters,
                                               Esac6aBuses,
                                               Esac6aSignalInputs,
                                               Esac6aSignalOutputs,
                                               Esac6aMonitorableVariables,
                                               Esac6aInitialValues>;

      /// Units, symbols and descriptions of the ESAC6A data
      inline constexpr Esac6aManifest ESAC6A_MANIFEST{
          .class_name     = "Esac6a",
          .description    = "IEEE AC6A alternator-rectifier excitation-system model with a system-supplied regulator",
          .parameters     = {{
              {Esac6aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esac6aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Esac6aParameters::Ta, "s", "T_A", "First lead-lag denominator time constant"},
              {Esac6aParameters::Tk, "s", "T_K", "First lead-lag numerator time constant"},
              {Esac6aParameters::Tb, "s", "T_B", "Second lead-lag denominator time constant"},
              {Esac6aParameters::Tc, "s", "T_C", "Second lead-lag numerator time constant"},
              {Esac6aParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Esac6aParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Esac6aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum exciter field voltage at rated terminal voltage"},
              {Esac6aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum exciter field voltage at rated terminal voltage"},
              {Esac6aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esac6aParameters::Vfelim, "p.u.", "V_\\mathrm{FE}^\\mathrm{lim}", "Exciter field-current limiter reference"},
              {Esac6aParameters::Kh, "p.u.", "K_H", "Exciter field-current limiter gain"},
              {Esac6aParameters::Vhmax, "p.u.", "V_H^{\\max}", "Maximum exciter field-current limiter signal"},
              {Esac6aParameters::Th, "s", "T_H", "Field-current limiter denominator time constant"},
              {Esac6aParameters::Tj, "s", "T_J", "Field-current limiter numerator time constant"},
              {Esac6aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Esac6aParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Esac6aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Esac6aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esac6aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esac6aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esac6aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Esac6aParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Esac6aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esac6aSignalInputs::speed, "Machine speed deviation"},
              {Esac6aSignalInputs::ifd, "Machine field current"},
              {Esac6aSignalInputs::vref, "Voltage-control reference"},
              {Esac6aSignalInputs::vs, "Stabilizer input signal"},
              {Esac6aSignalInputs::vuel, "Under-excitation limiter input"},
          }},
          .outputs        = {{
              {Esac6aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esac6aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esac6aMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Esac6aMonitorableVariables::vc, "p.u.", "Filtered terminal voltage"},
              {Esac6aMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
              {Esac6aMonitorableVariables::vr, "p.u.", "Exciter field voltage"},
              {Esac6aMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Esac6aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esac6aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Esac6aInitialValues::ifd, "p.u.", "Machine field current"},
              {Esac6aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esac6aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esac6aInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Esac6aInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(ESAC6A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
