/**
 * @file Expic1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXPIC1 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXPIC1 exciter model.
      enum class Expic1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Integral gain of the PI regulator
        Ta1,    ///< \f$T_\mathrm{A1}\f$ Numerator time constant of the PI regulator
        Vr1,    ///< \f$V_\mathrm{R1}^{\max}\f$ Maximum PI regulator output
        Vr2,    ///< \f$V_\mathrm{R2}^{\min}\f$ Minimum PI regulator output
        Ta2,    ///< \f$T_\mathrm{A2}\f$ First denominator time constant of the regulator filter
        Ta3,    ///< \f$T_\mathrm{A3}\f$ Numerator time constant of the regulator filter
        Ta4,    ///< \f$T_\mathrm{A4}\f$ Second denominator time constant of the regulator filter
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum regulator output
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf1,    ///< \f$T_\mathrm{F1}\f$ First rate feedback time constant
        Tf2,    ///< \f$T_\mathrm{F2}\f$ Second rate feedback time constant
        Efdmax, ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum exciter input
        Efdmin, ///< \f$E_\mathrm{fd}^{\min}\f$ Minimum exciter input
        Ke,     ///< \f$K_E\f$ Exciter field resistance line slope margin
        Te,     ///< \f$T_E\f$ Exciter time constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Kp,     ///< \f$K_P\f$ Potential source gain
        Ki,     ///< \f$K_I\f$ Current source gain
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
      };

      /// Buses for the EXPIC1 exciter model.
      enum class Expic1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXPIC1 exciter model.
      enum class Expic1SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        voel, ///< Optional over-excitation limiter input signal ID
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
      };

      /// Signal outputs for the EXPIC1 exciter model.
      enum class Expic1SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Expic1MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        et,  ///< Sensed terminal voltage
        va,  ///< Limited PI regulator output
        vr1, ///< First regulator filter state
        vr,  ///< Limited regulator output
        vf1, ///< First rate feedback state
        vf,  ///< Rate feedback output ($V_F$)
        vb,  ///< Rectified source voltage
        in,  ///< Normalized rectifier current ($s_\mathrm{src} K_C I_\mathrm{fd}/V_\mathrm{src}$)
        fex, ///< Rectifier loading factor
        se,  ///< Exciter saturation contribution
      };

      /// Initial values for the EXPIC1 exciter model.
      enum class Expic1InitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vuel, ///< Under-excitation limiter input
        vs,   ///< Stabilizer input signal
        voel, ///< Over-excitation limiter input
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXPIC1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Expic1
       */
      template <typename real_type, typename index_type>
      using Expic1Data =
          ComponentData<real_type,
                        index_type,
                        Expic1Parameters,
                        Expic1Buses,
                        Expic1SignalInputs,
                        Expic1SignalOutputs,
                        Expic1MonitorableVariables,
                        Expic1InitialValues>;

      /// Type of the manifest of the EXPIC1 data
      using Expic1Manifest = ComponentManifest<Expic1Parameters,
                                               Expic1Buses,
                                               Expic1SignalInputs,
                                               Expic1SignalOutputs,
                                               Expic1MonitorableVariables,
                                               Expic1InitialValues>;

      /// Units, symbols and descriptions of the EXPIC1 data
      inline constexpr Expic1Manifest EXPIC1_MANIFEST{
          .class_name     = "Expic1",
          .description    = "Proportional-integral excitation-system model with a compound source",
          .parameters     = {{
              {Expic1Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Expic1Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Expic1Parameters::Ka, "p.u./s", "K_A", "Integral gain of the PI regulator"},
              {Expic1Parameters::Ta1, "s", "T_\\mathrm{A1}", "Numerator time constant of the PI regulator"},
              {Expic1Parameters::Vr1, "p.u.", "V_\\mathrm{R1}^{\\max}", "Maximum PI regulator output"},
              {Expic1Parameters::Vr2, "p.u.", "V_\\mathrm{R2}^{\\min}", "Minimum PI regulator output"},
              {Expic1Parameters::Ta2, "s", "T_\\mathrm{A2}", "First denominator time constant of the regulator filter"},
              {Expic1Parameters::Ta3, "s", "T_\\mathrm{A3}", "Numerator time constant of the regulator filter"},
              {Expic1Parameters::Ta4, "s", "T_\\mathrm{A4}", "Second denominator time constant of the regulator filter"},
              {Expic1Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Expic1Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Expic1Parameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Expic1Parameters::Tf1, "s", "T_\\mathrm{F1}", "First rate feedback time constant"},
              {Expic1Parameters::Tf2, "s", "T_\\mathrm{F2}", "Second rate feedback time constant"},
              {Expic1Parameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum exciter input"},
              {Expic1Parameters::Efdmin, "p.u.", "E_\\mathrm{fd}^{\\min}", "Minimum exciter input"},
              {Expic1Parameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
              {Expic1Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Expic1Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Expic1Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Expic1Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Expic1Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Expic1Parameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Expic1Parameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Expic1Parameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
          }},
          .buses          = {{
              {Expic1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Expic1SignalInputs::vref, "Voltage-control reference"},
              {Expic1SignalInputs::vuel, "Under-excitation limiter input"},
              {Expic1SignalInputs::vs, "Stabilizer input signal"},
              {Expic1SignalInputs::voel, "Over-excitation limiter input"},
              {Expic1SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Expic1SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Expic1SignalInputs::ifd, "Machine field current"},
          }},
          .outputs        = {{
              {Expic1SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Expic1MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Expic1MonitorableVariables::et, "p.u.", "Sensed terminal voltage"},
              {Expic1MonitorableVariables::va, "p.u.", "Limited PI regulator output"},
              {Expic1MonitorableVariables::vr1, "p.u.", "First regulator filter state"},
              {Expic1MonitorableVariables::vr, "p.u.", "Limited regulator output"},
              {Expic1MonitorableVariables::vf1, "p.u.", "First rate feedback state"},
              {Expic1MonitorableVariables::vf, "p.u.", "Rate feedback output, $V_F$"},
              {Expic1MonitorableVariables::vb, "p.u.", "Rectified source voltage"},
              {Expic1MonitorableVariables::in, "p.u.", "Normalized rectifier current, $s_\\mathrm{src} K_C I_\\mathrm{fd}/V_\\mathrm{src}$"},
              {Expic1MonitorableVariables::fex, "p.u.", "Rectifier loading factor"},
              {Expic1MonitorableVariables::se, "p.u.", "Exciter saturation contribution"},
          }},
          .initial_values = {{
              {Expic1InitialValues::efd, "p.u.", "Field-voltage output"},
              {Expic1InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Expic1InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Expic1InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Expic1InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Expic1InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Expic1InitialValues::ifd, "p.u.", "Machine field current"},
              {Expic1InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXPIC1_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
