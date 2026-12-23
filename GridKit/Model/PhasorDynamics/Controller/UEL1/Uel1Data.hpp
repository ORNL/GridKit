/**
 * @file Uel1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the UEL1 limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the UEL1 limiter model.
      enum class Uel1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        Kur,    ///< \f$K_\mathrm{UR}\f$ Radius setting
        Kuc,    ///< \f$K_\mathrm{UC}\f$ Center setting
        Kuf,    ///< \f$K_\mathrm{UF}\f$ Excitation-system stabilizer gain
        Vurmax, ///< \f$V_\mathrm{UR}^{\max}\f$ Maximum radius signal
        Vucmax, ///< \f$V_\mathrm{UC}^{\max}\f$ Maximum center signal
        Kui,    ///< \f$K_\mathrm{UI}\f$ Integral gain
        Kul,    ///< \f$K_\mathrm{UL}\f$ Proportional gain
        Vuimax, ///< \f$V_\mathrm{UI}^{\max}\f$ Maximum PI controller output
        Vuimin, ///< \f$V_\mathrm{UI}^{\min}\f$ Minimum PI controller output
        Tu1,    ///< \f$T_\mathrm{U1}\f$ First lead time constant
        Tu2,    ///< \f$T_\mathrm{U2}\f$ First lag time constant
        Tu3,    ///< \f$T_\mathrm{U3}\f$ Second lead time constant
        Tu4,    ///< \f$T_\mathrm{U4}\f$ Second lag time constant
        Vulmax, ///< \f$V_\mathrm{UL}^{\max}\f$ Maximum limiter output
        Vulmin, ///< \f$V_\mathrm{UL}^{\min}\f$ Minimum limiter output
      };

      /// Buses for the UEL1 limiter model.
      enum class Uel1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the UEL1 limiter model.
      enum class Uel1SignalInputs : size_t
      {
        ir, ///< Required machine terminal current, real component signal ID
        ii, ///< Required machine terminal current, imaginary component signal ID
        vf, ///< Optional excitation-system stabilizer signal signal ID
      };

      /// Signal outputs for the UEL1 limiter model.
      enum class Uel1SignalOutputs : size_t
      {
        vuel, ///< Required under-excitation limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Uel1MonitorableVariables : size_t
      {
        vuel, ///< Limiter output
        eu,   ///< Limiter error
        vui,  ///< Limited PI controller output
      };

      /// Initial values for the UEL1 limiter model.
      enum class Uel1InitialValues : size_t
      {
        vuel, ///< Under-excitation limiter output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        vf,   ///< Excitation-system stabilizer signal
      };

      /**
       * @brief Model data for UEL1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Uel1
       */
      template <typename real_type, typename index_type>
      using Uel1Data =
          ComponentData<real_type,
                        index_type,
                        Uel1Parameters,
                        Uel1Buses,
                        Uel1SignalInputs,
                        Uel1SignalOutputs,
                        Uel1MonitorableVariables,
                        Uel1InitialValues>;

      /// Type of the manifest of the UEL1 data
      using Uel1Manifest = ComponentManifest<Uel1Parameters,
                                             Uel1Buses,
                                             Uel1SignalInputs,
                                             Uel1SignalOutputs,
                                             Uel1MonitorableVariables,
                                             Uel1InitialValues>;

      /// Units, symbols and descriptions of the UEL1 data
      inline constexpr Uel1Manifest UEL1_MANIFEST{
          .class_name     = "Uel1",
          .description    = "IEEE UEL1 circular-characteristic under-excitation limiter model",
          .parameters     = {{
              {Uel1Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Uel1Parameters::Kur, "p.u.", "K_\\mathrm{UR}", "Radius setting"},
              {Uel1Parameters::Kuc, "p.u.", "K_\\mathrm{UC}", "Center setting"},
              {Uel1Parameters::Kuf, "p.u.", "K_\\mathrm{UF}", "Excitation-system stabilizer gain"},
              {Uel1Parameters::Vurmax, "p.u.", "V_\\mathrm{UR}^{\\max}", "Maximum radius signal"},
              {Uel1Parameters::Vucmax, "p.u.", "V_\\mathrm{UC}^{\\max}", "Maximum center signal"},
              {Uel1Parameters::Kui, "p.u./s", "K_\\mathrm{UI}", "Integral gain"},
              {Uel1Parameters::Kul, "p.u.", "K_\\mathrm{UL}", "Proportional gain"},
              {Uel1Parameters::Vuimax, "p.u.", "V_\\mathrm{UI}^{\\max}", "Maximum PI controller output"},
              {Uel1Parameters::Vuimin, "p.u.", "V_\\mathrm{UI}^{\\min}", "Minimum PI controller output"},
              {Uel1Parameters::Tu1, "s", "T_\\mathrm{U1}", "First lead time constant"},
              {Uel1Parameters::Tu2, "s", "T_\\mathrm{U2}", "First lag time constant"},
              {Uel1Parameters::Tu3, "s", "T_\\mathrm{U3}", "Second lead time constant"},
              {Uel1Parameters::Tu4, "s", "T_\\mathrm{U4}", "Second lag time constant"},
              {Uel1Parameters::Vulmax, "p.u.", "V_\\mathrm{UL}^{\\max}", "Maximum limiter output"},
              {Uel1Parameters::Vulmin, "p.u.", "V_\\mathrm{UL}^{\\min}", "Minimum limiter output"},
          }},
          .buses          = {{
              {Uel1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Uel1SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Uel1SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Uel1SignalInputs::vf, "Excitation-system stabilizer signal"},
          }},
          .outputs        = {{
              {Uel1SignalOutputs::vuel, "Under-excitation limiter output"},
          }},
          .monitors       = {{
              {Uel1MonitorableVariables::vuel, "p.u.", "Limiter output"},
              {Uel1MonitorableVariables::eu, "p.u.", "Limiter error"},
              {Uel1MonitorableVariables::vui, "p.u.", "Limited PI controller output"},
          }},
          .initial_values = {{
              {Uel1InitialValues::vuel, "p.u.", "Under-excitation limiter output"},
              {Uel1InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Uel1InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Uel1InitialValues::vf, "p.u.", "Excitation-system stabilizer signal"},
          }},
      };

      static_assert(UEL1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
