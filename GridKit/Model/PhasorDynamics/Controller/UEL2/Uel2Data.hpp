/**
 * @file Uel2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the UEL2 limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the UEL2 limiter model.
      enum class Uel2Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        K1,     ///< \f$K_1\f$ Voltage exponent of the active power
        K2,     ///< \f$K_2\f$ Voltage exponent of the reactive-power limit
        Qquad,  ///< \f$I_\mathrm{quad}\f$ Characteristic for negative active power
        Tuv,    ///< \f$T_\mathrm{UV}\f$ Voltage filter time constant
        Tup,    ///< \f$T_\mathrm{UP}\f$ Active-power filter time constant
        Tuq,    ///< \f$T_\mathrm{UQ}\f$ Reactive-power filter time constant
        Kui,    ///< \f$K_\mathrm{UI}\f$ Integral gain
        Kul,    ///< \f$K_\mathrm{UL}\f$ Proportional gain
        Vuimax, ///< \f$V_\mathrm{UI}^{\max}\f$ Maximum PI controller output
        Vuimin, ///< \f$V_\mathrm{UI}^{\min}\f$ Minimum PI controller output
        Kuf,    ///< \f$K_\mathrm{UF}\f$ Excitation-system stabilizer gain
        Kfb,    ///< \f$K_\mathrm{FB}\f$ Regulator feedback gain
        TuL,    ///< \f$T_\mathrm{UL}\f$ Regulator feedback time constant
        Tu1,    ///< \f$T_\mathrm{U1}\f$ First lead time constant
        Tu2,    ///< \f$T_\mathrm{U2}\f$ First lag time constant
        Tu3,    ///< \f$T_\mathrm{U3}\f$ Second lead time constant
        Tu4,    ///< \f$T_\mathrm{U4}\f$ Second lag time constant
        P0,     ///< \f$P_{0}\f$ Active power of point 0
        Q0,     ///< \f$Q_{0}\f$ Reactive power of point 0
        P1,     ///< \f$P_{1}\f$ Active power of point 1
        Q1,     ///< \f$Q_{1}\f$ Reactive power of point 1
        P2,     ///< \f$P_{2}\f$ Active power of point 2
        Q2,     ///< \f$Q_{2}\f$ Reactive power of point 2
        P3,     ///< \f$P_{3}\f$ Active power of point 3
        Q3,     ///< \f$Q_{3}\f$ Reactive power of point 3
        P4,     ///< \f$P_{4}\f$ Active power of point 4
        Q4,     ///< \f$Q_{4}\f$ Reactive power of point 4
        P5,     ///< \f$P_{5}\f$ Active power of point 5
        Q5,     ///< \f$Q_{5}\f$ Reactive power of point 5
        P6,     ///< \f$P_{6}\f$ Active power of point 6
        Q6,     ///< \f$Q_{6}\f$ Reactive power of point 6
        P7,     ///< \f$P_{7}\f$ Active power of point 7
        Q7,     ///< \f$Q_{7}\f$ Reactive power of point 7
        P8,     ///< \f$P_{8}\f$ Active power of point 8
        Q8,     ///< \f$Q_{8}\f$ Reactive power of point 8
        P9,     ///< \f$P_{9}\f$ Active power of point 9
        Q9,     ///< \f$Q_{9}\f$ Reactive power of point 9
        P10,    ///< \f$P_{10}\f$ Active power of point 10
        Q10,    ///< \f$Q_{10}\f$ Reactive power of point 10
        VULmax, ///< \f$V_\mathrm{UL}^{\max}\f$ Maximum limiter output
        VULmin, ///< \f$V_\mathrm{UL}^{\min}\f$ Minimum limiter output
      };

      /// Buses for the UEL2 limiter model.
      enum class Uel2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the UEL2 limiter model.
      enum class Uel2SignalInputs : size_t
      {
        ir,  ///< Required machine terminal current, real component signal ID
        ii,  ///< Required machine terminal current, imaginary component signal ID
        vf,  ///< Optional excitation-system stabilizer signal signal ID
        vfb, ///< Optional regulator feedback signal signal ID
      };

      /// Signal outputs for the UEL2 limiter model.
      enum class Uel2SignalOutputs : size_t
      {
        vuel, ///< Required under-excitation limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Uel2MonitorableVariables : size_t
      {
        vuel, ///< Limiter output
        eu,   ///< Limiter error
        vui,  ///< Limited PI controller output
      };

      /// Initial values for the UEL2 limiter model.
      enum class Uel2InitialValues : size_t
      {
        vuel, ///< Under-excitation limiter output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        vf,   ///< Excitation-system stabilizer signal
        vfb,  ///< Regulator feedback signal
      };

      /**
       * @brief Model data for UEL2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Uel2
       */
      template <typename real_type, typename index_type>
      using Uel2Data =
          ComponentData<real_type,
                        index_type,
                        Uel2Parameters,
                        Uel2Buses,
                        Uel2SignalInputs,
                        Uel2SignalOutputs,
                        Uel2MonitorableVariables,
                        Uel2InitialValues>;

      /// Type of the manifest of the UEL2 data
      using Uel2Manifest = ComponentManifest<Uel2Parameters,
                                             Uel2Buses,
                                             Uel2SignalInputs,
                                             Uel2SignalOutputs,
                                             Uel2MonitorableVariables,
                                             Uel2InitialValues>;

      /// Units, symbols and descriptions of the UEL2 data
      inline constexpr Uel2Manifest UEL2_MANIFEST{
          .class_name     = "Uel2",
          .description    = "IEEE UEL2 under-excitation limiter model with a multi-segment characteristic",
          .parameters     = {{
              {Uel2Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Uel2Parameters::K1, "integer", "K_1", "Voltage exponent of the active power"},
              {Uel2Parameters::K2, "integer", "K_2", "Voltage exponent of the reactive-power limit"},
              {Uel2Parameters::Qquad, "integer", "I_\\mathrm{quad}", "Characteristic for negative active power"},
              {Uel2Parameters::Tuv, "s", "T_\\mathrm{UV}", "Voltage filter time constant"},
              {Uel2Parameters::Tup, "s", "T_\\mathrm{UP}", "Active-power filter time constant"},
              {Uel2Parameters::Tuq, "s", "T_\\mathrm{UQ}", "Reactive-power filter time constant"},
              {Uel2Parameters::Kui, "p.u./s", "K_\\mathrm{UI}", "Integral gain"},
              {Uel2Parameters::Kul, "p.u.", "K_\\mathrm{UL}", "Proportional gain"},
              {Uel2Parameters::Vuimax, "p.u.", "V_\\mathrm{UI}^{\\max}", "Maximum PI controller output"},
              {Uel2Parameters::Vuimin, "p.u.", "V_\\mathrm{UI}^{\\min}", "Minimum PI controller output"},
              {Uel2Parameters::Kuf, "p.u.", "K_\\mathrm{UF}", "Excitation-system stabilizer gain"},
              {Uel2Parameters::Kfb, "p.u.", "K_\\mathrm{FB}", "Regulator feedback gain"},
              {Uel2Parameters::TuL, "s", "T_\\mathrm{UL}", "Regulator feedback time constant"},
              {Uel2Parameters::Tu1, "s", "T_\\mathrm{U1}", "First lead time constant"},
              {Uel2Parameters::Tu2, "s", "T_\\mathrm{U2}", "First lag time constant"},
              {Uel2Parameters::Tu3, "s", "T_\\mathrm{U3}", "Second lead time constant"},
              {Uel2Parameters::Tu4, "s", "T_\\mathrm{U4}", "Second lag time constant"},
              {Uel2Parameters::P0, "p.u.", "P_{0}", "Active power of point 0"},
              {Uel2Parameters::Q0, "p.u.", "Q_{0}", "Reactive power of point 0"},
              {Uel2Parameters::P1, "p.u.", "P_{1}", "Active power of point 1"},
              {Uel2Parameters::Q1, "p.u.", "Q_{1}", "Reactive power of point 1"},
              {Uel2Parameters::P2, "p.u.", "P_{2}", "Active power of point 2"},
              {Uel2Parameters::Q2, "p.u.", "Q_{2}", "Reactive power of point 2"},
              {Uel2Parameters::P3, "p.u.", "P_{3}", "Active power of point 3"},
              {Uel2Parameters::Q3, "p.u.", "Q_{3}", "Reactive power of point 3"},
              {Uel2Parameters::P4, "p.u.", "P_{4}", "Active power of point 4"},
              {Uel2Parameters::Q4, "p.u.", "Q_{4}", "Reactive power of point 4"},
              {Uel2Parameters::P5, "p.u.", "P_{5}", "Active power of point 5"},
              {Uel2Parameters::Q5, "p.u.", "Q_{5}", "Reactive power of point 5"},
              {Uel2Parameters::P6, "p.u.", "P_{6}", "Active power of point 6"},
              {Uel2Parameters::Q6, "p.u.", "Q_{6}", "Reactive power of point 6"},
              {Uel2Parameters::P7, "p.u.", "P_{7}", "Active power of point 7"},
              {Uel2Parameters::Q7, "p.u.", "Q_{7}", "Reactive power of point 7"},
              {Uel2Parameters::P8, "p.u.", "P_{8}", "Active power of point 8"},
              {Uel2Parameters::Q8, "p.u.", "Q_{8}", "Reactive power of point 8"},
              {Uel2Parameters::P9, "p.u.", "P_{9}", "Active power of point 9"},
              {Uel2Parameters::Q9, "p.u.", "Q_{9}", "Reactive power of point 9"},
              {Uel2Parameters::P10, "p.u.", "P_{10}", "Active power of point 10"},
              {Uel2Parameters::Q10, "p.u.", "Q_{10}", "Reactive power of point 10"},
              {Uel2Parameters::VULmax, "p.u.", "V_\\mathrm{UL}^{\\max}", "Maximum limiter output"},
              {Uel2Parameters::VULmin, "p.u.", "V_\\mathrm{UL}^{\\min}", "Minimum limiter output"},
          }},
          .buses          = {{
              {Uel2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Uel2SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Uel2SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Uel2SignalInputs::vf, "Excitation-system stabilizer signal"},
              {Uel2SignalInputs::vfb, "Regulator feedback signal"},
          }},
          .outputs        = {{
              {Uel2SignalOutputs::vuel, "Under-excitation limiter output"},
          }},
          .monitors       = {{
              {Uel2MonitorableVariables::vuel, "p.u.", "Limiter output"},
              {Uel2MonitorableVariables::eu, "p.u.", "Limiter error"},
              {Uel2MonitorableVariables::vui, "p.u.", "Limited PI controller output"},
          }},
          .initial_values = {{
              {Uel2InitialValues::vuel, "p.u.", "Under-excitation limiter output"},
              {Uel2InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Uel2InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Uel2InitialValues::vf, "p.u.", "Excitation-system stabilizer signal"},
              {Uel2InitialValues::vfb, "p.u.", "Regulator feedback signal"},
          }},
      };

      static_assert(UEL2_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
