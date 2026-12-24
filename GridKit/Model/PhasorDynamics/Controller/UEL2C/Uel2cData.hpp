/**
 * @file Uel2cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the UEL2C limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the UEL2C limiter model.
      enum class Uel2cParameters : size_t
      {
        mva,      ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tup,      ///< \f$T_\mathrm{UP}\f$ Active-power filter time constant
        Tuq,      ///< \f$T_\mathrm{UQ}\f$ Reactive-power filter time constant
        Tuv,      ///< \f$T_\mathrm{UV}\f$ Voltage filter time constant
        Vbias,    ///< \f$V_\mathrm{bias}\f$ Voltage bias
        K1,       ///< \f$K_1\f$ Voltage exponent of the active power
        K2,       ///< \f$K_2\f$ Voltage exponent of the reactive-power limit
        Kuf,      ///< \f$K_\mathrm{UF}\f$ Excitation-system stabilizer gain
        TQref,    ///< \f$T_{Q\mathrm{ref}}\f$ Reactive-power reference time constant
        Kfix,     ///< \f$K_\mathrm{fix}\f$ Fixed gain reduction factor
        Tadj,     ///< \f$T_\mathrm{adj}\f$ Adjustable gain reduction time constant
        SW1,      ///< \f$I_\mathrm{SW1}\f$ Gain reduction selector
        Kui,      ///< \f$K_\mathrm{UI}\f$ Integral gain
        Kul,      ///< \f$K_\mathrm{UL}\f$ Proportional gain
        Vuimax,   ///< \f$V_\mathrm{UI}^{\max}\f$ Maximum PI controller output
        Vuimin,   ///< \f$V_\mathrm{UI}^{\min}\f$ Minimum PI controller output
        Tu1,      ///< \f$T_\mathrm{U1}\f$ First lead time constant
        Tu2,      ///< \f$T_\mathrm{U2}\f$ First lag time constant
        Tu3,      ///< \f$T_\mathrm{U3}\f$ Second lead time constant
        Tu4,      ///< \f$T_\mathrm{U4}\f$ Second lag time constant
        VUELmax1, ///< \f$V_{\mathrm{UEL}1}^{\max}\f$ Maximum limiter output
        VUELmin1, ///< \f$V_{\mathrm{UEL}1}^{\min}\f$ Minimum limiter output
        VUELmax2, ///< \f$V_{\mathrm{UEL}2}^{\max}\f$ Maximum output of the first lead-lag
        VUELmin2, ///< \f$V_{\mathrm{UEL}2}^{\min}\f$ Minimum output of the first lead-lag
        Kfb,      ///< \f$K_\mathrm{FB}\f$ Regulator feedback gain
        TuL,      ///< \f$T_\mathrm{UL}\f$ Regulator feedback time constant
        Xq,       ///< \f$X_q\f$ Quadrature-axis synchronous reactance
        P0,       ///< \f$P_{0}\f$ Active power of point 0
        Q0,       ///< \f$Q_{0}\f$ Reactive power of point 0
        P1,       ///< \f$P_{1}\f$ Active power of point 1
        Q1,       ///< \f$Q_{1}\f$ Reactive power of point 1
        P2,       ///< \f$P_{2}\f$ Active power of point 2
        Q2,       ///< \f$Q_{2}\f$ Reactive power of point 2
        P3,       ///< \f$P_{3}\f$ Active power of point 3
        Q3,       ///< \f$Q_{3}\f$ Reactive power of point 3
        P4,       ///< \f$P_{4}\f$ Active power of point 4
        Q4,       ///< \f$Q_{4}\f$ Reactive power of point 4
        P5,       ///< \f$P_{5}\f$ Active power of point 5
        Q5,       ///< \f$Q_{5}\f$ Reactive power of point 5
        P6,       ///< \f$P_{6}\f$ Active power of point 6
        Q6,       ///< \f$Q_{6}\f$ Reactive power of point 6
        P7,       ///< \f$P_{7}\f$ Active power of point 7
        Q7,       ///< \f$Q_{7}\f$ Reactive power of point 7
        P8,       ///< \f$P_{8}\f$ Active power of point 8
        Q8,       ///< \f$Q_{8}\f$ Reactive power of point 8
        P9,       ///< \f$P_{9}\f$ Active power of point 9
        Q9,       ///< \f$Q_{9}\f$ Reactive power of point 9
      };

      /// Buses for the UEL2C limiter model.
      enum class Uel2cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the UEL2C limiter model.
      enum class Uel2cSignalInputs : size_t
      {
        ir,  ///< Required machine terminal current, real component signal ID
        ii,  ///< Required machine terminal current, imaginary component signal ID
        vf,  ///< Optional excitation-system stabilizer signal signal ID
        vfb, ///< Optional regulator feedback signal signal ID
      };

      /// Signal outputs for the UEL2C limiter model.
      enum class Uel2cSignalOutputs : size_t
      {
        vuel, ///< Required under-excitation limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Uel2cMonitorableVariables : size_t
      {
        vuel, ///< Limiter output
        eu,   ///< Limiter error
        vui,  ///< Limited PI controller output
      };

      /// Initial values for the UEL2C limiter model.
      enum class Uel2cInitialValues : size_t
      {
        vuel, ///< Under-excitation limiter output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        vf,   ///< Excitation-system stabilizer signal
        vfb,  ///< Regulator feedback signal
      };

      /**
       * @brief Model data for UEL2C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Uel2c
       */
      template <typename real_type, typename index_type>
      using Uel2cData =
          ComponentData<real_type,
                        index_type,
                        Uel2cParameters,
                        Uel2cBuses,
                        Uel2cSignalInputs,
                        Uel2cSignalOutputs,
                        Uel2cMonitorableVariables,
                        Uel2cInitialValues>;

      /// Type of the manifest of the UEL2C data
      using Uel2cManifest = ComponentManifest<Uel2cParameters,
                                              Uel2cBuses,
                                              Uel2cSignalInputs,
                                              Uel2cSignalOutputs,
                                              Uel2cMonitorableVariables,
                                              Uel2cInitialValues>;

      /// Units, symbols and descriptions of the UEL2C data
      inline constexpr Uel2cManifest UEL2C_MANIFEST{
          .class_name     = "Uel2c",
          .description    = "IEEE UEL2C under-excitation limiter model with a multi-segment characteristic",
          .parameters     = {{
              {Uel2cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Uel2cParameters::Tup, "s", "T_\\mathrm{UP}", "Active-power filter time constant"},
              {Uel2cParameters::Tuq, "s", "T_\\mathrm{UQ}", "Reactive-power filter time constant"},
              {Uel2cParameters::Tuv, "s", "T_\\mathrm{UV}", "Voltage filter time constant"},
              {Uel2cParameters::Vbias, "p.u.", "V_\\mathrm{bias}", "Voltage bias"},
              {Uel2cParameters::K1, "integer", "K_1", "Voltage exponent of the active power"},
              {Uel2cParameters::K2, "integer", "K_2", "Voltage exponent of the reactive-power limit"},
              {Uel2cParameters::Kuf, "p.u.", "K_\\mathrm{UF}", "Excitation-system stabilizer gain"},
              {Uel2cParameters::TQref, "s", "T_{Q\\mathrm{ref}}", "Reactive-power reference time constant"},
              {Uel2cParameters::Kfix, "p.u.", "K_\\mathrm{fix}", "Fixed gain reduction factor"},
              {Uel2cParameters::Tadj, "s", "T_\\mathrm{adj}", "Adjustable gain reduction time constant"},
              {Uel2cParameters::SW1, "integer", "I_\\mathrm{SW1}", "Gain reduction selector"},
              {Uel2cParameters::Kui, "p.u./s", "K_\\mathrm{UI}", "Integral gain"},
              {Uel2cParameters::Kul, "p.u.", "K_\\mathrm{UL}", "Proportional gain"},
              {Uel2cParameters::Vuimax, "p.u.", "V_\\mathrm{UI}^{\\max}", "Maximum PI controller output"},
              {Uel2cParameters::Vuimin, "p.u.", "V_\\mathrm{UI}^{\\min}", "Minimum PI controller output"},
              {Uel2cParameters::Tu1, "s", "T_\\mathrm{U1}", "First lead time constant"},
              {Uel2cParameters::Tu2, "s", "T_\\mathrm{U2}", "First lag time constant"},
              {Uel2cParameters::Tu3, "s", "T_\\mathrm{U3}", "Second lead time constant"},
              {Uel2cParameters::Tu4, "s", "T_\\mathrm{U4}", "Second lag time constant"},
              {Uel2cParameters::VUELmax1, "p.u.", "V_{\\mathrm{UEL}1}^{\\max}", "Maximum limiter output"},
              {Uel2cParameters::VUELmin1, "p.u.", "V_{\\mathrm{UEL}1}^{\\min}", "Minimum limiter output"},
              {Uel2cParameters::VUELmax2, "p.u.", "V_{\\mathrm{UEL}2}^{\\max}", "Maximum output of the first lead-lag"},
              {Uel2cParameters::VUELmin2, "p.u.", "V_{\\mathrm{UEL}2}^{\\min}", "Minimum output of the first lead-lag"},
              {Uel2cParameters::Kfb, "p.u.", "K_\\mathrm{FB}", "Regulator feedback gain"},
              {Uel2cParameters::TuL, "s", "T_\\mathrm{UL}", "Regulator feedback time constant"},
              {Uel2cParameters::Xq, "p.u.", "X_q", "Quadrature-axis synchronous reactance"},
              {Uel2cParameters::P0, "p.u.", "P_{0}", "Active power of point 0"},
              {Uel2cParameters::Q0, "p.u.", "Q_{0}", "Reactive power of point 0"},
              {Uel2cParameters::P1, "p.u.", "P_{1}", "Active power of point 1"},
              {Uel2cParameters::Q1, "p.u.", "Q_{1}", "Reactive power of point 1"},
              {Uel2cParameters::P2, "p.u.", "P_{2}", "Active power of point 2"},
              {Uel2cParameters::Q2, "p.u.", "Q_{2}", "Reactive power of point 2"},
              {Uel2cParameters::P3, "p.u.", "P_{3}", "Active power of point 3"},
              {Uel2cParameters::Q3, "p.u.", "Q_{3}", "Reactive power of point 3"},
              {Uel2cParameters::P4, "p.u.", "P_{4}", "Active power of point 4"},
              {Uel2cParameters::Q4, "p.u.", "Q_{4}", "Reactive power of point 4"},
              {Uel2cParameters::P5, "p.u.", "P_{5}", "Active power of point 5"},
              {Uel2cParameters::Q5, "p.u.", "Q_{5}", "Reactive power of point 5"},
              {Uel2cParameters::P6, "p.u.", "P_{6}", "Active power of point 6"},
              {Uel2cParameters::Q6, "p.u.", "Q_{6}", "Reactive power of point 6"},
              {Uel2cParameters::P7, "p.u.", "P_{7}", "Active power of point 7"},
              {Uel2cParameters::Q7, "p.u.", "Q_{7}", "Reactive power of point 7"},
              {Uel2cParameters::P8, "p.u.", "P_{8}", "Active power of point 8"},
              {Uel2cParameters::Q8, "p.u.", "Q_{8}", "Reactive power of point 8"},
              {Uel2cParameters::P9, "p.u.", "P_{9}", "Active power of point 9"},
              {Uel2cParameters::Q9, "p.u.", "Q_{9}", "Reactive power of point 9"},
          }},
          .buses          = {{
              {Uel2cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Uel2cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Uel2cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Uel2cSignalInputs::vf, "Excitation-system stabilizer signal"},
              {Uel2cSignalInputs::vfb, "Regulator feedback signal"},
          }},
          .outputs        = {{
              {Uel2cSignalOutputs::vuel, "Under-excitation limiter output"},
          }},
          .monitors       = {{
              {Uel2cMonitorableVariables::vuel, "p.u.", "Limiter output"},
              {Uel2cMonitorableVariables::eu, "p.u.", "Limiter error"},
              {Uel2cMonitorableVariables::vui, "p.u.", "Limited PI controller output"},
          }},
          .initial_values = {{
              {Uel2cInitialValues::vuel, "p.u.", "Under-excitation limiter output"},
              {Uel2cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Uel2cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Uel2cInitialValues::vf, "p.u.", "Excitation-system stabilizer signal"},
              {Uel2cInitialValues::vfb, "p.u.", "Regulator feedback signal"},
          }},
      };

      static_assert(UEL2C_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
