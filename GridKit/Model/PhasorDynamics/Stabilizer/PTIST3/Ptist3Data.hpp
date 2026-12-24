/**
 * @file Ptist3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PTIST3 stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PTIST3 stabilizer model.
      enum class Ptist3Parameters : size_t
      {
        mva,     ///< \f$S^\mathrm{mach}\f$ Machine power base
        ISW,     ///< \f$I_\mathrm{SW}\f$ Output switch
        NAV,     ///< \f$N_\mathrm{AV}\f$ Number of control outputs to average
        NCL,     ///< \f$N_\mathrm{CL}\f$ Number of counts at the limit before the limit function acts
        DeltaTf, ///< \f$\Delta T_f\f$ Speed estimate time constant
        DeltaTp, ///< \f$\Delta T_p\f$ Power measurement time constant
        DeltaTc, ///< \f$\Delta T_c\f$ Angle derivative time constant
        Xqp,     ///< \f$X_{qp}\f$ Reactance behind which the rotor angle is estimated
        M,       ///< \f$M\f$ Speed derivative gain, twice the inertia constant
        Tp,      ///< \f$T_P\f$ Power lag time constant
        Tf,      ///< \f$T_F\f$ Speed derivative time constant
        K,       ///< \f$K\f$ Stabilizer gain
        T1,      ///< \f$T_1\f$ First lead-lag numerator time constant
        T2,      ///< \f$T_2\f$ First lead-lag denominator time constant
        T3,      ///< \f$T_3\f$ Second lead-lag numerator time constant
        T4,      ///< \f$T_4\f$ Second lead-lag denominator time constant
        T5,      ///< \f$T_5\f$ Third lead-lag numerator time constant
        T6,      ///< \f$T_6\f$ Third lead-lag denominator time constant
        A0,      ///< \f$A_0\f$ First filter numerator coefficient
        A1,      ///< \f$A_1\f$ First filter numerator coefficient
        A2,      ///< \f$A_2\f$ First filter numerator coefficient
        B0,      ///< \f$B_0\f$ First filter denominator coefficient
        B1,      ///< \f$B_1\f$ First filter denominator coefficient
        B2,      ///< \f$B_2\f$ First filter denominator coefficient
        A3,      ///< \f$A_3\f$ Second filter numerator coefficient
        A4,      ///< \f$A_4\f$ Second filter numerator coefficient
        A5,      ///< \f$A_5\f$ Second filter numerator coefficient
        B3,      ///< \f$B_3\f$ Second filter denominator coefficient
        B4,      ///< \f$B_4\f$ Second filter denominator coefficient
        B5,      ///< \f$B_5\f$ Second filter denominator coefficient
        DL,      ///< \f$D_L\f$ Digital output limit
        AL,      ///< \f$A_L\f$ Analog output limit
        Pmin,    ///< \f$P_{\min}\f$ Minimum electrical power
      };

      /// Buses for the PTIST3 stabilizer model.
      enum class Ptist3Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the PTIST3 stabilizer model.
      enum class Ptist3SignalInputs : size_t
      {
        ir,    ///< Required machine terminal current, real component signal ID
        ii,    ///< Required machine terminal current, imaginary component signal ID
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the PTIST3 stabilizer model.
      enum class Ptist3SignalOutputs : size_t
      {
        output, ///< Optional stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ptist3MonitorableVariables : size_t
      {
        vss,   ///< Stabilizer signal
        yc,    ///< Controller output
        speed, ///< Estimated speed deviation
      };

      /// Initial values for the PTIST3 stabilizer model.
      enum class Ptist3InitialValues : size_t
      {
        output, ///< Stabilizer signal
        ir,     ///< Machine terminal current, real component
        ii,     ///< Machine terminal current, imaginary component
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for PTIST3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ptist3
       */
      template <typename real_type, typename index_type>
      using Ptist3Data =
          ComponentData<real_type,
                        index_type,
                        Ptist3Parameters,
                        Ptist3Buses,
                        Ptist3SignalInputs,
                        Ptist3SignalOutputs,
                        Ptist3MonitorableVariables,
                        Ptist3InitialValues>;

      /// Type of the manifest of the PTIST3 data
      using Ptist3Manifest = ComponentManifest<Ptist3Parameters,
                                               Ptist3Buses,
                                               Ptist3SignalInputs,
                                               Ptist3SignalOutputs,
                                               Ptist3MonitorableVariables,
                                               Ptist3InitialValues>;

      /// Units, symbols and descriptions of the PTIST3 data
      inline constexpr Ptist3Manifest PTIST3_MANIFEST{
          .class_name     = "Ptist3",
          .description    = "PTI microprocessor-based stabilizer model with digital and analog output",
          .parameters     = {{
              {Ptist3Parameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {Ptist3Parameters::ISW, "integer", "I_\\mathrm{SW}", "Output switch"},
              {Ptist3Parameters::NAV, "integer", "N_\\mathrm{AV}", "Number of control outputs to average"},
              {Ptist3Parameters::NCL, "integer", "N_\\mathrm{CL}", "Number of counts at the limit before the limit function acts"},
              {Ptist3Parameters::DeltaTf, "s", "\\Delta T_f", "Speed estimate time constant"},
              {Ptist3Parameters::DeltaTp, "s", "\\Delta T_p", "Power measurement time constant"},
              {Ptist3Parameters::DeltaTc, "s", "\\Delta T_c", "Angle derivative time constant"},
              {Ptist3Parameters::Xqp, "p.u.", "X_{qp}", "Reactance behind which the rotor angle is estimated"},
              {Ptist3Parameters::M, "s", "M", "Speed derivative gain, twice the inertia constant"},
              {Ptist3Parameters::Tp, "s", "T_P", "Power lag time constant"},
              {Ptist3Parameters::Tf, "s", "T_F", "Speed derivative time constant"},
              {Ptist3Parameters::K, "p.u.", "K", "Stabilizer gain"},
              {Ptist3Parameters::T1, "s", "T_1", "First lead-lag numerator time constant"},
              {Ptist3Parameters::T2, "s", "T_2", "First lead-lag denominator time constant"},
              {Ptist3Parameters::T3, "s", "T_3", "Second lead-lag numerator time constant"},
              {Ptist3Parameters::T4, "s", "T_4", "Second lead-lag denominator time constant"},
              {Ptist3Parameters::T5, "s", "T_5", "Third lead-lag numerator time constant"},
              {Ptist3Parameters::T6, "s", "T_6", "Third lead-lag denominator time constant"},
              {Ptist3Parameters::A0, "p.u.", "A_0", "First filter numerator coefficient"},
              {Ptist3Parameters::A1, "s", "A_1", "First filter numerator coefficient"},
              {Ptist3Parameters::A2, "s^2", "A_2", "First filter numerator coefficient"},
              {Ptist3Parameters::B0, "p.u.", "B_0", "First filter denominator coefficient"},
              {Ptist3Parameters::B1, "s", "B_1", "First filter denominator coefficient"},
              {Ptist3Parameters::B2, "s^2", "B_2", "First filter denominator coefficient"},
              {Ptist3Parameters::A3, "p.u.", "A_3", "Second filter numerator coefficient"},
              {Ptist3Parameters::A4, "s", "A_4", "Second filter numerator coefficient"},
              {Ptist3Parameters::A5, "s^2", "A_5", "Second filter numerator coefficient"},
              {Ptist3Parameters::B3, "p.u.", "B_3", "Second filter denominator coefficient"},
              {Ptist3Parameters::B4, "s", "B_4", "Second filter denominator coefficient"},
              {Ptist3Parameters::B5, "s^2", "B_5", "Second filter denominator coefficient"},
              {Ptist3Parameters::DL, "p.u.", "D_L", "Digital output limit"},
              {Ptist3Parameters::AL, "p.u.", "A_L", "Analog output limit"},
              {Ptist3Parameters::Pmin, "p.u.", "P_{\\min}", "Minimum electrical power"},
          }},
          .buses          = {{
              {Ptist3Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ptist3SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Ptist3SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Ptist3SignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {Ptist3SignalOutputs::output, "Stabilizer signal"},
          }},
          .monitors       = {{
              {Ptist3MonitorableVariables::vss, "p.u.", "Stabilizer signal"},
              {Ptist3MonitorableVariables::yc, "p.u.", "Controller output"},
              {Ptist3MonitorableVariables::speed, "p.u.", "Estimated speed deviation"},
          }},
          .initial_values = {{
              {Ptist3InitialValues::output, "p.u.", "Stabilizer signal"},
              {Ptist3InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Ptist3InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Ptist3InitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(PTIST3_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
