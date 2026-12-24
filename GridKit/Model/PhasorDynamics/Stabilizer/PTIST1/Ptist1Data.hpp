/**
 * @file Ptist1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PTIST1 stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PTIST1 stabilizer model.
      enum class Ptist1Parameters : size_t
      {
        mva,     ///< \f$S^\mathrm{mach}\f$ Machine power base
        DeltaTf, ///< \f$\Delta T_f\f$ Speed estimate time constant
        DeltaTp, ///< \f$\Delta T_p\f$ Power measurement time constant
        DeltaTc, ///< \f$\Delta T_c\f$ Angle derivative time constant
        Xq,      ///< \f$X_q\f$ Reactance behind which the rotor angle is estimated
        M,       ///< \f$M\f$ Speed derivative gain, twice the inertia constant
        Tp,      ///< \f$T_P\f$ Power lag time constant
        Tf,      ///< \f$T_F\f$ Speed derivative time constant
        K,       ///< \f$K\f$ Stabilizer gain
        T1,      ///< \f$T_1\f$ First lead-lag numerator time constant
        T2,      ///< \f$T_2\f$ First lead-lag denominator time constant
        T3,      ///< \f$T_3\f$ Second lead-lag numerator time constant
        T4,      ///< \f$T_4\f$ Second lead-lag denominator time constant
      };

      /// Buses for the PTIST1 stabilizer model.
      enum class Ptist1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the PTIST1 stabilizer model.
      enum class Ptist1SignalInputs : size_t
      {
        ir,    ///< Required machine terminal current, real component signal ID
        ii,    ///< Required machine terminal current, imaginary component signal ID
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the PTIST1 stabilizer model.
      enum class Ptist1SignalOutputs : size_t
      {
        output, ///< Optional stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ptist1MonitorableVariables : size_t
      {
        vss,   ///< Stabilizer signal
        yc,    ///< Controller output
        speed, ///< Estimated speed deviation
      };

      /// Initial values for the PTIST1 stabilizer model.
      enum class Ptist1InitialValues : size_t
      {
        output, ///< Stabilizer signal
        ir,     ///< Machine terminal current, real component
        ii,     ///< Machine terminal current, imaginary component
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for PTIST1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ptist1
       */
      template <typename real_type, typename index_type>
      using Ptist1Data =
          ComponentData<real_type,
                        index_type,
                        Ptist1Parameters,
                        Ptist1Buses,
                        Ptist1SignalInputs,
                        Ptist1SignalOutputs,
                        Ptist1MonitorableVariables,
                        Ptist1InitialValues>;

      /// Type of the manifest of the PTIST1 data
      using Ptist1Manifest = ComponentManifest<Ptist1Parameters,
                                               Ptist1Buses,
                                               Ptist1SignalInputs,
                                               Ptist1SignalOutputs,
                                               Ptist1MonitorableVariables,
                                               Ptist1InitialValues>;

      /// Units, symbols and descriptions of the PTIST1 data
      inline constexpr Ptist1Manifest PTIST1_MANIFEST{
          .class_name     = "Ptist1",
          .description    = "PTI microprocessor-based stabilizer model",
          .parameters     = {{
              {Ptist1Parameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {Ptist1Parameters::DeltaTf, "s", "\\Delta T_f", "Speed estimate time constant"},
              {Ptist1Parameters::DeltaTp, "s", "\\Delta T_p", "Power measurement time constant"},
              {Ptist1Parameters::DeltaTc, "s", "\\Delta T_c", "Angle derivative time constant"},
              {Ptist1Parameters::Xq, "p.u.", "X_q", "Reactance behind which the rotor angle is estimated"},
              {Ptist1Parameters::M, "s", "M", "Speed derivative gain, twice the inertia constant"},
              {Ptist1Parameters::Tp, "s", "T_P", "Power lag time constant"},
              {Ptist1Parameters::Tf, "s", "T_F", "Speed derivative time constant"},
              {Ptist1Parameters::K, "p.u.", "K", "Stabilizer gain"},
              {Ptist1Parameters::T1, "s", "T_1", "First lead-lag numerator time constant"},
              {Ptist1Parameters::T2, "s", "T_2", "First lead-lag denominator time constant"},
              {Ptist1Parameters::T3, "s", "T_3", "Second lead-lag numerator time constant"},
              {Ptist1Parameters::T4, "s", "T_4", "Second lead-lag denominator time constant"},
          }},
          .buses          = {{
              {Ptist1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ptist1SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Ptist1SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Ptist1SignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {Ptist1SignalOutputs::output, "Stabilizer signal"},
          }},
          .monitors       = {{
              {Ptist1MonitorableVariables::vss, "p.u.", "Stabilizer signal"},
              {Ptist1MonitorableVariables::yc, "p.u.", "Controller output"},
              {Ptist1MonitorableVariables::speed, "p.u.", "Estimated speed deviation"},
          }},
          .initial_values = {{
              {Ptist1InitialValues::output, "p.u.", "Stabilizer signal"},
              {Ptist1InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Ptist1InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Ptist1InitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(PTIST1_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
