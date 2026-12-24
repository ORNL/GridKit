/**
 * @file BpasfData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPASF stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the BPASF stabilizer model.
      enum class BpasfParameters : size_t
      {
        Kqv,     ///< \f$K_{QV}\f$ Voltage deviation gain
        Tqv,     ///< \f$T_{QV}\f$ Voltage transducer time constant
        Kqs,     ///< \f$K_{QS}\f$ Main input signal gain
        Tqs,     ///< \f$T_{QS}\f$ Main input signal transducer time constant
        Tq,      ///< \f$T_Q\f$ Washout time constant
        Tq1,     ///< \f$T_{Q1}\f$ First lead-lag denominator time constant
        Tpq1,    ///< \f$T_{Q1}'\f$ First lead-lag numerator time constant
        Tq2,     ///< \f$T_{Q2}\f$ Second lead-lag denominator time constant
        Tpq2,    ///< \f$T_{Q2}'\f$ Second lead-lag numerator time constant
        Tq3,     ///< \f$T_{Q3}\f$ Third lead-lag denominator time constant
        Tpq3,    ///< \f$T_{Q3}'\f$ Third lead-lag numerator time constant
        Vsmax,   ///< \f$V_S^{\max}\f$ Maximum stabilizer output
        Vcutoff, ///< \f$V_\mathrm{cutoff}\f$ Terminal voltage deviation above which the output is zero
        Vsmin,   ///< \f$V_S^{\min}\f$ Minimum stabilizer output
      };

      /// Buses for the BPASF stabilizer model.
      enum class BpasfBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPASF stabilizer model.
      enum class BpasfSignalInputs : size_t
      {
        input, ///< Optional shaft slip, frequency deviation, or accelerating power signal ID
        ets,   ///< Optional input signal without a transducer signal ID
      };

      /// Signal outputs for the BPASF stabilizer model.
      enum class BpasfSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpasfMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the BPASF stabilizer model.
      enum class BpasfInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        input,  ///< Shaft slip, frequency deviation, or accelerating power
        ets,    ///< Input signal without a transducer
      };

      /**
       * @brief Model data for BPASF: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpasf
       */
      template <typename real_type, typename index_type>
      using BpasfData =
          ComponentData<real_type,
                        index_type,
                        BpasfParameters,
                        BpasfBuses,
                        BpasfSignalInputs,
                        BpasfSignalOutputs,
                        BpasfMonitorableVariables,
                        BpasfInitialValues>;

      /// Type of the manifest of the BPASF data
      using BpasfManifest = ComponentManifest<BpasfParameters,
                                              BpasfBuses,
                                              BpasfSignalInputs,
                                              BpasfSignalOutputs,
                                              BpasfMonitorableVariables,
                                              BpasfInitialValues>;

      /// Units, symbols and descriptions of the BPASF data
      inline constexpr BpasfManifest BPASF_MANIFEST{
          .class_name     = "Bpasf",
          .description    = "BPA stabilizer model of types SF, SP, SS, and SG",
          .parameters     = {{
              {BpasfParameters::Kqv, "p.u.", "K_{QV}", "Voltage deviation gain"},
              {BpasfParameters::Tqv, "s", "T_{QV}", "Voltage transducer time constant"},
              {BpasfParameters::Kqs, "p.u.", "K_{QS}", "Main input signal gain"},
              {BpasfParameters::Tqs, "s", "T_{QS}", "Main input signal transducer time constant"},
              {BpasfParameters::Tq, "s", "T_Q", "Washout time constant"},
              {BpasfParameters::Tq1, "s", "T_{Q1}", "First lead-lag denominator time constant"},
              {BpasfParameters::Tpq1, "s", "T_{Q1}'", "First lead-lag numerator time constant"},
              {BpasfParameters::Tq2, "s", "T_{Q2}", "Second lead-lag denominator time constant"},
              {BpasfParameters::Tpq2, "s", "T_{Q2}'", "Second lead-lag numerator time constant"},
              {BpasfParameters::Tq3, "s", "T_{Q3}", "Third lead-lag denominator time constant"},
              {BpasfParameters::Tpq3, "s", "T_{Q3}'", "Third lead-lag numerator time constant"},
              {BpasfParameters::Vsmax, "p.u.", "V_S^{\\max}", "Maximum stabilizer output"},
              {BpasfParameters::Vcutoff, "p.u.", "V_\\mathrm{cutoff}", "Terminal voltage deviation above which the output is zero"},
              {BpasfParameters::Vsmin, "p.u.", "V_S^{\\min}", "Minimum stabilizer output"},
          }},
          .buses          = {{
              {BpasfBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpasfSignalInputs::input, "Shaft slip, frequency deviation, or accelerating power"},
              {BpasfSignalInputs::ets, "Input signal without a transducer"},
          }},
          .outputs        = {{
              {BpasfSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {BpasfMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {BpasfInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {BpasfInitialValues::input, "p.u.", "Shaft slip, frequency deviation, or accelerating power"},
              {BpasfInitialValues::ets, "p.u.", "Input signal without a transducer"},
          }},
      };

      static_assert(BPASF_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
