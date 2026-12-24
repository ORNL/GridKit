/**
 * @file WsccstData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WSCCST stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the WSCCST stabilizer model.
      enum class WsccstParameters : size_t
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
        Vslow,   ///< \f$V_S^{\min}\f$ Minimum stabilizer output
        Kboost,  ///< \f$K_\mathrm{boost}\f$ Frequency boost signal
        Sw1,     ///< \f$s_\mathrm{sw}\f$ Voltage boost switch
        Td1,     ///< \f$T_{d1}\f$ Voltage boost lag time constant
        Td2,     ///< \f$T_{d2}\f$ Voltage boost washout time constant
        Vtl,     ///< \f$V_\mathrm{tl}\f$ Voltage boost upper limit
        Vk,      ///< \f$V_K\f$ Voltage boost signal magnitude
      };

      /// Buses for the WSCCST stabilizer model.
      enum class WsccstBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WSCCST stabilizer model.
      enum class WsccstSignalInputs : size_t
      {
        input, ///< Required stabilizer input signal ID
        boost, ///< Optional voltage boost switch position signal ID
      };

      /// Signal outputs for the WSCCST stabilizer model.
      enum class WsccstSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class WsccstMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the WSCCST stabilizer model.
      enum class WsccstInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        input,  ///< Stabilizer input
        boost,  ///< Voltage boost switch position
      };

      /**
       * @brief Model data for WSCCST: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wsccst
       */
      template <typename real_type, typename index_type>
      using WsccstData =
          ComponentData<real_type,
                        index_type,
                        WsccstParameters,
                        WsccstBuses,
                        WsccstSignalInputs,
                        WsccstSignalOutputs,
                        WsccstMonitorableVariables,
                        WsccstInitialValues>;

      /// Type of the manifest of the WSCCST data
      using WsccstManifest = ComponentManifest<WsccstParameters,
                                               WsccstBuses,
                                               WsccstSignalInputs,
                                               WsccstSignalOutputs,
                                               WsccstMonitorableVariables,
                                               WsccstInitialValues>;

      /// Units, symbols and descriptions of the WSCCST data
      inline constexpr WsccstManifest WSCCST_MANIFEST{
          .class_name     = "Wsccst",
          .description    = "WSCC power system stabilizer model",
          .parameters     = {{
              {WsccstParameters::Kqv, "p.u.", "K_{QV}", "Voltage deviation gain"},
              {WsccstParameters::Tqv, "s", "T_{QV}", "Voltage transducer time constant"},
              {WsccstParameters::Kqs, "p.u.", "K_{QS}", "Main input signal gain"},
              {WsccstParameters::Tqs, "s", "T_{QS}", "Main input signal transducer time constant"},
              {WsccstParameters::Tq, "s", "T_Q", "Washout time constant"},
              {WsccstParameters::Tq1, "s", "T_{Q1}", "First lead-lag denominator time constant"},
              {WsccstParameters::Tpq1, "s", "T_{Q1}'", "First lead-lag numerator time constant"},
              {WsccstParameters::Tq2, "s", "T_{Q2}", "Second lead-lag denominator time constant"},
              {WsccstParameters::Tpq2, "s", "T_{Q2}'", "Second lead-lag numerator time constant"},
              {WsccstParameters::Tq3, "s", "T_{Q3}", "Third lead-lag denominator time constant"},
              {WsccstParameters::Tpq3, "s", "T_{Q3}'", "Third lead-lag numerator time constant"},
              {WsccstParameters::Vsmax, "p.u.", "V_S^{\\max}", "Maximum stabilizer output"},
              {WsccstParameters::Vcutoff, "p.u.", "V_\\mathrm{cutoff}", "Terminal voltage deviation above which the output is zero"},
              {WsccstParameters::Vslow, "p.u.", "V_S^{\\min}", "Minimum stabilizer output"},
              {WsccstParameters::Kboost, "p.u.", "K_\\mathrm{boost}", "Frequency boost signal"},
              {WsccstParameters::Sw1, "boolean", "s_\\mathrm{sw}", "Voltage boost switch"},
              {WsccstParameters::Td1, "s", "T_{d1}", "Voltage boost lag time constant"},
              {WsccstParameters::Td2, "s", "T_{d2}", "Voltage boost washout time constant"},
              {WsccstParameters::Vtl, "p.u.", "V_\\mathrm{tl}", "Voltage boost upper limit"},
              {WsccstParameters::Vk, "p.u.", "V_K", "Voltage boost signal magnitude"},
          }},
          .buses          = {{
              {WsccstBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {WsccstSignalInputs::input, "Stabilizer input"},
              {WsccstSignalInputs::boost, "Voltage boost switch position"},
          }},
          .outputs        = {{
              {WsccstSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {WsccstMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {WsccstInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {WsccstInitialValues::input, "p.u.", "Stabilizer input"},
              {WsccstInitialValues::boost, "-", "Voltage boost switch position"},
          }},
      };

      static_assert(WSCCST_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
