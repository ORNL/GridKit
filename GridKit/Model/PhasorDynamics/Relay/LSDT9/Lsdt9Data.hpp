/**
 * @file Lsdt9Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LSDT9 relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the LSDT9 relay model.
      enum class Lsdt9Parameters : size_t
      {
        Tfilter, ///< \f$T_\mathrm{filt}\f$ Input transducer time constant
        tres,    ///< \f$T_r\f$ Timer reset time constant
        f1,      ///< \f$F_1\f$ Load shedding frequency of stage 1
        f2,      ///< \f$F_2\f$ Load shedding frequency of stage 2
        f3,      ///< \f$F_3\f$ Load shedding frequency of stage 3
        f4,      ///< \f$F_4\f$ Load shedding frequency of stage 4
        f5,      ///< \f$F_5\f$ Load shedding frequency of stage 5
        f6,      ///< \f$F_6\f$ Load shedding frequency of stage 6
        f7,      ///< \f$F_7\f$ Load shedding frequency of stage 7
        f8,      ///< \f$F_8\f$ Load shedding frequency of stage 8
        f9,      ///< \f$F_9\f$ Load shedding frequency of stage 9
        t1,      ///< \f$T_1\f$ Pickup time of stage 1
        t2,      ///< \f$T_2\f$ Pickup time of stage 2
        t3,      ///< \f$T_3\f$ Pickup time of stage 3
        t4,      ///< \f$T_4\f$ Pickup time of stage 4
        t5,      ///< \f$T_5\f$ Pickup time of stage 5
        t6,      ///< \f$T_6\f$ Pickup time of stage 6
        t7,      ///< \f$T_7\f$ Pickup time of stage 7
        t8,      ///< \f$T_8\f$ Pickup time of stage 8
        t9,      ///< \f$T_9\f$ Pickup time of stage 9
        tcb1,    ///< \f$T_{\mathrm{B}1}\f$ Breaker time of stage 1
        tcb2,    ///< \f$T_{\mathrm{B}2}\f$ Breaker time of stage 2
        tcb3,    ///< \f$T_{\mathrm{B}3}\f$ Breaker time of stage 3
        tcb4,    ///< \f$T_{\mathrm{B}4}\f$ Breaker time of stage 4
        tcb5,    ///< \f$T_{\mathrm{B}5}\f$ Breaker time of stage 5
        tcb6,    ///< \f$T_{\mathrm{B}6}\f$ Breaker time of stage 6
        tcb7,    ///< \f$T_{\mathrm{B}7}\f$ Breaker time of stage 7
        tcb8,    ///< \f$T_{\mathrm{B}8}\f$ Breaker time of stage 8
        tcb9,    ///< \f$T_{\mathrm{B}9}\f$ Breaker time of stage 9
        frac1,   ///< \f$\phi_1\f$ Fraction of load to shed in stage 1
        frac2,   ///< \f$\phi_2\f$ Fraction of load to shed in stage 2
        frac3,   ///< \f$\phi_3\f$ Fraction of load to shed in stage 3
        frac4,   ///< \f$\phi_4\f$ Fraction of load to shed in stage 4
        frac5,   ///< \f$\phi_5\f$ Fraction of load to shed in stage 5
        frac6,   ///< \f$\phi_6\f$ Fraction of load to shed in stage 6
        frac7,   ///< \f$\phi_7\f$ Fraction of load to shed in stage 7
        frac8,   ///< \f$\phi_8\f$ Fraction of load to shed in stage 8
        frac9,   ///< \f$\phi_9\f$ Fraction of load to shed in stage 9
      };

      /// Buses for the LSDT9 relay model.
      enum class Lsdt9Buses : size_t
      {
      };

      /// Signal inputs for the LSDT9 relay model.
      enum class Lsdt9SignalInputs : size_t
      {
        freq, ///< Required bus frequency, absolute per unit signal ID
      };

      /// Signal outputs for the LSDT9 relay model.
      enum class Lsdt9SignalOutputs : size_t
      {
        shed, ///< Required fraction of the load disconnected signal ID
      };

      /// Variables available through the monitor interface.
      enum class Lsdt9MonitorableVariables : size_t
      {
        shed,  ///< Fraction of the load disconnected
        ffilt, ///< Filtered frequency
        x1,    ///< Normalized timer 1
        x2,    ///< Normalized timer 2
        x3,    ///< Normalized timer 3
        x4,    ///< Normalized timer 4
        x5,    ///< Normalized timer 5
        x6,    ///< Normalized timer 6
        x7,    ///< Normalized timer 7
        x8,    ///< Normalized timer 8
        x9,    ///< Normalized timer 9
        trip1, ///< Trip command 1
        trip2, ///< Trip command 2
        trip3, ///< Trip command 3
        trip4, ///< Trip command 4
        trip5, ///< Trip command 5
        trip6, ///< Trip command 6
        trip7, ///< Trip command 7
        trip8, ///< Trip command 8
        trip9, ///< Trip command 9
      };

      /// Initial values for the LSDT9 relay model.
      enum class Lsdt9InitialValues : size_t
      {
        shed, ///< Fraction of the load disconnected
        freq, ///< Bus frequency, absolute per unit
      };

      /**
       * @brief Model data for LSDT9: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Lsdt9
       */
      template <typename real_type, typename index_type>
      using Lsdt9Data =
          ComponentData<real_type,
                        index_type,
                        Lsdt9Parameters,
                        Lsdt9Buses,
                        Lsdt9SignalInputs,
                        Lsdt9SignalOutputs,
                        Lsdt9MonitorableVariables,
                        Lsdt9InitialValues>;

      /// Type of the manifest of the LSDT9 data
      using Lsdt9Manifest = ComponentManifest<Lsdt9Parameters,
                                              Lsdt9Buses,
                                              Lsdt9SignalInputs,
                                              Lsdt9SignalOutputs,
                                              Lsdt9MonitorableVariables,
                                              Lsdt9InitialValues>;

      /// Units, symbols and descriptions of the LSDT9 data
      inline constexpr Lsdt9Manifest LSDT9_MANIFEST{
          .class_name     = "Lsdt9",
          .description    = "LSDT9 is a definite-time underfrequency load shedding relay with nine stages",
          .parameters     = {{
              {Lsdt9Parameters::Tfilter, "s", "T_\\mathrm{filt}", "Input transducer time constant"},
              {Lsdt9Parameters::tres, "s", "T_r", "Timer reset time constant"},
              {Lsdt9Parameters::f1, "Hz", "F_1", "Load shedding frequency of stage 1"},
              {Lsdt9Parameters::f2, "Hz", "F_2", "Load shedding frequency of stage 2"},
              {Lsdt9Parameters::f3, "Hz", "F_3", "Load shedding frequency of stage 3"},
              {Lsdt9Parameters::f4, "Hz", "F_4", "Load shedding frequency of stage 4"},
              {Lsdt9Parameters::f5, "Hz", "F_5", "Load shedding frequency of stage 5"},
              {Lsdt9Parameters::f6, "Hz", "F_6", "Load shedding frequency of stage 6"},
              {Lsdt9Parameters::f7, "Hz", "F_7", "Load shedding frequency of stage 7"},
              {Lsdt9Parameters::f8, "Hz", "F_8", "Load shedding frequency of stage 8"},
              {Lsdt9Parameters::f9, "Hz", "F_9", "Load shedding frequency of stage 9"},
              {Lsdt9Parameters::t1, "s", "T_1", "Pickup time of stage 1"},
              {Lsdt9Parameters::t2, "s", "T_2", "Pickup time of stage 2"},
              {Lsdt9Parameters::t3, "s", "T_3", "Pickup time of stage 3"},
              {Lsdt9Parameters::t4, "s", "T_4", "Pickup time of stage 4"},
              {Lsdt9Parameters::t5, "s", "T_5", "Pickup time of stage 5"},
              {Lsdt9Parameters::t6, "s", "T_6", "Pickup time of stage 6"},
              {Lsdt9Parameters::t7, "s", "T_7", "Pickup time of stage 7"},
              {Lsdt9Parameters::t8, "s", "T_8", "Pickup time of stage 8"},
              {Lsdt9Parameters::t9, "s", "T_9", "Pickup time of stage 9"},
              {Lsdt9Parameters::tcb1, "s", "T_{\\mathrm{B}1}", "Breaker time of stage 1"},
              {Lsdt9Parameters::tcb2, "s", "T_{\\mathrm{B}2}", "Breaker time of stage 2"},
              {Lsdt9Parameters::tcb3, "s", "T_{\\mathrm{B}3}", "Breaker time of stage 3"},
              {Lsdt9Parameters::tcb4, "s", "T_{\\mathrm{B}4}", "Breaker time of stage 4"},
              {Lsdt9Parameters::tcb5, "s", "T_{\\mathrm{B}5}", "Breaker time of stage 5"},
              {Lsdt9Parameters::tcb6, "s", "T_{\\mathrm{B}6}", "Breaker time of stage 6"},
              {Lsdt9Parameters::tcb7, "s", "T_{\\mathrm{B}7}", "Breaker time of stage 7"},
              {Lsdt9Parameters::tcb8, "s", "T_{\\mathrm{B}8}", "Breaker time of stage 8"},
              {Lsdt9Parameters::tcb9, "s", "T_{\\mathrm{B}9}", "Breaker time of stage 9"},
              {Lsdt9Parameters::frac1, "-", "\\phi_1", "Fraction of load to shed in stage 1"},
              {Lsdt9Parameters::frac2, "-", "\\phi_2", "Fraction of load to shed in stage 2"},
              {Lsdt9Parameters::frac3, "-", "\\phi_3", "Fraction of load to shed in stage 3"},
              {Lsdt9Parameters::frac4, "-", "\\phi_4", "Fraction of load to shed in stage 4"},
              {Lsdt9Parameters::frac5, "-", "\\phi_5", "Fraction of load to shed in stage 5"},
              {Lsdt9Parameters::frac6, "-", "\\phi_6", "Fraction of load to shed in stage 6"},
              {Lsdt9Parameters::frac7, "-", "\\phi_7", "Fraction of load to shed in stage 7"},
              {Lsdt9Parameters::frac8, "-", "\\phi_8", "Fraction of load to shed in stage 8"},
              {Lsdt9Parameters::frac9, "-", "\\phi_9", "Fraction of load to shed in stage 9"},
          }},
          .buses          = {},
          .inputs         = {{
              {Lsdt9SignalInputs::freq, "Bus frequency, absolute per unit"},
          }},
          .outputs        = {{
              {Lsdt9SignalOutputs::shed, "Fraction of the load disconnected"},
          }},
          .monitors       = {{
              {Lsdt9MonitorableVariables::shed, "-", "Fraction of the load disconnected"},
              {Lsdt9MonitorableVariables::ffilt, "p.u.", "Filtered frequency"},
              {Lsdt9MonitorableVariables::x1, "-", "Normalized timer 1"},
              {Lsdt9MonitorableVariables::x2, "-", "Normalized timer 2"},
              {Lsdt9MonitorableVariables::x3, "-", "Normalized timer 3"},
              {Lsdt9MonitorableVariables::x4, "-", "Normalized timer 4"},
              {Lsdt9MonitorableVariables::x5, "-", "Normalized timer 5"},
              {Lsdt9MonitorableVariables::x6, "-", "Normalized timer 6"},
              {Lsdt9MonitorableVariables::x7, "-", "Normalized timer 7"},
              {Lsdt9MonitorableVariables::x8, "-", "Normalized timer 8"},
              {Lsdt9MonitorableVariables::x9, "-", "Normalized timer 9"},
              {Lsdt9MonitorableVariables::trip1, "-", "Trip command 1"},
              {Lsdt9MonitorableVariables::trip2, "-", "Trip command 2"},
              {Lsdt9MonitorableVariables::trip3, "-", "Trip command 3"},
              {Lsdt9MonitorableVariables::trip4, "-", "Trip command 4"},
              {Lsdt9MonitorableVariables::trip5, "-", "Trip command 5"},
              {Lsdt9MonitorableVariables::trip6, "-", "Trip command 6"},
              {Lsdt9MonitorableVariables::trip7, "-", "Trip command 7"},
              {Lsdt9MonitorableVariables::trip8, "-", "Trip command 8"},
              {Lsdt9MonitorableVariables::trip9, "-", "Trip command 9"},
          }},
          .initial_values = {{
              {Lsdt9InitialValues::shed, "-", "Fraction of the load disconnected"},
              {Lsdt9InitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
          }},
      };

      static_assert(LSDT9_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
