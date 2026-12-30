/**
 * @file Lsdt1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LSDT1 relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the LSDT1 relay model.
      enum class Lsdt1Parameters : size_t
      {
        Tfilter, ///< \f$T_\mathrm{filt}\f$ Input transducer time constant
        tres,    ///< \f$T_r\f$ Timer reset time constant
        f1,      ///< \f$F_1\f$ Load shedding frequency of stage 1
        f2,      ///< \f$F_2\f$ Load shedding frequency of stage 2
        f3,      ///< \f$F_3\f$ Load shedding frequency of stage 3
        t1,      ///< \f$T_1\f$ Pickup time of stage 1
        t2,      ///< \f$T_2\f$ Pickup time of stage 2
        t3,      ///< \f$T_3\f$ Pickup time of stage 3
        tb1,     ///< \f$T_{\mathrm{B}1}\f$ Breaker time of stage 1
        tb2,     ///< \f$T_{\mathrm{B}2}\f$ Breaker time of stage 2
        tb3,     ///< \f$T_{\mathrm{B}3}\f$ Breaker time of stage 3
        frac1,   ///< \f$\phi_1\f$ Fraction of load to shed in stage 1
        frac2,   ///< \f$\phi_2\f$ Fraction of load to shed in stage 2
        frac3,   ///< \f$\phi_3\f$ Fraction of load to shed in stage 3
      };

      /// Buses for the LSDT1 relay model.
      enum class Lsdt1Buses : size_t
      {
      };

      /// Signal inputs for the LSDT1 relay model.
      enum class Lsdt1SignalInputs : size_t
      {
        freq, ///< Required bus frequency, absolute per unit signal ID
      };

      /// Signal outputs for the LSDT1 relay model.
      enum class Lsdt1SignalOutputs : size_t
      {
        shed, ///< Required fraction of the load disconnected signal ID
      };

      /// Variables available through the monitor interface.
      enum class Lsdt1MonitorableVariables : size_t
      {
        shed,  ///< Fraction of the load disconnected
        ffilt, ///< Filtered frequency
        x1,    ///< Normalized timer 1
        x2,    ///< Normalized timer 2
        x3,    ///< Normalized timer 3
        trip1, ///< Trip command 1
        trip2, ///< Trip command 2
        trip3, ///< Trip command 3
      };

      /// Initial values for the LSDT1 relay model.
      enum class Lsdt1InitialValues : size_t
      {
        shed, ///< Fraction of the load disconnected
        freq, ///< Bus frequency, absolute per unit
      };

      /**
       * @brief Model data for LSDT1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Lsdt1
       */
      template <typename real_type, typename index_type>
      using Lsdt1Data =
          ComponentData<real_type,
                        index_type,
                        Lsdt1Parameters,
                        Lsdt1Buses,
                        Lsdt1SignalInputs,
                        Lsdt1SignalOutputs,
                        Lsdt1MonitorableVariables,
                        Lsdt1InitialValues>;

      /// Type of the manifest of the LSDT1 data
      using Lsdt1Manifest = ComponentManifest<Lsdt1Parameters,
                                              Lsdt1Buses,
                                              Lsdt1SignalInputs,
                                              Lsdt1SignalOutputs,
                                              Lsdt1MonitorableVariables,
                                              Lsdt1InitialValues>;

      /// Units, symbols and descriptions of the LSDT1 data
      inline constexpr Lsdt1Manifest LSDT1_MANIFEST{
          .class_name     = "Lsdt1",
          .description    = "LSDT1 is a definite-time underfrequency load shedding relay with three stages",
          .parameters     = {{
              {Lsdt1Parameters::Tfilter, "s", "T_\\mathrm{filt}", "Input transducer time constant"},
              {Lsdt1Parameters::tres, "s", "T_r", "Timer reset time constant"},
              {Lsdt1Parameters::f1, "Hz", "F_1", "Load shedding frequency of stage 1"},
              {Lsdt1Parameters::f2, "Hz", "F_2", "Load shedding frequency of stage 2"},
              {Lsdt1Parameters::f3, "Hz", "F_3", "Load shedding frequency of stage 3"},
              {Lsdt1Parameters::t1, "s", "T_1", "Pickup time of stage 1"},
              {Lsdt1Parameters::t2, "s", "T_2", "Pickup time of stage 2"},
              {Lsdt1Parameters::t3, "s", "T_3", "Pickup time of stage 3"},
              {Lsdt1Parameters::tb1, "s", "T_{\\mathrm{B}1}", "Breaker time of stage 1"},
              {Lsdt1Parameters::tb2, "s", "T_{\\mathrm{B}2}", "Breaker time of stage 2"},
              {Lsdt1Parameters::tb3, "s", "T_{\\mathrm{B}3}", "Breaker time of stage 3"},
              {Lsdt1Parameters::frac1, "-", "\\phi_1", "Fraction of load to shed in stage 1"},
              {Lsdt1Parameters::frac2, "-", "\\phi_2", "Fraction of load to shed in stage 2"},
              {Lsdt1Parameters::frac3, "-", "\\phi_3", "Fraction of load to shed in stage 3"},
          }},
          .buses          = {},
          .inputs         = {{
              {Lsdt1SignalInputs::freq, "Bus frequency, absolute per unit"},
          }},
          .outputs        = {{
              {Lsdt1SignalOutputs::shed, "Fraction of the load disconnected"},
          }},
          .monitors       = {{
              {Lsdt1MonitorableVariables::shed, "-", "Fraction of the load disconnected"},
              {Lsdt1MonitorableVariables::ffilt, "p.u.", "Filtered frequency"},
              {Lsdt1MonitorableVariables::x1, "-", "Normalized timer 1"},
              {Lsdt1MonitorableVariables::x2, "-", "Normalized timer 2"},
              {Lsdt1MonitorableVariables::x3, "-", "Normalized timer 3"},
              {Lsdt1MonitorableVariables::trip1, "-", "Trip command 1"},
              {Lsdt1MonitorableVariables::trip2, "-", "Trip command 2"},
              {Lsdt1MonitorableVariables::trip3, "-", "Trip command 3"},
          }},
          .initial_values = {{
              {Lsdt1InitialValues::shed, "-", "Fraction of the load disconnected"},
              {Lsdt1InitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
          }},
      };

      static_assert(LSDT1_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
