/**
 * @file Tlin1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the TLIN1 relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the TLIN1 relay model.
      enum class Tlin1Parameters : size_t
      {
        Input, ///< \f$I_\mathrm{in}\f$ Input signal
        Flag,  ///< \f$I_\mathrm{flag}\f$ Mode flag
        Tf,    ///< \f$T_\mathrm{filt}\f$ Input transducer time constant
        V1,    ///< \f$V_1\f$ Pickup level
        T1,    ///< \f$T_1\f$ Pickup time
        Tcb1,  ///< \f$T_\mathrm{B}\f$ Breaker time
      };

      /// Buses for the TLIN1 relay model.
      enum class Tlin1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the TLIN1 relay model.
      enum class Tlin1SignalInputs : size_t
      {
        freq, ///< Optional bus frequency, absolute per unit signal ID
      };

      /// Signal outputs for the TLIN1 relay model.
      enum class Tlin1SignalOutputs : size_t
      {
        trip, ///< Required trip command signal ID
      };

      /// Variables available through the monitor interface.
      enum class Tlin1MonitorableVariables : size_t
      {
        trip,  ///< Trip command
        ufilt, ///< Filtered voltage or frequency
        x,     ///< Normalized timer
      };

      /// Initial values for the TLIN1 relay model.
      enum class Tlin1InitialValues : size_t
      {
        trip, ///< Trip command
        freq, ///< Bus frequency, absolute per unit
      };

      /**
       * @brief Model data for TLIN1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Tlin1
       */
      template <typename real_type, typename index_type>
      using Tlin1Data =
          ComponentData<real_type,
                        index_type,
                        Tlin1Parameters,
                        Tlin1Buses,
                        Tlin1SignalInputs,
                        Tlin1SignalOutputs,
                        Tlin1MonitorableVariables,
                        Tlin1InitialValues>;

      /// Type of the manifest of the TLIN1 data
      using Tlin1Manifest = ComponentManifest<Tlin1Parameters,
                                              Tlin1Buses,
                                              Tlin1SignalInputs,
                                              Tlin1SignalOutputs,
                                              Tlin1MonitorableVariables,
                                              Tlin1InitialValues>;

      /// Units, symbols and descriptions of the TLIN1 data
      inline constexpr Tlin1Manifest TLIN1_MANIFEST{
          .class_name     = "Tlin1",
          .description    = "TLIN1 is a definite-time underfrequency or undervoltage relay that trips a line",
          .parameters     = {{
              {Tlin1Parameters::Input, "integer", "I_\\mathrm{in}", "Input signal"},
              {Tlin1Parameters::Flag, "integer", "I_\\mathrm{flag}", "Mode flag"},
              {Tlin1Parameters::Tf, "s", "T_\\mathrm{filt}", "Input transducer time constant"},
              {Tlin1Parameters::V1, "p.u.", "V_1", "Pickup level"},
              {Tlin1Parameters::T1, "s", "T_1", "Pickup time"},
              {Tlin1Parameters::Tcb1, "s", "T_\\mathrm{B}", "Breaker time"},
          }},
          .buses          = {{
              {Tlin1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Tlin1SignalInputs::freq, "Bus frequency, absolute per unit"},
          }},
          .outputs        = {{
              {Tlin1SignalOutputs::trip, "Trip command"},
          }},
          .monitors       = {{
              {Tlin1MonitorableVariables::trip, "-", "Trip command"},
              {Tlin1MonitorableVariables::ufilt, "p.u.", "Filtered voltage or frequency"},
              {Tlin1MonitorableVariables::x, "-", "Normalized timer"},
          }},
          .initial_values = {{
              {Tlin1InitialValues::trip, "-", "Trip command"},
              {Tlin1InitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
          }},
      };

      static_assert(TLIN1_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
