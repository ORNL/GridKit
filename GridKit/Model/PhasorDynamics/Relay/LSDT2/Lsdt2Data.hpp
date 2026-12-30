/**
 * @file Lsdt2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LSDT2 relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the LSDT2 relay model.
      enum class Lsdt2Parameters : size_t
      {
        VoltageMode, ///< \f$n_V\f$ Voltage mode
        Tfilter,     ///< \f$T_\mathrm{filt}\f$ Input transducer time constant
        tres,        ///< \f$T_r\f$ Timer reset time constant
        v1,          ///< \f$V_1\f$ Load shedding voltage of stage 1
        v2,          ///< \f$V_2\f$ Load shedding voltage of stage 2
        v3,          ///< \f$V_3\f$ Load shedding voltage of stage 3
        t1,          ///< \f$T_1\f$ Pickup time of stage 1
        t2,          ///< \f$T_2\f$ Pickup time of stage 2
        t3,          ///< \f$T_3\f$ Pickup time of stage 3
        tb1,         ///< \f$T_{\mathrm{B}1}\f$ Breaker time of stage 1
        tb2,         ///< \f$T_{\mathrm{B}2}\f$ Breaker time of stage 2
        tb3,         ///< \f$T_{\mathrm{B}3}\f$ Breaker time of stage 3
        frac1,       ///< \f$\phi_1\f$ Fraction of load to shed in stage 1
        frac2,       ///< \f$\phi_2\f$ Fraction of load to shed in stage 2
        frac3,       ///< \f$\phi_3\f$ Fraction of load to shed in stage 3
      };

      /// Buses for the LSDT2 relay model.
      enum class Lsdt2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the LSDT2 relay model.
      enum class Lsdt2SignalInputs : size_t
      {
      };

      /// Signal outputs for the LSDT2 relay model.
      enum class Lsdt2SignalOutputs : size_t
      {
        shed, ///< Required fraction of the load disconnected signal ID
      };

      /// Variables available through the monitor interface.
      enum class Lsdt2MonitorableVariables : size_t
      {
        shed,  ///< Fraction of the load disconnected
        vfilt, ///< Filtered voltage
        x1,    ///< Normalized timer 1
        x2,    ///< Normalized timer 2
        x3,    ///< Normalized timer 3
        trip1, ///< Trip command 1
        trip2, ///< Trip command 2
        trip3, ///< Trip command 3
      };

      /// Initial values for the LSDT2 relay model.
      enum class Lsdt2InitialValues : size_t
      {
        shed, ///< Fraction of the load disconnected
      };

      /**
       * @brief Model data for LSDT2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Lsdt2
       */
      template <typename real_type, typename index_type>
      using Lsdt2Data =
          ComponentData<real_type,
                        index_type,
                        Lsdt2Parameters,
                        Lsdt2Buses,
                        Lsdt2SignalInputs,
                        Lsdt2SignalOutputs,
                        Lsdt2MonitorableVariables,
                        Lsdt2InitialValues>;

      /// Type of the manifest of the LSDT2 data
      using Lsdt2Manifest = ComponentManifest<Lsdt2Parameters,
                                              Lsdt2Buses,
                                              Lsdt2SignalInputs,
                                              Lsdt2SignalOutputs,
                                              Lsdt2MonitorableVariables,
                                              Lsdt2InitialValues>;

      /// Units, symbols and descriptions of the LSDT2 data
      inline constexpr Lsdt2Manifest LSDT2_MANIFEST{
          .class_name     = "Lsdt2",
          .description    = "LSDT2 is a definite-time undervoltage load shedding relay with three stages",
          .parameters     = {{
              {Lsdt2Parameters::VoltageMode, "integer", "n_V", "Voltage mode"},
              {Lsdt2Parameters::Tfilter, "s", "T_\\mathrm{filt}", "Input transducer time constant"},
              {Lsdt2Parameters::tres, "s", "T_r", "Timer reset time constant"},
              {Lsdt2Parameters::v1, "p.u.", "V_1", "Load shedding voltage of stage 1"},
              {Lsdt2Parameters::v2, "p.u.", "V_2", "Load shedding voltage of stage 2"},
              {Lsdt2Parameters::v3, "p.u.", "V_3", "Load shedding voltage of stage 3"},
              {Lsdt2Parameters::t1, "s", "T_1", "Pickup time of stage 1"},
              {Lsdt2Parameters::t2, "s", "T_2", "Pickup time of stage 2"},
              {Lsdt2Parameters::t3, "s", "T_3", "Pickup time of stage 3"},
              {Lsdt2Parameters::tb1, "s", "T_{\\mathrm{B}1}", "Breaker time of stage 1"},
              {Lsdt2Parameters::tb2, "s", "T_{\\mathrm{B}2}", "Breaker time of stage 2"},
              {Lsdt2Parameters::tb3, "s", "T_{\\mathrm{B}3}", "Breaker time of stage 3"},
              {Lsdt2Parameters::frac1, "-", "\\phi_1", "Fraction of load to shed in stage 1"},
              {Lsdt2Parameters::frac2, "-", "\\phi_2", "Fraction of load to shed in stage 2"},
              {Lsdt2Parameters::frac3, "-", "\\phi_3", "Fraction of load to shed in stage 3"},
          }},
          .buses          = {{
              {Lsdt2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {},
          .outputs        = {{
              {Lsdt2SignalOutputs::shed, "Fraction of the load disconnected"},
          }},
          .monitors       = {{
              {Lsdt2MonitorableVariables::shed, "-", "Fraction of the load disconnected"},
              {Lsdt2MonitorableVariables::vfilt, "p.u.", "Filtered voltage"},
              {Lsdt2MonitorableVariables::x1, "-", "Normalized timer 1"},
              {Lsdt2MonitorableVariables::x2, "-", "Normalized timer 2"},
              {Lsdt2MonitorableVariables::x3, "-", "Normalized timer 3"},
              {Lsdt2MonitorableVariables::trip1, "-", "Trip command 1"},
              {Lsdt2MonitorableVariables::trip2, "-", "Trip command 2"},
              {Lsdt2MonitorableVariables::trip3, "-", "Trip command 3"},
          }},
          .initial_values = {{
              {Lsdt2InitialValues::shed, "-", "Fraction of the load disconnected"},
          }},
      };

      static_assert(LSDT2_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
