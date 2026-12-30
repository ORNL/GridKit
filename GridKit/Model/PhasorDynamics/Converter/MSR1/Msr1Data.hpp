/**
 * @file Msr1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MSR1 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the MSR1 converter model.
      enum class Msr1Parameters : size_t
      {
        Qnom,  ///< \f$Q_\mathrm{nom}\f$ Reactive power into the bus at nominal voltage
        Tin1,  ///< \f$T_1\f$ Time above the upper limit 1 to switch in
        Vmin1, ///< \f$V_3\f$ Lower voltage limit 1
        Tout1, ///< \f$T_3\f$ Time below the lower limit 1 to switch out
        Vmax1, ///< \f$V_1\f$ Upper voltage limit 1
        Tin2,  ///< \f$T_2\f$ Time above the upper limit 2 to switch in
        Vmin2, ///< \f$V_4\f$ Lower voltage limit 2
        Tout2, ///< \f$T_4\f$ Time below the lower limit 2 to switch out
        Vmax2, ///< \f$V_2\f$ Upper voltage limit 2
      };

      /// Buses for the MSR1 converter model.
      enum class Msr1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the MSR1 converter model.
      enum class Msr1SignalInputs : size_t
      {
      };

      /// Signal outputs for the MSR1 converter model.
      enum class Msr1SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Msr1MonitorableVariables : size_t
      {
        ir,        ///< Terminal current, real component (system base)
        ii,        ///< Terminal current, imaginary component (system base)
        p,         ///< Active power into the bus (system base)
        q,         ///< Reactive power into the bus (system base)
        connected, ///< Connected state
      };

      /// Initial values for the MSR1 converter model.
      enum class Msr1InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        connected,  ///< Connected state, 0 or 1
      };

      /**
       * @brief Model data for MSR1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Msr1
       */
      template <typename real_type, typename index_type>
      using Msr1Data =
          ComponentData<real_type,
                        index_type,
                        Msr1Parameters,
                        Msr1Buses,
                        Msr1SignalInputs,
                        Msr1SignalOutputs,
                        Msr1MonitorableVariables,
                        Msr1InitialValues>;

      /// Type of the manifest of the MSR1 data
      using Msr1Manifest = ComponentManifest<Msr1Parameters,
                                             Msr1Buses,
                                             Msr1SignalInputs,
                                             Msr1SignalOutputs,
                                             Msr1MonitorableVariables,
                                             Msr1InitialValues>;

      /// Units, symbols and descriptions of the MSR1 data
      inline constexpr Msr1Manifest MSR1_MANIFEST{
          .class_name     = "Msr1",
          .description    = "MSR1 is a mechanically switched reactor",
          .parameters     = {{
              {Msr1Parameters::Qnom, "Mvar", "Q_\\mathrm{nom}", "Reactive power into the bus at nominal voltage"},
              {Msr1Parameters::Tin1, "s", "T_1", "Time above the upper limit 1 to switch in"},
              {Msr1Parameters::Vmin1, "p.u.", "V_3", "Lower voltage limit 1"},
              {Msr1Parameters::Tout1, "s", "T_3", "Time below the lower limit 1 to switch out"},
              {Msr1Parameters::Vmax1, "p.u.", "V_1", "Upper voltage limit 1"},
              {Msr1Parameters::Tin2, "s", "T_2", "Time above the upper limit 2 to switch in"},
              {Msr1Parameters::Vmin2, "p.u.", "V_4", "Lower voltage limit 2"},
              {Msr1Parameters::Tout2, "s", "T_4", "Time below the lower limit 2 to switch out"},
              {Msr1Parameters::Vmax2, "p.u.", "V_2", "Upper voltage limit 2"},
          }},
          .buses          = {{
              {Msr1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {},
          .outputs        = {{
              {Msr1SignalOutputs::ir, "Terminal current, real component"},
              {Msr1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Msr1SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Msr1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Msr1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Msr1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Msr1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Msr1MonitorableVariables::connected, "-", "Connected state"},
          }},
          .initial_values = {{
              {Msr1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Msr1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Msr1InitialValues::in_service, "boolean", "Initial service status"},
              {Msr1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Msr1InitialValues::connected, "-", "Connected state, 0 or 1"},
          }},
      };

      static_assert(MSR1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
