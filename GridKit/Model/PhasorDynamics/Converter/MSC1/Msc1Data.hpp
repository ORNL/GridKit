/**
 * @file Msc1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MSC1 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the MSC1 converter model.
      enum class Msc1Parameters : size_t
      {
        Qnom,  ///< \f$Q_\mathrm{nom}\f$ Reactive power into the bus at nominal voltage
        Tin1,  ///< \f$T_1\f$ Time below the lower limit 1 to switch in
        Vmin1, ///< \f$V_1\f$ Lower voltage limit 1
        Tout1, ///< \f$T_3\f$ Time above the upper limit 1 to switch out
        Vmax1, ///< \f$V_3\f$ Upper voltage limit 1
        Tin2,  ///< \f$T_2\f$ Time below the lower limit 2 to switch in
        Vmin2, ///< \f$V_2\f$ Lower voltage limit 2
        Tout2, ///< \f$T_4\f$ Time above the upper limit 2 to switch out
        Vmax2, ///< \f$V_4\f$ Upper voltage limit 2
        Tlck,  ///< \f$T_5\f$ Lockout time after switching out
      };

      /// Buses for the MSC1 converter model.
      enum class Msc1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the MSC1 converter model.
      enum class Msc1SignalInputs : size_t
      {
      };

      /// Signal outputs for the MSC1 converter model.
      enum class Msc1SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Msc1MonitorableVariables : size_t
      {
        ir,        ///< Terminal current, real component (system base)
        ii,        ///< Terminal current, imaginary component (system base)
        p,         ///< Active power into the bus (system base)
        q,         ///< Reactive power into the bus (system base)
        connected, ///< Connected state
      };

      /// Initial values for the MSC1 converter model.
      enum class Msc1InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        connected,  ///< Connected state, 0 or 1
      };

      /**
       * @brief Model data for MSC1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Msc1
       */
      template <typename real_type, typename index_type>
      using Msc1Data =
          ComponentData<real_type,
                        index_type,
                        Msc1Parameters,
                        Msc1Buses,
                        Msc1SignalInputs,
                        Msc1SignalOutputs,
                        Msc1MonitorableVariables,
                        Msc1InitialValues>;

      /// Type of the manifest of the MSC1 data
      using Msc1Manifest = ComponentManifest<Msc1Parameters,
                                             Msc1Buses,
                                             Msc1SignalInputs,
                                             Msc1SignalOutputs,
                                             Msc1MonitorableVariables,
                                             Msc1InitialValues>;

      /// Units, symbols and descriptions of the MSC1 data
      inline constexpr Msc1Manifest MSC1_MANIFEST{
          .class_name     = "Msc1",
          .description    = "MSC1 is a mechanically switched capacitor",
          .parameters     = {{
              {Msc1Parameters::Qnom, "Mvar", "Q_\\mathrm{nom}", "Reactive power into the bus at nominal voltage"},
              {Msc1Parameters::Tin1, "s", "T_1", "Time below the lower limit 1 to switch in"},
              {Msc1Parameters::Vmin1, "p.u.", "V_1", "Lower voltage limit 1"},
              {Msc1Parameters::Tout1, "s", "T_3", "Time above the upper limit 1 to switch out"},
              {Msc1Parameters::Vmax1, "p.u.", "V_3", "Upper voltage limit 1"},
              {Msc1Parameters::Tin2, "s", "T_2", "Time below the lower limit 2 to switch in"},
              {Msc1Parameters::Vmin2, "p.u.", "V_2", "Lower voltage limit 2"},
              {Msc1Parameters::Tout2, "s", "T_4", "Time above the upper limit 2 to switch out"},
              {Msc1Parameters::Vmax2, "p.u.", "V_4", "Upper voltage limit 2"},
              {Msc1Parameters::Tlck, "s", "T_5", "Lockout time after switching out"},
          }},
          .buses          = {{
              {Msc1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {},
          .outputs        = {{
              {Msc1SignalOutputs::ir, "Terminal current, real component"},
              {Msc1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Msc1SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Msc1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Msc1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Msc1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Msc1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Msc1MonitorableVariables::connected, "-", "Connected state"},
          }},
          .initial_values = {{
              {Msc1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Msc1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Msc1InitialValues::in_service, "boolean", "Initial service status"},
              {Msc1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Msc1InitialValues::connected, "-", "Connected state, 0 or 1"},
          }},
      };

      static_assert(MSC1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
