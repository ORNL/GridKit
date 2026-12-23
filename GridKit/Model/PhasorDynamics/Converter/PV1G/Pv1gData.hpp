/**
 * @file Pv1gData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PV1G converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the PV1G converter model.
      enum class Pv1gParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        LVPLSW, ///< \f$s_\mathrm{LVPL}\f$ LVPL switch
        rrpwr,  ///< \f$R_{I_p}\f$ Active-current magnitude rate limit
        brkpt,  ///< \f$V_\mathrm{brk}\f$ LVPL characteristic breakpoint voltage
        zerox,  ///< \f$V_\mathrm{zero}\f$ LVPL characteristic zero-crossing voltage
        LVPL1,  ///< \f$I_\mathrm{LVPL1}\f$ LVPL current at the breakpoint
        VLim,   ///< \f$V^{\lim}\f$ Voltage limit of the reactive-current management
        LVPnt1, ///< \f$V_{A1}\f$ Voltage of full active current
        LVPnt0, ///< \f$V_{A0}\f$ Voltage of zero active current
      };

      /// Buses for the PV1G converter model.
      enum class Pv1gBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the PV1G converter model.
      enum class Pv1gSignalInputs : size_t
      {
        ipcmd, ///< Optional active-current command signal ID
        iqcmd, ///< Optional reactive-current command signal ID
      };

      /// Signal outputs for the PV1G converter model.
      enum class Pv1gSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pv1gMonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
      };

      /// Initial values for the PV1G converter model.
      enum class Pv1gInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        ipcmd,      ///< Active-current command
        iqcmd,      ///< Reactive-current command
      };

      /**
       * @brief Model data for PV1G: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pv1g
       */
      template <typename real_type, typename index_type>
      using Pv1gData =
          ComponentData<real_type,
                        index_type,
                        Pv1gParameters,
                        Pv1gBuses,
                        Pv1gSignalInputs,
                        Pv1gSignalOutputs,
                        Pv1gMonitorableVariables,
                        Pv1gInitialValues>;

      /// Type of the manifest of the PV1G data
      using Pv1gManifest = ComponentManifest<Pv1gParameters,
                                             Pv1gBuses,
                                             Pv1gSignalInputs,
                                             Pv1gSignalOutputs,
                                             Pv1gMonitorableVariables,
                                             Pv1gInitialValues>;

      /// Units, symbols and descriptions of the PV1G data
      inline constexpr Pv1gManifest PV1G_MANIFEST{
          .class_name     = "Pv1g",
          .description    = "Photovoltaic converter model",
          .parameters     = {{
              {Pv1gParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Pv1gParameters::LVPLSW, "boolean", "s_\\mathrm{LVPL}", "LVPL switch"},
              {Pv1gParameters::rrpwr, "p.u./s", "R_{I_p}", "Active-current magnitude rate limit"},
              {Pv1gParameters::brkpt, "p.u.", "V_\\mathrm{brk}", "LVPL characteristic breakpoint voltage"},
              {Pv1gParameters::zerox, "p.u.", "V_\\mathrm{zero}", "LVPL characteristic zero-crossing voltage"},
              {Pv1gParameters::LVPL1, "p.u.", "I_\\mathrm{LVPL1}", "LVPL current at the breakpoint"},
              {Pv1gParameters::VLim, "p.u.", "V^{\\lim}", "Voltage limit of the reactive-current management"},
              {Pv1gParameters::LVPnt1, "p.u.", "V_{A1}", "Voltage of full active current"},
              {Pv1gParameters::LVPnt0, "p.u.", "V_{A0}", "Voltage of zero active current"},
          }},
          .buses          = {{
              {Pv1gBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Pv1gSignalInputs::ipcmd, "Active-current command, system base"},
              {Pv1gSignalInputs::iqcmd, "Reactive-current command, system base"},
          }},
          .outputs        = {{
              {Pv1gSignalOutputs::ir, "Terminal current, real component"},
              {Pv1gSignalOutputs::ii, "Terminal current, imaginary component"},
              {Pv1gSignalOutputs::pbranch, "Active power into the bus"},
              {Pv1gSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Pv1gMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Pv1gMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Pv1gMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Pv1gMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
          }},
          .initial_values = {{
              {Pv1gInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Pv1gInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Pv1gInitialValues::in_service, "boolean", "Initial service status"},
              {Pv1gInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Pv1gInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Pv1gInitialValues::ipcmd, "p.u.", "Active-current command"},
              {Pv1gInitialValues::iqcmd, "p.u.", "Reactive-current command"},
          }},
      };

      static_assert(PV1G_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
