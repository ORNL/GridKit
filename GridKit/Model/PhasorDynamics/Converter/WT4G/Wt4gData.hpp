/**
 * @file Wt4gData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT4G converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the WT4G converter model.
      enum class Wt4gParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        LVPLSW, ///< \f$s_\mathrm{LVPL}\f$ LVPL switch
        rrpwr,  ///< \f$R_p\f$ Active-current magnitude rate limit
        brkpt,  ///< \f$V_\mathrm{brk}\f$ LVPL characteristic breakpoint voltage
        zerox,  ///< \f$V_\mathrm{zero}\f$ LVPL characteristic zero-crossing voltage
        LVPL1,  ///< \f$I_\mathrm{LVPL1}\f$ LVPL current at the breakpoint
        VLim,   ///< \f$V^\mathrm{lim}\f$ Voltage limit of the high-voltage reactive-current logic
        LVPnt1, ///< \f$V_{A1}\f$ Full-current voltage of the low-voltage current logic
        LVPnt0, ///< \f$V_{A0}\f$ Zero-current voltage of the low-voltage current logic
        Td,     ///< \f$T_d\f$ Command time constant
        T_LVPL, ///< \f$T_\mathrm{LVPL}\f$ Voltage sensor time constant
      };

      /// Buses for the WT4G converter model.
      enum class Wt4gBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT4G converter model.
      enum class Wt4gSignalInputs : size_t
      {
        iqcmd, ///< Optional reactive-current command signal ID
        ipcmd, ///< Optional active-current command signal ID
      };

      /// Signal outputs for the WT4G converter model.
      enum class Wt4gSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt4gMonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
      };

      /// Initial values for the WT4G converter model.
      enum class Wt4gInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        iqcmd,      ///< Reactive-current command
        ipcmd,      ///< Active-current command
      };

      /**
       * @brief Model data for WT4G: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt4g
       */
      template <typename real_type, typename index_type>
      using Wt4gData =
          ComponentData<real_type,
                        index_type,
                        Wt4gParameters,
                        Wt4gBuses,
                        Wt4gSignalInputs,
                        Wt4gSignalOutputs,
                        Wt4gMonitorableVariables,
                        Wt4gInitialValues>;

      /// Type of the manifest of the WT4G data
      using Wt4gManifest = ComponentManifest<Wt4gParameters,
                                             Wt4gBuses,
                                             Wt4gSignalInputs,
                                             Wt4gSignalOutputs,
                                             Wt4gMonitorableVariables,
                                             Wt4gInitialValues>;

      /// Units, symbols and descriptions of the WT4G data
      inline constexpr Wt4gManifest WT4G_MANIFEST{
          .class_name     = "Wt4g",
          .description    = "Type 4 wind turbine generator and converter model",
          .parameters     = {{
              {Wt4gParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt4gParameters::LVPLSW, "boolean", "s_\\mathrm{LVPL}", "LVPL switch"},
              {Wt4gParameters::rrpwr, "p.u./s", "R_p", "Active-current magnitude rate limit"},
              {Wt4gParameters::brkpt, "p.u.", "V_\\mathrm{brk}", "LVPL characteristic breakpoint voltage"},
              {Wt4gParameters::zerox, "p.u.", "V_\\mathrm{zero}", "LVPL characteristic zero-crossing voltage"},
              {Wt4gParameters::LVPL1, "p.u.", "I_\\mathrm{LVPL1}", "LVPL current at the breakpoint"},
              {Wt4gParameters::VLim, "p.u.", "V^\\mathrm{lim}", "Voltage limit of the high-voltage reactive-current logic"},
              {Wt4gParameters::LVPnt1, "p.u.", "V_{A1}", "Full-current voltage of the low-voltage current logic"},
              {Wt4gParameters::LVPnt0, "p.u.", "V_{A0}", "Zero-current voltage of the low-voltage current logic"},
              {Wt4gParameters::Td, "s", "T_d", "Command time constant"},
              {Wt4gParameters::T_LVPL, "s", "T_\\mathrm{LVPL}", "Voltage sensor time constant"},
          }},
          .buses          = {{
              {Wt4gBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Wt4gSignalInputs::iqcmd, "Reactive-current command, system base"},
              {Wt4gSignalInputs::ipcmd, "Active-current command, system base"},
          }},
          .outputs        = {{
              {Wt4gSignalOutputs::ir, "Terminal current, real component"},
              {Wt4gSignalOutputs::ii, "Terminal current, imaginary component"},
              {Wt4gSignalOutputs::pbranch, "Active power into the bus"},
              {Wt4gSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Wt4gMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Wt4gMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Wt4gMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Wt4gMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
          }},
          .initial_values = {{
              {Wt4gInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Wt4gInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Wt4gInitialValues::in_service, "boolean", "Initial service status"},
              {Wt4gInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Wt4gInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Wt4gInitialValues::iqcmd, "p.u.", "Reactive-current command"},
              {Wt4gInitialValues::ipcmd, "p.u.", "Active-current command"},
          }},
      };

      static_assert(WT4G_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
