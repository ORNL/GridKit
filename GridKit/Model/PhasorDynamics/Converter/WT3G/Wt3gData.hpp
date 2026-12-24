/**
 * @file Wt3gData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT3G converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the WT3G converter model.
      enum class Wt3gParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Lpp,    ///< \f$X''\f$ Generator effective reactance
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

      /// Buses for the WT3G converter model.
      enum class Wt3gBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT3G converter model.
      enum class Wt3gSignalInputs : size_t
      {
        eqcmd, ///< Optional internal voltage command signal ID
        ipcmd, ///< Optional active-current command signal ID
      };

      /// Signal outputs for the WT3G converter model.
      enum class Wt3gSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt3gMonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
      };

      /// Initial values for the WT3G converter model.
      enum class Wt3gInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        eqcmd,      ///< Internal voltage command
        ipcmd,      ///< Active-current command
      };

      /**
       * @brief Model data for WT3G: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt3g
       */
      template <typename real_type, typename index_type>
      using Wt3gData =
          ComponentData<real_type,
                        index_type,
                        Wt3gParameters,
                        Wt3gBuses,
                        Wt3gSignalInputs,
                        Wt3gSignalOutputs,
                        Wt3gMonitorableVariables,
                        Wt3gInitialValues>;

      /// Type of the manifest of the WT3G data
      using Wt3gManifest = ComponentManifest<Wt3gParameters,
                                             Wt3gBuses,
                                             Wt3gSignalInputs,
                                             Wt3gSignalOutputs,
                                             Wt3gMonitorableVariables,
                                             Wt3gInitialValues>;

      /// Units, symbols and descriptions of the WT3G data
      inline constexpr Wt3gManifest WT3G_MANIFEST{
          .class_name     = "Wt3g",
          .description    = "Type 3 wind turbine generator and converter model",
          .parameters     = {{
              {Wt3gParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt3gParameters::Lpp, "p.u.", "X''", "Generator effective reactance"},
              {Wt3gParameters::LVPLSW, "boolean", "s_\\mathrm{LVPL}", "LVPL switch"},
              {Wt3gParameters::rrpwr, "p.u./s", "R_p", "Active-current magnitude rate limit"},
              {Wt3gParameters::brkpt, "p.u.", "V_\\mathrm{brk}", "LVPL characteristic breakpoint voltage"},
              {Wt3gParameters::zerox, "p.u.", "V_\\mathrm{zero}", "LVPL characteristic zero-crossing voltage"},
              {Wt3gParameters::LVPL1, "p.u.", "I_\\mathrm{LVPL1}", "LVPL current at the breakpoint"},
              {Wt3gParameters::VLim, "p.u.", "V^\\mathrm{lim}", "Voltage limit of the high-voltage reactive-current logic"},
              {Wt3gParameters::LVPnt1, "p.u.", "V_{A1}", "Full-current voltage of the low-voltage current logic"},
              {Wt3gParameters::LVPnt0, "p.u.", "V_{A0}", "Zero-current voltage of the low-voltage current logic"},
              {Wt3gParameters::Td, "s", "T_d", "Command time constant"},
              {Wt3gParameters::T_LVPL, "s", "T_\\mathrm{LVPL}", "Voltage sensor time constant"},
          }},
          .buses          = {{
              {Wt3gBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Wt3gSignalInputs::eqcmd, "Internal voltage command"},
              {Wt3gSignalInputs::ipcmd, "Active-current command, system base"},
          }},
          .outputs        = {{
              {Wt3gSignalOutputs::ir, "Terminal current, real component"},
              {Wt3gSignalOutputs::ii, "Terminal current, imaginary component"},
              {Wt3gSignalOutputs::pbranch, "Active power into the bus"},
              {Wt3gSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Wt3gMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Wt3gMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Wt3gMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Wt3gMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
          }},
          .initial_values = {{
              {Wt3gInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Wt3gInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Wt3gInitialValues::in_service, "boolean", "Initial service status"},
              {Wt3gInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Wt3gInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Wt3gInitialValues::eqcmd, "p.u.", "Internal voltage command"},
              {Wt3gInitialValues::ipcmd, "p.u.", "Active-current command"},
          }},
      };

      static_assert(WT3G_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
