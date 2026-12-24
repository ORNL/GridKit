/**
 * @file GewtgData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GEWTG converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the GEWTG converter model.
      enum class GewtgParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{base}\f$ Component power base
        Lpp,   ///< \f$X''\f$ Generator effective reactance
        fcflg, ///< \f$s_\mathrm{FC}\f$ Full converter flag
        rrpwr, ///< \f$R_p\f$ Active-current magnitude rate limit
        brkpt, ///< \f$V_\mathrm{brk}\f$ LVPL characteristic breakpoint voltage
        zerox, ///< \f$V_\mathrm{zero}\f$ LVPL characteristic zero-crossing voltage
      };

      /// Buses for the GEWTG converter model.
      enum class GewtgBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the GEWTG converter model.
      enum class GewtgSignalInputs : size_t
      {
        eqcmd, ///< Optional internal voltage command signal ID
        iqcmd, ///< Optional reactive-current command signal ID
        ipcmd, ///< Optional active-current command signal ID
      };

      /// Signal outputs for the GEWTG converter model.
      enum class GewtgSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class GewtgMonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
      };

      /// Initial values for the GEWTG converter model.
      enum class GewtgInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        eqcmd,      ///< Internal voltage command
        iqcmd,      ///< Reactive-current command
        ipcmd,      ///< Active-current command
      };

      /**
       * @brief Model data for GEWTG: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Gewtg
       */
      template <typename real_type, typename index_type>
      using GewtgData =
          ComponentData<real_type,
                        index_type,
                        GewtgParameters,
                        GewtgBuses,
                        GewtgSignalInputs,
                        GewtgSignalOutputs,
                        GewtgMonitorableVariables,
                        GewtgInitialValues>;

      /// Type of the manifest of the GEWTG data
      using GewtgManifest = ComponentManifest<GewtgParameters,
                                              GewtgBuses,
                                              GewtgSignalInputs,
                                              GewtgSignalOutputs,
                                              GewtgMonitorableVariables,
                                              GewtgInitialValues>;

      /// Units, symbols and descriptions of the GEWTG data
      inline constexpr GewtgManifest GEWTG_MANIFEST{
          .class_name     = "Gewtg",
          .description    = "GE wind turbine generator and converter model",
          .parameters     = {{
              {GewtgParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {GewtgParameters::Lpp, "p.u.", "X''", "Generator effective reactance"},
              {GewtgParameters::fcflg, "boolean", "s_\\mathrm{FC}", "Full converter flag"},
              {GewtgParameters::rrpwr, "p.u./s", "R_p", "Active-current magnitude rate limit"},
              {GewtgParameters::brkpt, "p.u.", "V_\\mathrm{brk}", "LVPL characteristic breakpoint voltage"},
              {GewtgParameters::zerox, "p.u.", "V_\\mathrm{zero}", "LVPL characteristic zero-crossing voltage"},
          }},
          .buses          = {{
              {GewtgBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {GewtgSignalInputs::eqcmd, "Internal voltage command"},
              {GewtgSignalInputs::iqcmd, "Reactive-current command, system base"},
              {GewtgSignalInputs::ipcmd, "Active-current command, system base"},
          }},
          .outputs        = {{
              {GewtgSignalOutputs::ir, "Terminal current, real component"},
              {GewtgSignalOutputs::ii, "Terminal current, imaginary component"},
              {GewtgSignalOutputs::pbranch, "Active power into the bus"},
              {GewtgSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {GewtgMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {GewtgMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {GewtgMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {GewtgMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
          }},
          .initial_values = {{
              {GewtgInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {GewtgInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {GewtgInitialValues::in_service, "boolean", "Initial service status"},
              {GewtgInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {GewtgInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {GewtgInitialValues::eqcmd, "p.u.", "Internal voltage command"},
              {GewtgInitialValues::iqcmd, "p.u.", "Reactive-current command"},
              {GewtgInitialValues::ipcmd, "p.u.", "Active-current command"},
          }},
      };

      static_assert(GEWTG_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
