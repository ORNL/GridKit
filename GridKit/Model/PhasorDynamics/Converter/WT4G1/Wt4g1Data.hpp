/**
 * @file Wt4g1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT4G1 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the WT4G1 converter model.
      enum class Wt4g1Parameters : size_t
      {
        mva,      ///< \f$S^\mathrm{base}\f$ Component power base
        Tiqcmd,   ///< \f$T_\mathrm{iqcmd}\f$ Reactive-current command time constant
        Tipcmd,   ///< \f$T_\mathrm{ipcmd}\f$ Active-current command time constant
        VLVPL1,   ///< \f$V_\mathrm{LVPL1}\f$ LVPL zero-crossing voltage
        VLVPL2,   ///< \f$V_\mathrm{LVPL2}\f$ LVPL upper breakpoint voltage
        GLVPL,    ///< \f$G_\mathrm{LVPL}\f$ LVPL current at the upper breakpoint
        VHVRCR,   ///< \f$V_\mathrm{HVRCR}\f$ High-voltage reactive-current logic threshold
        CurHVRCR, ///< \f$I_\mathrm{HVRCR}\f$ Maximum high-voltage reactive current
        RIP_LVPL, ///< \f$R_{I_p}\f$ Active-current magnitude rate limit
        T_LVPL,   ///< \f$T_\mathrm{LVPL}\f$ Voltage sensor time constant
      };

      /// Buses for the WT4G1 converter model.
      enum class Wt4g1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT4G1 converter model.
      enum class Wt4g1SignalInputs : size_t
      {
        ipcmd, ///< Optional active-current command signal ID
        iqcmd, ///< Optional reactive-current command signal ID
      };

      /// Signal outputs for the WT4G1 converter model.
      enum class Wt4g1SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt4g1MonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
      };

      /// Initial values for the WT4G1 converter model.
      enum class Wt4g1InitialValues : size_t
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
       * @brief Model data for WT4G1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt4g1
       */
      template <typename real_type, typename index_type>
      using Wt4g1Data =
          ComponentData<real_type,
                        index_type,
                        Wt4g1Parameters,
                        Wt4g1Buses,
                        Wt4g1SignalInputs,
                        Wt4g1SignalOutputs,
                        Wt4g1MonitorableVariables,
                        Wt4g1InitialValues>;

      /// Type of the manifest of the WT4G1 data
      using Wt4g1Manifest = ComponentManifest<Wt4g1Parameters,
                                              Wt4g1Buses,
                                              Wt4g1SignalInputs,
                                              Wt4g1SignalOutputs,
                                              Wt4g1MonitorableVariables,
                                              Wt4g1InitialValues>;

      /// Units, symbols and descriptions of the WT4G1 data
      inline constexpr Wt4g1Manifest WT4G1_MANIFEST{
          .class_name     = "Wt4g1",
          .description    = "Type 4 wind turbine generator and converter model",
          .parameters     = {{
              {Wt4g1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt4g1Parameters::Tiqcmd, "s", "T_\\mathrm{iqcmd}", "Reactive-current command time constant"},
              {Wt4g1Parameters::Tipcmd, "s", "T_\\mathrm{ipcmd}", "Active-current command time constant"},
              {Wt4g1Parameters::VLVPL1, "p.u.", "V_\\mathrm{LVPL1}", "LVPL zero-crossing voltage"},
              {Wt4g1Parameters::VLVPL2, "p.u.", "V_\\mathrm{LVPL2}", "LVPL upper breakpoint voltage"},
              {Wt4g1Parameters::GLVPL, "p.u.", "G_\\mathrm{LVPL}", "LVPL current at the upper breakpoint"},
              {Wt4g1Parameters::VHVRCR, "p.u.", "V_\\mathrm{HVRCR}", "High-voltage reactive-current logic threshold"},
              {Wt4g1Parameters::CurHVRCR, "p.u.", "I_\\mathrm{HVRCR}", "Maximum high-voltage reactive current"},
              {Wt4g1Parameters::RIP_LVPL, "p.u./s", "R_{I_p}", "Active-current magnitude rate limit"},
              {Wt4g1Parameters::T_LVPL, "s", "T_\\mathrm{LVPL}", "Voltage sensor time constant"},
          }},
          .buses          = {{
              {Wt4g1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Wt4g1SignalInputs::ipcmd, "Active-current command, system base"},
              {Wt4g1SignalInputs::iqcmd, "Reactive-current command, system base"},
          }},
          .outputs        = {{
              {Wt4g1SignalOutputs::ir, "Terminal current, real component"},
              {Wt4g1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Wt4g1SignalOutputs::pbranch, "Active power into the bus"},
              {Wt4g1SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Wt4g1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Wt4g1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Wt4g1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Wt4g1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
          }},
          .initial_values = {{
              {Wt4g1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Wt4g1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Wt4g1InitialValues::in_service, "boolean", "Initial service status"},
              {Wt4g1InitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Wt4g1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Wt4g1InitialValues::ipcmd, "p.u.", "Active-current command"},
              {Wt4g1InitialValues::iqcmd, "p.u.", "Reactive-current command"},
          }},
      };

      static_assert(WT4G1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
