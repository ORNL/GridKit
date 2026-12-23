/**
 * @file Wt3g1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT3G1 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the WT3G1 converter model.
      enum class Wt3g1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Lpp,    ///< \f$X''\f$ Generator effective reactance
        Kpll,   ///< \f$K_\mathrm{pll}\f$ PLL first gain
        Kipll,  ///< \f$K_\mathrm{ipll}\f$ PLL integrator gain
        Pllmax, ///< \f$P_\mathrm{ll}^{\max}\f$ PLL frequency deviation limit
      };

      /// Buses for the WT3G1 converter model.
      enum class Wt3g1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT3G1 converter model.
      enum class Wt3g1SignalInputs : size_t
      {
        eqcmd, ///< Optional internal voltage command signal ID
        ipcmd, ///< Optional active-current command signal ID
      };

      /// Signal outputs for the WT3G1 converter model.
      enum class Wt3g1SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt3g1MonitorableVariables : size_t
      {
        ir,    ///< Terminal current, real component (system base)
        ii,    ///< Terminal current, imaginary component (system base)
        p,     ///< Active power into the bus (system base)
        q,     ///< Reactive power into the bus (system base)
        eq,    ///< Internal voltage
        delta, ///< PLL angle
      };

      /// Initial values for the WT3G1 converter model.
      enum class Wt3g1InitialValues : size_t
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
       * @brief Model data for WT3G1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt3g1
       */
      template <typename real_type, typename index_type>
      using Wt3g1Data =
          ComponentData<real_type,
                        index_type,
                        Wt3g1Parameters,
                        Wt3g1Buses,
                        Wt3g1SignalInputs,
                        Wt3g1SignalOutputs,
                        Wt3g1MonitorableVariables,
                        Wt3g1InitialValues>;

      /// Type of the manifest of the WT3G1 data
      using Wt3g1Manifest = ComponentManifest<Wt3g1Parameters,
                                              Wt3g1Buses,
                                              Wt3g1SignalInputs,
                                              Wt3g1SignalOutputs,
                                              Wt3g1MonitorableVariables,
                                              Wt3g1InitialValues>;

      /// Units, symbols and descriptions of the WT3G1 data
      inline constexpr Wt3g1Manifest WT3G1_MANIFEST{
          .class_name     = "Wt3g1",
          .description    = "Type 3 wind turbine generator and converter model",
          .parameters     = {{
              {Wt3g1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt3g1Parameters::Lpp, "p.u.", "X''", "Generator effective reactance"},
              {Wt3g1Parameters::Kpll, "rad/s/p.u.", "K_\\mathrm{pll}", "PLL first gain"},
              {Wt3g1Parameters::Kipll, "1/s", "K_\\mathrm{ipll}", "PLL integrator gain"},
              {Wt3g1Parameters::Pllmax, "p.u.", "P_\\mathrm{ll}^{\\max}", "PLL frequency deviation limit"},
          }},
          .buses          = {{
              {Wt3g1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Wt3g1SignalInputs::eqcmd, "Internal voltage command"},
              {Wt3g1SignalInputs::ipcmd, "Active-current command, system base"},
          }},
          .outputs        = {{
              {Wt3g1SignalOutputs::ir, "Terminal current, real component"},
              {Wt3g1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Wt3g1SignalOutputs::pbranch, "Active power into the bus"},
              {Wt3g1SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Wt3g1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Wt3g1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Wt3g1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Wt3g1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Wt3g1MonitorableVariables::eq, "p.u.", "Internal voltage"},
              {Wt3g1MonitorableVariables::delta, "rad", "PLL angle"},
          }},
          .initial_values = {{
              {Wt3g1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Wt3g1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Wt3g1InitialValues::in_service, "boolean", "Initial service status"},
              {Wt3g1InitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Wt3g1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Wt3g1InitialValues::eqcmd, "p.u.", "Internal voltage command"},
              {Wt3g1InitialValues::ipcmd, "p.u.", "Active-current command"},
          }},
      };

      static_assert(WT3G1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
