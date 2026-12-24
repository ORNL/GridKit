/**
 * @file Wt3g2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT3G2 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the WT3G2 converter model.
      enum class Wt3g2Parameters : size_t
      {
        mva,      ///< \f$S^\mathrm{base}\f$ Component power base
        Tiqcmd,   ///< \f$T_\mathrm{iqcmd}\f$ Reactive command time constant
        Tipcmd,   ///< \f$T_\mathrm{ipcmd}\f$ Active command time constant
        Kpll,     ///< \f$K_\mathrm{pll}\f$ PLL first gain
        Kipll,    ///< \f$K_\mathrm{ipll}\f$ PLL integrator gain
        Pllmax,   ///< \f$P_\mathrm{ll}^{\max}\f$ PLL frequency deviation limit
        VLVPL1,   ///< \f$V_\mathrm{LVPL1}\f$ LVPL zero-crossing voltage
        VLVPL2,   ///< \f$V_\mathrm{LVPL2}\f$ LVPL upper breakpoint voltage
        GLVPL,    ///< \f$G_\mathrm{LVPL}\f$ LVPL current at the upper breakpoint
        VHVRCR,   ///< \f$V_\mathrm{HVRCR}\f$ High-voltage reactive-current logic threshold
        CurHVRCR, ///< \f$I_\mathrm{HVRCR}\f$ Maximum high-voltage reactive current
        RIP_LVPL, ///< \f$R_{I_p}\f$ Active-current magnitude rate limit
        T_LVPL,   ///< \f$T_\mathrm{LVPL}\f$ Voltage sensor time constant
        Xeq,      ///< \f$X_\mathrm{eq}\f$ Generator effective reactance
      };

      /// Buses for the WT3G2 converter model.
      enum class Wt3g2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT3G2 converter model.
      enum class Wt3g2SignalInputs : size_t
      {
        eqcmd, ///< Optional internal voltage command signal ID
        ipcmd, ///< Optional active-current command signal ID
      };

      /// Signal outputs for the WT3G2 converter model.
      enum class Wt3g2SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt3g2MonitorableVariables : size_t
      {
        ir,    ///< Terminal current, real component (system base)
        ii,    ///< Terminal current, imaginary component (system base)
        p,     ///< Active power into the bus (system base)
        q,     ///< Reactive power into the bus (system base)
        eq,    ///< Internal voltage
        delta, ///< PLL angle
      };

      /// Initial values for the WT3G2 converter model.
      enum class Wt3g2InitialValues : size_t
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
       * @brief Model data for WT3G2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt3g2
       */
      template <typename real_type, typename index_type>
      using Wt3g2Data =
          ComponentData<real_type,
                        index_type,
                        Wt3g2Parameters,
                        Wt3g2Buses,
                        Wt3g2SignalInputs,
                        Wt3g2SignalOutputs,
                        Wt3g2MonitorableVariables,
                        Wt3g2InitialValues>;

      /// Type of the manifest of the WT3G2 data
      using Wt3g2Manifest = ComponentManifest<Wt3g2Parameters,
                                              Wt3g2Buses,
                                              Wt3g2SignalInputs,
                                              Wt3g2SignalOutputs,
                                              Wt3g2MonitorableVariables,
                                              Wt3g2InitialValues>;

      /// Units, symbols and descriptions of the WT3G2 data
      inline constexpr Wt3g2Manifest WT3G2_MANIFEST{
          .class_name     = "Wt3g2",
          .description    = "Type 3 wind turbine generator and converter model with low-voltage power logic",
          .parameters     = {{
              {Wt3g2Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt3g2Parameters::Tiqcmd, "s", "T_\\mathrm{iqcmd}", "Reactive command time constant"},
              {Wt3g2Parameters::Tipcmd, "s", "T_\\mathrm{ipcmd}", "Active command time constant"},
              {Wt3g2Parameters::Kpll, "rad/s/p.u.", "K_\\mathrm{pll}", "PLL first gain"},
              {Wt3g2Parameters::Kipll, "1/s", "K_\\mathrm{ipll}", "PLL integrator gain"},
              {Wt3g2Parameters::Pllmax, "p.u.", "P_\\mathrm{ll}^{\\max}", "PLL frequency deviation limit"},
              {Wt3g2Parameters::VLVPL1, "p.u.", "V_\\mathrm{LVPL1}", "LVPL zero-crossing voltage"},
              {Wt3g2Parameters::VLVPL2, "p.u.", "V_\\mathrm{LVPL2}", "LVPL upper breakpoint voltage"},
              {Wt3g2Parameters::GLVPL, "p.u.", "G_\\mathrm{LVPL}", "LVPL current at the upper breakpoint"},
              {Wt3g2Parameters::VHVRCR, "p.u.", "V_\\mathrm{HVRCR}", "High-voltage reactive-current logic threshold"},
              {Wt3g2Parameters::CurHVRCR, "p.u.", "I_\\mathrm{HVRCR}", "Maximum high-voltage reactive current"},
              {Wt3g2Parameters::RIP_LVPL, "p.u./s", "R_{I_p}", "Active-current magnitude rate limit"},
              {Wt3g2Parameters::T_LVPL, "s", "T_\\mathrm{LVPL}", "Voltage sensor time constant"},
              {Wt3g2Parameters::Xeq, "p.u.", "X_\\mathrm{eq}", "Generator effective reactance"},
          }},
          .buses          = {{
              {Wt3g2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Wt3g2SignalInputs::eqcmd, "Internal voltage command"},
              {Wt3g2SignalInputs::ipcmd, "Active-current command, system base"},
          }},
          .outputs        = {{
              {Wt3g2SignalOutputs::ir, "Terminal current, real component"},
              {Wt3g2SignalOutputs::ii, "Terminal current, imaginary component"},
              {Wt3g2SignalOutputs::pbranch, "Active power into the bus"},
              {Wt3g2SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Wt3g2MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Wt3g2MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Wt3g2MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Wt3g2MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Wt3g2MonitorableVariables::eq, "p.u.", "Internal voltage"},
              {Wt3g2MonitorableVariables::delta, "rad", "PLL angle"},
          }},
          .initial_values = {{
              {Wt3g2InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Wt3g2InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Wt3g2InitialValues::in_service, "boolean", "Initial service status"},
              {Wt3g2InitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Wt3g2InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Wt3g2InitialValues::eqcmd, "p.u.", "Internal voltage command"},
              {Wt3g2InitialValues::ipcmd, "p.u.", "Active-current command"},
          }},
      };

      static_assert(WT3G2_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
