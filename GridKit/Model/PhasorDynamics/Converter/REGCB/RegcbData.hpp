/**
 * @file RegcbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REGCB converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the REGCB converter model.
      enum class RegcbParameters : size_t
      {
        mva,      ///< \f$S^\mathrm{base}\f$ Component power base
        Tfltr,    ///< \f$T_\mathrm{fltr}\f$ Voltage sensor time constant
        Tg,       ///< \f$T_\mathrm{g}\f$ Current-command lag time constant
        Te,       ///< \f$T_\mathrm{e}\f$ Generator network impedance time constant
        rrpwr,    ///< \f$R_p\f$ Active-current or power magnitude rate limit
        Re,       ///< \f$R_e\f$ Generator effective resistance
        Xe,       ///< \f$X_e\f$ Generator effective reactance
        Iqrmax,   ///< \f$R_q^{\max}\f$ Reactive-current recovery positive rate limit
        Iqrmin,   ///< \f$R_q^{\min}\f$ Reactive-current recovery negative rate limit
        Rateflag, ///< \f$s_R\f$ Rate-limit flag
        Imax,     ///< \f$I^{\max}\f$ Maximum converter current
        DQFlag,   ///< \f$s_\mathrm{DQ}\f$ Current priority flag
      };

      /// Buses for the REGCB converter model.
      enum class RegcbBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REGCB converter model.
      enum class RegcbSignalInputs : size_t
      {
        ipcmd, ///< Optional active-current command signal ID
        iqcmd, ///< Optional reactive-current command signal ID
      };

      /// Signal outputs for the REGCB converter model.
      enum class RegcbSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class RegcbMonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
      };

      /// Initial values for the REGCB converter model.
      enum class RegcbInitialValues : size_t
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
       * @brief Model data for REGCB: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Regcb
       */
      template <typename real_type, typename index_type>
      using RegcbData =
          ComponentData<real_type,
                        index_type,
                        RegcbParameters,
                        RegcbBuses,
                        RegcbSignalInputs,
                        RegcbSignalOutputs,
                        RegcbMonitorableVariables,
                        RegcbInitialValues>;

      /// Type of the manifest of the REGCB data
      using RegcbManifest = ComponentManifest<RegcbParameters,
                                              RegcbBuses,
                                              RegcbSignalInputs,
                                              RegcbSignalOutputs,
                                              RegcbMonitorableVariables,
                                              RegcbInitialValues>;

      /// Units, symbols and descriptions of the REGCB data
      inline constexpr RegcbManifest REGCB_MANIFEST{
          .class_name     = "Regcb",
          .description    = "Generator/converter model with a voltage-source interface",
          .parameters     = {{
              {RegcbParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {RegcbParameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage sensor time constant"},
              {RegcbParameters::Tg, "s", "T_\\mathrm{g}", "Current-command lag time constant"},
              {RegcbParameters::Te, "s", "T_\\mathrm{e}", "Generator network impedance time constant"},
              {RegcbParameters::rrpwr, "p.u./s", "R_p", "Active-current or power magnitude rate limit"},
              {RegcbParameters::Re, "p.u.", "R_e", "Generator effective resistance"},
              {RegcbParameters::Xe, "p.u.", "X_e", "Generator effective reactance"},
              {RegcbParameters::Iqrmax, "p.u./s", "R_q^{\\max}", "Reactive-current recovery positive rate limit"},
              {RegcbParameters::Iqrmin, "p.u./s", "R_q^{\\min}", "Reactive-current recovery negative rate limit"},
              {RegcbParameters::Rateflag, "boolean", "s_R", "Rate-limit flag"},
              {RegcbParameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current"},
              {RegcbParameters::DQFlag, "boolean", "s_\\mathrm{DQ}", "Current priority flag"},
          }},
          .buses          = {{
              {RegcbBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {RegcbSignalInputs::ipcmd, "Active-current command, system base"},
              {RegcbSignalInputs::iqcmd, "Reactive-current command, system base"},
          }},
          .outputs        = {{
              {RegcbSignalOutputs::ir, "Terminal current, real component"},
              {RegcbSignalOutputs::ii, "Terminal current, imaginary component"},
              {RegcbSignalOutputs::pbranch, "Active power into the bus"},
              {RegcbSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {RegcbMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {RegcbMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {RegcbMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {RegcbMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
          }},
          .initial_values = {{
              {RegcbInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {RegcbInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {RegcbInitialValues::in_service, "boolean", "Initial service status"},
              {RegcbInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {RegcbInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {RegcbInitialValues::ipcmd, "p.u.", "Active-current command"},
              {RegcbInitialValues::iqcmd, "p.u.", "Reactive-current command"},
          }},
      };

      static_assert(REGCB_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
