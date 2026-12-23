/**
 * @file RegccData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REGCC converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the REGCC converter model.
      enum class RegccParameters : size_t
      {
        mva,      ///< \f$S^\mathrm{base}\f$ Component power base
        Tfltr,    ///< \f$T_\mathrm{fltr}\f$ Voltage sensor time constant
        Te,       ///< \f$T_\mathrm{e}\f$ Generator network impedance time constant
        rrpwr,    ///< \f$R_p\f$ Active-current or power magnitude rate limit
        Re,       ///< \f$R_e\f$ Generator effective resistance
        Xe,       ///< \f$X_e\f$ Generator effective reactance
        Iqrmax,   ///< \f$R_q^{\max}\f$ Reactive-current recovery positive rate limit
        Iqrmin,   ///< \f$R_q^{\min}\f$ Reactive-current recovery negative rate limit
        Rateflag, ///< \f$s_R\f$ Rate-limit flag
        Imax,     ///< \f$I^{\max}\f$ Maximum converter current
        DQFlag,   ///< \f$s_\mathrm{DQ}\f$ Current priority flag
        Kip,      ///< \f$K_\mathrm{ip}\f$ Inner current-control proportional gain
        Kii,      ///< \f$K_\mathrm{ii}\f$ Inner current-control integral gain
        Kppll,    ///< \f$K_\mathrm{ppll}\f$ PLL proportional gain
        Kipll,    ///< \f$K_\mathrm{ipll}\f$ PLL integral gain
        wmax,     ///< \f$\omega^{\max}\f$ PLL upper limit
        wmin,     ///< \f$\omega^{\min}\f$ PLL lower limit
        Vdip,     ///< \f$V_\mathrm{dip}\f$ Voltage below which the PLL integrator is frozen
      };

      /// Buses for the REGCC converter model.
      enum class RegccBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REGCC converter model.
      enum class RegccSignalInputs : size_t
      {
        ipcmd, ///< Optional active-current command signal ID
        iqcmd, ///< Optional reactive-current command signal ID
      };

      /// Signal outputs for the REGCC converter model.
      enum class RegccSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class RegccMonitorableVariables : size_t
      {
        ir,    ///< Terminal current, real component (system base)
        ii,    ///< Terminal current, imaginary component (system base)
        p,     ///< Active power into the bus (system base)
        q,     ///< Reactive power into the bus (system base)
        delta, ///< PLL angle
      };

      /// Initial values for the REGCC converter model.
      enum class RegccInitialValues : size_t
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
       * @brief Model data for REGCC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Regcc
       */
      template <typename real_type, typename index_type>
      using RegccData =
          ComponentData<real_type,
                        index_type,
                        RegccParameters,
                        RegccBuses,
                        RegccSignalInputs,
                        RegccSignalOutputs,
                        RegccMonitorableVariables,
                        RegccInitialValues>;

      /// Type of the manifest of the REGCC data
      using RegccManifest = ComponentManifest<RegccParameters,
                                              RegccBuses,
                                              RegccSignalInputs,
                                              RegccSignalOutputs,
                                              RegccMonitorableVariables,
                                              RegccInitialValues>;

      /// Units, symbols and descriptions of the REGCC data
      inline constexpr RegccManifest REGCC_MANIFEST{
          .class_name     = "Regcc",
          .description    = "Generator/converter model with an inner current control loop and a phase-locked loop",
          .parameters     = {{
              {RegccParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {RegccParameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage sensor time constant"},
              {RegccParameters::Te, "s", "T_\\mathrm{e}", "Generator network impedance time constant"},
              {RegccParameters::rrpwr, "p.u./s", "R_p", "Active-current or power magnitude rate limit"},
              {RegccParameters::Re, "p.u.", "R_e", "Generator effective resistance"},
              {RegccParameters::Xe, "p.u.", "X_e", "Generator effective reactance"},
              {RegccParameters::Iqrmax, "p.u./s", "R_q^{\\max}", "Reactive-current recovery positive rate limit"},
              {RegccParameters::Iqrmin, "p.u./s", "R_q^{\\min}", "Reactive-current recovery negative rate limit"},
              {RegccParameters::Rateflag, "boolean", "s_R", "Rate-limit flag"},
              {RegccParameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current"},
              {RegccParameters::DQFlag, "boolean", "s_\\mathrm{DQ}", "Current priority flag"},
              {RegccParameters::Kip, "p.u.", "K_\\mathrm{ip}", "Inner current-control proportional gain"},
              {RegccParameters::Kii, "p.u./s", "K_\\mathrm{ii}", "Inner current-control integral gain"},
              {RegccParameters::Kppll, "rad/s/p.u.", "K_\\mathrm{ppll}", "PLL proportional gain"},
              {RegccParameters::Kipll, "rad/s/p.u./s", "K_\\mathrm{ipll}", "PLL integral gain"},
              {RegccParameters::wmax, "rad/s", "\\omega^{\\max}", "PLL upper limit"},
              {RegccParameters::wmin, "rad/s", "\\omega^{\\min}", "PLL lower limit"},
              {RegccParameters::Vdip, "p.u.", "V_\\mathrm{dip}", "Voltage below which the PLL integrator is frozen"},
          }},
          .buses          = {{
              {RegccBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {RegccSignalInputs::ipcmd, "Active-current command, system base"},
              {RegccSignalInputs::iqcmd, "Reactive-current command, system base"},
          }},
          .outputs        = {{
              {RegccSignalOutputs::ir, "Terminal current, real component"},
              {RegccSignalOutputs::ii, "Terminal current, imaginary component"},
              {RegccSignalOutputs::pbranch, "Active power into the bus"},
              {RegccSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {RegccMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {RegccMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {RegccMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {RegccMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {RegccMonitorableVariables::delta, "rad", "PLL angle"},
          }},
          .initial_values = {{
              {RegccInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {RegccInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {RegccInitialValues::in_service, "boolean", "Initial service status"},
              {RegccInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {RegccInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {RegccInitialValues::ipcmd, "p.u.", "Active-current command"},
              {RegccInitialValues::iqcmd, "p.u.", "Reactive-current command"},
          }},
      };

      static_assert(REGCC_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
