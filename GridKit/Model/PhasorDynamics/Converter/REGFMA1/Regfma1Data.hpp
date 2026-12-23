/**
 * @file Regfma1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REGFMA1 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the REGFMA1 converter model.
      enum class Regfma1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        TPf,    ///< \f$T_\mathrm{Pf}\f$ Active-power filter time constant
        TQf,    ///< \f$T_\mathrm{Qf}\f$ Reactive-power filter time constant
        TVf,    ///< \f$T_\mathrm{Vf}\f$ Voltage filter time constant
        Re,     ///< \f$R_e\f$ Coupling resistance
        Xe,     ///< \f$X_e\f$ Coupling reactance
        Imax,   ///< \f$I^{\max}\f$ Maximum output current
        Emax,   ///< \f$E^{\max}\f$ Maximum internal voltage
        Emin,   ///< \f$E^{\min}\f$ Minimum internal voltage
        Pmax,   ///< \f$P^{\max}\f$ Maximum active power
        Pmin,   ///< \f$P^{\min}\f$ Minimum active power
        Qmax,   ///< \f$Q^{\max}\f$ Maximum reactive power
        Qmin,   ///< \f$Q^{\min}\f$ Minimum reactive power
        Mp,     ///< \f$m_p\f$ Active-power and frequency droop gain
        Mq,     ///< \f$m_q\f$ Reactive-power and voltage droop gain
        Kpv,    ///< \f$K_\mathrm{pv}\f$ Voltage-controller proportional gain
        Kiv,    ///< \f$K_\mathrm{iv}\f$ Voltage-controller integral gain
        Kppmax, ///< \f$K_\mathrm{ppmax}\f$ Active-power limiter proportional gain
        Kipmax, ///< \f$K_\mathrm{ipmax}\f$ Active-power limiter integral gain
        Kpqmax, ///< \f$K_\mathrm{pqmax}\f$ Reactive-power limiter proportional gain
        Kiqmax, ///< \f$K_\mathrm{iqmax}\f$ Reactive-power limiter integral gain
        Vflag,  ///< \f$s_V\f$ Voltage-controller flag
        QVflag, ///< \f$s_\mathrm{QV}\f$ Reference mode flag
      };

      /// Buses for the REGFMA1 converter model.
      enum class Regfma1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REGFMA1 converter model.
      enum class Regfma1SignalInputs : size_t
      {
        pref, ///< Optional active-power reference signal ID
        vref, ///< Optional voltage-control reference signal ID
        qref, ///< Optional reactive-power reference signal ID
      };

      /// Signal outputs for the REGFMA1 converter model.
      enum class Regfma1SignalOutputs : size_t
      {
        speed,   ///< Optional frequency deviation signal ID
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Regfma1MonitorableVariables : size_t
      {
        ir,    ///< Terminal current, real component (system base)
        ii,    ///< Terminal current, imaginary component (system base)
        p,     ///< Active power into the bus (system base)
        q,     ///< Reactive power into the bus (system base)
        speed, ///< Frequency deviation
        delta, ///< Internal voltage angle
        e,     ///< Internal voltage magnitude
      };

      /// Initial values for the REGFMA1 converter model.
      enum class Regfma1InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        speed,      ///< Frequency deviation
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        pref,       ///< Active-power reference
        vref,       ///< Voltage-control reference
        qref,       ///< Reactive-power reference
      };

      /**
       * @brief Model data for REGFMA1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Regfma1
       */
      template <typename real_type, typename index_type>
      using Regfma1Data =
          ComponentData<real_type,
                        index_type,
                        Regfma1Parameters,
                        Regfma1Buses,
                        Regfma1SignalInputs,
                        Regfma1SignalOutputs,
                        Regfma1MonitorableVariables,
                        Regfma1InitialValues>;

      /// Type of the manifest of the REGFMA1 data
      using Regfma1Manifest = ComponentManifest<Regfma1Parameters,
                                                Regfma1Buses,
                                                Regfma1SignalInputs,
                                                Regfma1SignalOutputs,
                                                Regfma1MonitorableVariables,
                                                Regfma1InitialValues>;

      /// Units, symbols and descriptions of the REGFMA1 data
      inline constexpr Regfma1Manifest REGFMA1_MANIFEST{
          .class_name     = "Regfma1",
          .description    = "Droop-controlled grid-forming inverter model",
          .parameters     = {{
              {Regfma1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Regfma1Parameters::TPf, "s", "T_\\mathrm{Pf}", "Active-power filter time constant"},
              {Regfma1Parameters::TQf, "s", "T_\\mathrm{Qf}", "Reactive-power filter time constant"},
              {Regfma1Parameters::TVf, "s", "T_\\mathrm{Vf}", "Voltage filter time constant"},
              {Regfma1Parameters::Re, "p.u.", "R_e", "Coupling resistance"},
              {Regfma1Parameters::Xe, "p.u.", "X_e", "Coupling reactance"},
              {Regfma1Parameters::Imax, "p.u.", "I^{\\max}", "Maximum output current"},
              {Regfma1Parameters::Emax, "p.u.", "E^{\\max}", "Maximum internal voltage"},
              {Regfma1Parameters::Emin, "p.u.", "E^{\\min}", "Minimum internal voltage"},
              {Regfma1Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum active power"},
              {Regfma1Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum active power"},
              {Regfma1Parameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive power"},
              {Regfma1Parameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive power"},
              {Regfma1Parameters::Mp, "p.u.", "m_p", "Active-power and frequency droop gain"},
              {Regfma1Parameters::Mq, "p.u.", "m_q", "Reactive-power and voltage droop gain"},
              {Regfma1Parameters::Kpv, "p.u.", "K_\\mathrm{pv}", "Voltage-controller proportional gain"},
              {Regfma1Parameters::Kiv, "p.u./s", "K_\\mathrm{iv}", "Voltage-controller integral gain"},
              {Regfma1Parameters::Kppmax, "p.u.", "K_\\mathrm{ppmax}", "Active-power limiter proportional gain"},
              {Regfma1Parameters::Kipmax, "p.u./s", "K_\\mathrm{ipmax}", "Active-power limiter integral gain"},
              {Regfma1Parameters::Kpqmax, "p.u.", "K_\\mathrm{pqmax}", "Reactive-power limiter proportional gain"},
              {Regfma1Parameters::Kiqmax, "p.u./s", "K_\\mathrm{iqmax}", "Reactive-power limiter integral gain"},
              {Regfma1Parameters::Vflag, "boolean", "s_V", "Voltage-controller flag"},
              {Regfma1Parameters::QVflag, "boolean", "s_\\mathrm{QV}", "Reference mode flag"},
          }},
          .buses          = {{
              {Regfma1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Regfma1SignalInputs::pref, "Active-power reference, system base"},
              {Regfma1SignalInputs::vref, "Voltage-control reference"},
              {Regfma1SignalInputs::qref, "Reactive-power reference, system base"},
          }},
          .outputs        = {{
              {Regfma1SignalOutputs::speed, "Frequency deviation"},
              {Regfma1SignalOutputs::ir, "Terminal current, real component"},
              {Regfma1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Regfma1SignalOutputs::pbranch, "Active power into the bus"},
              {Regfma1SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Regfma1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Regfma1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Regfma1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Regfma1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Regfma1MonitorableVariables::speed, "p.u.", "Frequency deviation"},
              {Regfma1MonitorableVariables::delta, "rad", "Internal voltage angle"},
              {Regfma1MonitorableVariables::e, "p.u.", "Internal voltage magnitude"},
          }},
          .initial_values = {{
              {Regfma1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Regfma1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Regfma1InitialValues::in_service, "boolean", "Initial service status"},
              {Regfma1InitialValues::speed, "p.u.", "Frequency deviation"},
              {Regfma1InitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Regfma1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Regfma1InitialValues::pref, "p.u.", "Active-power reference"},
              {Regfma1InitialValues::vref, "p.u.", "Voltage-control reference"},
              {Regfma1InitialValues::qref, "p.u.", "Reactive-power reference"},
          }},
      };

      static_assert(REGFMA1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
