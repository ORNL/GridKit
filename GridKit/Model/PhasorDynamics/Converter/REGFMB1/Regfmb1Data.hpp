/**
 * @file Regfmb1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REGFMB1 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the REGFMB1 converter model.
      enum class Regfmb1Parameters : size_t
      {
        mva,       ///< \f$S^\mathrm{base}\f$ Component power base
        wFlag,     ///< \f$s_\omega\f$ Droop frequency flag
        VdrpFlag,  ///< \f$s_\mathrm{Vdrp}\f$ Voltage droop flag
        QVflag,    ///< \f$s_\mathrm{QV}\f$ Reference mode flag
        PQflag,    ///< \f$s_\mathrm{PQ}\f$ Current priority flag
        FFlag,     ///< \f$s_F\f$ Power-frequency droop flag
        ESFlag,    ///< \f$s_\mathrm{ES}\f$ Energy storage flag
        Re,        ///< \f$R_e\f$ Coupling resistance
        Xe,        ///< \f$X_e\f$ Coupling reactance
        mq,        ///< \f$m_q\f$ Voltage droop gain
        kpv,       ///< \f$K_\mathrm{pv}\f$ Voltage-controller proportional gain
        kiv,       ///< \f$K_\mathrm{iv}\f$ Voltage-controller integral gain
        mp,        ///< \f$m_p\f$ Power-frequency droop gain
        Dwmax,     ///< \f$\omega^{\max}\f$ Maximum internal frequency deviation
        Dwmin,     ///< \f$\omega^{\min}\f$ Minimum internal frequency deviation
        kpPLL,     ///< \f$K_\mathrm{ppll}\f$ PLL proportional gain
        kiPLL,     ///< \f$K_\mathrm{ipll}\f$ PLL integral gain
        DwPLLmax,  ///< \f$\omega_\mathrm{PLL}^{\max}\f$ Maximum PLL frequency deviation
        DwPLLmin,  ///< \f$\omega_\mathrm{PLL}^{\min}\f$ Minimum PLL frequency deviation
        Tp,        ///< \f$T_p\f$ Power-frequency droop time constant
        H,         ///< \f$H\f$ Inertia constant
        D1,        ///< \f$D_1\f$ Damping
        D2,        ///< \f$D_2\f$ Transient damping
        wD,        ///< \f$\omega_D\f$ Transient damping washout frequency
        Issmax,    ///< \f$I_\mathrm{ss}^{\max}\f$ Steady-state current limit
        Kf,        ///< \f$K_F\f$ Scale of the current limit on the priority axis
        kI,        ///< \f$K_I\f$ Active-current limiter integral gain
        Ifaultmax, ///< \f$I_\mathrm{fault}^{\max}\f$ Fault-current limit
        Tpf,       ///< \f$T_\mathrm{Pf}\f$ Active-power filter time constant
        TQf,       ///< \f$T_\mathrm{Qf}\f$ Reactive-power filter time constant
        TVf,       ///< \f$T_\mathrm{Vf}\f$ Voltage filter time constant
        TIf,       ///< \f$T_\mathrm{If}\f$ Current filter time constant
        Ke,        ///< \f$K_e\f$ Scale of the negative active-current limit
        Vpllfrz,   ///< \f$V_\mathrm{frz}\f$ Voltage below which the PLL is frozen
      };

      /// Buses for the REGFMB1 converter model.
      enum class Regfmb1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REGFMB1 converter model.
      enum class Regfmb1SignalInputs : size_t
      {
        wref, ///< Optional frequency reference, absolute per unit signal ID
        pref, ///< Optional active-power reference signal ID
        vref, ///< Optional voltage-control reference signal ID
        qref, ///< Optional reactive-power reference signal ID
      };

      /// Signal outputs for the REGFMB1 converter model.
      enum class Regfmb1SignalOutputs : size_t
      {
        speed,   ///< Optional internal frequency deviation signal ID
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Regfmb1MonitorableVariables : size_t
      {
        ir,    ///< Terminal current, real component (system base)
        ii,    ///< Terminal current, imaginary component (system base)
        p,     ///< Active power into the bus (system base)
        q,     ///< Reactive power into the bus (system base)
        speed, ///< Internal frequency deviation
        delta, ///< Internal voltage angle (relative to the synchronous frame)
        e,     ///< Internal voltage magnitude
      };

      /// Initial values for the REGFMB1 converter model.
      enum class Regfmb1InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        speed,      ///< Internal frequency deviation
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        wref,       ///< Frequency reference, absolute per unit
        pref,       ///< Active-power reference
        vref,       ///< Voltage-control reference
        qref,       ///< Reactive-power reference
      };

      /**
       * @brief Model data for REGFMB1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Regfmb1
       */
      template <typename real_type, typename index_type>
      using Regfmb1Data =
          ComponentData<real_type,
                        index_type,
                        Regfmb1Parameters,
                        Regfmb1Buses,
                        Regfmb1SignalInputs,
                        Regfmb1SignalOutputs,
                        Regfmb1MonitorableVariables,
                        Regfmb1InitialValues>;

      /// Type of the manifest of the REGFMB1 data
      using Regfmb1Manifest = ComponentManifest<Regfmb1Parameters,
                                                Regfmb1Buses,
                                                Regfmb1SignalInputs,
                                                Regfmb1SignalOutputs,
                                                Regfmb1MonitorableVariables,
                                                Regfmb1InitialValues>;

      /// Units, symbols and descriptions of the REGFMB1 data
      inline constexpr Regfmb1Manifest REGFMB1_MANIFEST{
          .class_name     = "Regfmb1",
          .description    = "Virtual-synchronous-machine grid-forming inverter model",
          .parameters     = {{
              {Regfmb1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Regfmb1Parameters::wFlag, "boolean", "s_\\omega", "Droop frequency flag"},
              {Regfmb1Parameters::VdrpFlag, "boolean", "s_\\mathrm{Vdrp}", "Voltage droop flag"},
              {Regfmb1Parameters::QVflag, "boolean", "s_\\mathrm{QV}", "Reference mode flag"},
              {Regfmb1Parameters::PQflag, "boolean", "s_\\mathrm{PQ}", "Current priority flag"},
              {Regfmb1Parameters::FFlag, "boolean", "s_F", "Power-frequency droop flag"},
              {Regfmb1Parameters::ESFlag, "boolean", "s_\\mathrm{ES}", "Energy storage flag"},
              {Regfmb1Parameters::Re, "p.u.", "R_e", "Coupling resistance"},
              {Regfmb1Parameters::Xe, "p.u.", "X_e", "Coupling reactance"},
              {Regfmb1Parameters::mq, "p.u.", "m_q", "Voltage droop gain"},
              {Regfmb1Parameters::kpv, "p.u.", "K_\\mathrm{pv}", "Voltage-controller proportional gain"},
              {Regfmb1Parameters::kiv, "p.u./s", "K_\\mathrm{iv}", "Voltage-controller integral gain"},
              {Regfmb1Parameters::mp, "p.u.", "m_p", "Power-frequency droop gain"},
              {Regfmb1Parameters::Dwmax, "p.u.", "\\omega^{\\max}", "Maximum internal frequency deviation"},
              {Regfmb1Parameters::Dwmin, "p.u.", "\\omega^{\\min}", "Minimum internal frequency deviation"},
              {Regfmb1Parameters::kpPLL, "p.u.", "K_\\mathrm{ppll}", "PLL proportional gain"},
              {Regfmb1Parameters::kiPLL, "p.u./s", "K_\\mathrm{ipll}", "PLL integral gain"},
              {Regfmb1Parameters::DwPLLmax, "p.u.", "\\omega_\\mathrm{PLL}^{\\max}", "Maximum PLL frequency deviation"},
              {Regfmb1Parameters::DwPLLmin, "p.u.", "\\omega_\\mathrm{PLL}^{\\min}", "Minimum PLL frequency deviation"},
              {Regfmb1Parameters::Tp, "s", "T_p", "Power-frequency droop time constant"},
              {Regfmb1Parameters::H, "s", "H", "Inertia constant"},
              {Regfmb1Parameters::D1, "p.u.", "D_1", "Damping"},
              {Regfmb1Parameters::D2, "p.u.", "D_2", "Transient damping"},
              {Regfmb1Parameters::wD, "rad/s", "\\omega_D", "Transient damping washout frequency"},
              {Regfmb1Parameters::Issmax, "p.u.", "I_\\mathrm{ss}^{\\max}", "Steady-state current limit"},
              {Regfmb1Parameters::Kf, "p.u.", "K_F", "Scale of the current limit on the priority axis"},
              {Regfmb1Parameters::kI, "rad/s/p.u.", "K_I", "Active-current limiter integral gain"},
              {Regfmb1Parameters::Ifaultmax, "p.u.", "I_\\mathrm{fault}^{\\max}", "Fault-current limit"},
              {Regfmb1Parameters::Tpf, "s", "T_\\mathrm{Pf}", "Active-power filter time constant"},
              {Regfmb1Parameters::TQf, "s", "T_\\mathrm{Qf}", "Reactive-power filter time constant"},
              {Regfmb1Parameters::TVf, "s", "T_\\mathrm{Vf}", "Voltage filter time constant"},
              {Regfmb1Parameters::TIf, "s", "T_\\mathrm{If}", "Current filter time constant"},
              {Regfmb1Parameters::Ke, "p.u.", "K_e", "Scale of the negative active-current limit"},
              {Regfmb1Parameters::Vpllfrz, "p.u.", "V_\\mathrm{frz}", "Voltage below which the PLL is frozen"},
          }},
          .buses          = {{
              {Regfmb1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Regfmb1SignalInputs::wref, "Frequency reference, absolute per unit"},
              {Regfmb1SignalInputs::pref, "Active-power reference, system base"},
              {Regfmb1SignalInputs::vref, "Voltage-control reference"},
              {Regfmb1SignalInputs::qref, "Reactive-power reference, system base"},
          }},
          .outputs        = {{
              {Regfmb1SignalOutputs::speed, "Internal frequency deviation"},
              {Regfmb1SignalOutputs::ir, "Terminal current, real component"},
              {Regfmb1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Regfmb1SignalOutputs::pbranch, "Active power into the bus"},
              {Regfmb1SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Regfmb1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Regfmb1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Regfmb1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Regfmb1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Regfmb1MonitorableVariables::speed, "p.u.", "Internal frequency deviation"},
              {Regfmb1MonitorableVariables::delta, "rad", "Internal voltage angle, relative to the synchronous frame"},
              {Regfmb1MonitorableVariables::e, "p.u.", "Internal voltage magnitude"},
          }},
          .initial_values = {{
              {Regfmb1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Regfmb1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Regfmb1InitialValues::in_service, "boolean", "Initial service status"},
              {Regfmb1InitialValues::speed, "p.u.", "Internal frequency deviation"},
              {Regfmb1InitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Regfmb1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Regfmb1InitialValues::wref, "p.u.", "Frequency reference, absolute per unit"},
              {Regfmb1InitialValues::pref, "p.u.", "Active-power reference"},
              {Regfmb1InitialValues::vref, "p.u.", "Voltage-control reference"},
              {Regfmb1InitialValues::qref, "p.u.", "Reactive-power reference"},
          }},
      };

      static_assert(REGFMB1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
