/**
 * @file Regfmc1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REGFMC1 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the REGFMC1 converter model.
      enum class Regfmc1Parameters : size_t
      {
        mva,        ///< \f$S^\mathrm{base}\f$ Component power base
        FFlag,      ///< \f$s_F\f$ Active-power and frequency droop flag
        Vflag,      ///< \f$s_V\f$ Voltage droop flag
        PQFlag,     ///< \f$s_\mathrm{PQ}\f$ Current priority of the grid-following branch
        Re,         ///< \f$R_e\f$ Virtual resistance
        Xe,         ///< \f$X_e\f$ Virtual reactance
        Mq,         ///< \f$m_q\f$ Reactive-current and voltage droop gain
        KpE,        ///< \f$K_\mathrm{pE}\f$ Voltage-controller proportional gain
        KiE,        ///< \f$K_\mathrm{iE}\f$ Voltage-controller integral gain
        DEmax,      ///< \f$\Delta E^{\max}\f$ Maximum voltage-controller output
        DEmin,      ///< \f$\Delta E^{\min}\f$ Minimum voltage-controller output
        DPDmax,     ///< \f$\Delta P_D^{\max}\f$ Maximum damping power
        DPDmin,     ///< \f$\Delta P_D^{\min}\f$ Minimum damping power
        TVr,        ///< \f$T_\mathrm{Vr}\f$ Voltage-reference filter time constant
        TVSM,       ///< \f$T_\mathrm{VSM}\f$ Internal-voltage lag time constant
        DPGFMmax,   ///< \f$\Delta P_\mathrm{GFM}^{\max}\f$ Maximum droop power
        DPGFMmin,   ///< \f$\Delta P_\mathrm{GFM}^{\min}\f$ Minimum droop power
        Twr,        ///< \f$T_{\omega\mathrm{r}}\f$ Frequency-reference filter time constant
        Twm,        ///< \f$T_{\omega\mathrm{m}}\f$ Internal-frequency filter time constant
        Mp,         ///< \f$m_p\f$ Active-power and frequency droop gain
        Dwmax,      ///< \f$\omega^{\max}\f$ Maximum internal frequency deviation
        Dwmin,      ///< \f$\omega^{\min}\f$ Minimum internal frequency deviation
        H,          ///< \f$H\f$ Inertia constant
        D1,         ///< \f$D_1\f$ Damping gain
        D2,         ///< \f$D_2\f$ Transient damping gain
        wD,         ///< \f$\omega_D\f$ Corner frequency of the transient damping
        TVf,        ///< \f$T_\mathrm{Vf}\f$ Voltage filter time constant
        TPf,        ///< \f$T_\mathrm{Pf}\f$ Active-power filter time constant
        TIf,        ///< \f$T_\mathrm{If}\f$ Reactive-current filter time constant
        Vmin,       ///< \f$V^{\min}\f$ Minimum voltage of the current-command divisor
        Vref0,      ///< \f$V_\mathrm{ref0}\f$ Voltage reference of the grid-following branch
        dbVL1,      ///< \f$D_{V\mathrm{L}}\f$ Lower voltage deadband threshold
        dbVH1,      ///< \f$D_{V\mathrm{H}}\f$ Upper voltage deadband threshold
        Kqv,        ///< \f$K_\mathrm{qv}\f$ Voltage-control gain of the grid-following branch
        Imax,       ///< \f$I^{\max}\f$ Maximum terminal current
        Kf,         ///< \f$K_f\f$ Priority-current limit factor
        PcmdGFLmax, ///< \f$P_\mathrm{GFL}^{\max}\f$ Maximum active-power command of the grid-following branch
        PcmdGFLmin, ///< \f$P_\mathrm{GFL}^{\min}\f$ Minimum active-power command of the grid-following branch
        QcmdGFLmax, ///< \f$Q_\mathrm{GFL}^{\max}\f$ Maximum reactive-power command of the grid-following branch
        QcmdGFLmin, ///< \f$Q_\mathrm{GFL}^{\min}\f$ Minimum reactive-power command of the grid-following branch
      };

      /// Buses for the REGFMC1 converter model.
      enum class Regfmc1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REGFMC1 converter model.
      enum class Regfmc1SignalInputs : size_t
      {
        vref,    ///< Optional voltage reference of the grid-forming branch signal ID
        wref,    ///< Optional frequency reference of the grid-forming branch, absolute per unit signal ID
        pcmdgfl, ///< Optional active-power command of the grid-following branch signal ID
        qcmdgfl, ///< Optional reactive-power command of the grid-following branch signal ID
      };

      /// Signal outputs for the REGFMC1 converter model.
      enum class Regfmc1SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
        vterm,   ///< Optional terminal voltage magnitude signal ID
        speed,   ///< Optional internal frequency deviation signal ID
      };

      /// Variables available through the monitor interface.
      enum class Regfmc1MonitorableVariables : size_t
      {
        ir,    ///< Terminal current, real component (system base)
        ii,    ///< Terminal current, imaginary component (system base)
        p,     ///< Active power into the bus (system base)
        q,     ///< Reactive power into the bus (system base)
        vterm, ///< Terminal voltage magnitude
        speed, ///< Internal frequency deviation
        delta, ///< Internal voltage angle
        e,     ///< Internal voltage magnitude
        ipgfl, ///< Active current of the grid-following branch (component base)
        iqgfl, ///< Reactive current of the grid-following branch (component base)
      };

      /// Initial values for the REGFMC1 converter model.
      enum class Regfmc1InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        vterm,      ///< Terminal voltage magnitude
        speed,      ///< Internal frequency deviation
        vref,       ///< Voltage reference of the grid-forming branch
        wref,       ///< Frequency reference of the grid-forming branch, absolute per unit
        pcmdgfl,    ///< Active-power command of the grid-following branch
        qcmdgfl,    ///< Reactive-power command of the grid-following branch
      };

      /**
       * @brief Model data for REGFMC1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Regfmc1
       */
      template <typename real_type, typename index_type>
      using Regfmc1Data =
          ComponentData<real_type,
                        index_type,
                        Regfmc1Parameters,
                        Regfmc1Buses,
                        Regfmc1SignalInputs,
                        Regfmc1SignalOutputs,
                        Regfmc1MonitorableVariables,
                        Regfmc1InitialValues>;

      /// Type of the manifest of the REGFMC1 data
      using Regfmc1Manifest = ComponentManifest<Regfmc1Parameters,
                                                Regfmc1Buses,
                                                Regfmc1SignalInputs,
                                                Regfmc1SignalOutputs,
                                                Regfmc1MonitorableVariables,
                                                Regfmc1InitialValues>;

      /// Units, symbols and descriptions of the REGFMC1 data
      inline constexpr Regfmc1Manifest REGFMC1_MANIFEST{
          .class_name     = "Regfmc1",
          .description    = "Grid-forming inverter model with hybrid control",
          .parameters     = {{
              {Regfmc1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Regfmc1Parameters::FFlag, "boolean", "s_F", "Active-power and frequency droop flag"},
              {Regfmc1Parameters::Vflag, "boolean", "s_V", "Voltage droop flag"},
              {Regfmc1Parameters::PQFlag, "boolean", "s_\\mathrm{PQ}", "Current priority of the grid-following branch"},
              {Regfmc1Parameters::Re, "p.u.", "R_e", "Virtual resistance"},
              {Regfmc1Parameters::Xe, "p.u.", "X_e", "Virtual reactance"},
              {Regfmc1Parameters::Mq, "p.u.", "m_q", "Reactive-current and voltage droop gain"},
              {Regfmc1Parameters::KpE, "p.u.", "K_\\mathrm{pE}", "Voltage-controller proportional gain"},
              {Regfmc1Parameters::KiE, "p.u./s", "K_\\mathrm{iE}", "Voltage-controller integral gain"},
              {Regfmc1Parameters::DEmax, "p.u.", "\\Delta E^{\\max}", "Maximum voltage-controller output"},
              {Regfmc1Parameters::DEmin, "p.u.", "\\Delta E^{\\min}", "Minimum voltage-controller output"},
              {Regfmc1Parameters::DPDmax, "p.u.", "\\Delta P_D^{\\max}", "Maximum damping power"},
              {Regfmc1Parameters::DPDmin, "p.u.", "\\Delta P_D^{\\min}", "Minimum damping power"},
              {Regfmc1Parameters::TVr, "s", "T_\\mathrm{Vr}", "Voltage-reference filter time constant"},
              {Regfmc1Parameters::TVSM, "s", "T_\\mathrm{VSM}", "Internal-voltage lag time constant"},
              {Regfmc1Parameters::DPGFMmax, "p.u.", "\\Delta P_\\mathrm{GFM}^{\\max}", "Maximum droop power"},
              {Regfmc1Parameters::DPGFMmin, "p.u.", "\\Delta P_\\mathrm{GFM}^{\\min}", "Minimum droop power"},
              {Regfmc1Parameters::Twr, "s", "T_{\\omega\\mathrm{r}}", "Frequency-reference filter time constant"},
              {Regfmc1Parameters::Twm, "s", "T_{\\omega\\mathrm{m}}", "Internal-frequency filter time constant"},
              {Regfmc1Parameters::Mp, "p.u.", "m_p", "Active-power and frequency droop gain"},
              {Regfmc1Parameters::Dwmax, "p.u.", "\\omega^{\\max}", "Maximum internal frequency deviation"},
              {Regfmc1Parameters::Dwmin, "p.u.", "\\omega^{\\min}", "Minimum internal frequency deviation"},
              {Regfmc1Parameters::H, "s", "H", "Inertia constant"},
              {Regfmc1Parameters::D1, "p.u.", "D_1", "Damping gain"},
              {Regfmc1Parameters::D2, "p.u.", "D_2", "Transient damping gain"},
              {Regfmc1Parameters::wD, "rad/s", "\\omega_D", "Corner frequency of the transient damping"},
              {Regfmc1Parameters::TVf, "s", "T_\\mathrm{Vf}", "Voltage filter time constant"},
              {Regfmc1Parameters::TPf, "s", "T_\\mathrm{Pf}", "Active-power filter time constant"},
              {Regfmc1Parameters::TIf, "s", "T_\\mathrm{If}", "Reactive-current filter time constant"},
              {Regfmc1Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage of the current-command divisor"},
              {Regfmc1Parameters::Vref0, "p.u.", "V_\\mathrm{ref0}", "Voltage reference of the grid-following branch"},
              {Regfmc1Parameters::dbVL1, "p.u.", "D_{V\\mathrm{L}}", "Lower voltage deadband threshold"},
              {Regfmc1Parameters::dbVH1, "p.u.", "D_{V\\mathrm{H}}", "Upper voltage deadband threshold"},
              {Regfmc1Parameters::Kqv, "p.u.", "K_\\mathrm{qv}", "Voltage-control gain of the grid-following branch"},
              {Regfmc1Parameters::Imax, "p.u.", "I^{\\max}", "Maximum terminal current"},
              {Regfmc1Parameters::Kf, "p.u.", "K_f", "Priority-current limit factor"},
              {Regfmc1Parameters::PcmdGFLmax, "p.u.", "P_\\mathrm{GFL}^{\\max}", "Maximum active-power command of the grid-following branch"},
              {Regfmc1Parameters::PcmdGFLmin, "p.u.", "P_\\mathrm{GFL}^{\\min}", "Minimum active-power command of the grid-following branch"},
              {Regfmc1Parameters::QcmdGFLmax, "p.u.", "Q_\\mathrm{GFL}^{\\max}", "Maximum reactive-power command of the grid-following branch"},
              {Regfmc1Parameters::QcmdGFLmin, "p.u.", "Q_\\mathrm{GFL}^{\\min}", "Minimum reactive-power command of the grid-following branch"},
          }},
          .buses          = {{
              {Regfmc1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Regfmc1SignalInputs::vref, "Voltage reference of the grid-forming branch"},
              {Regfmc1SignalInputs::wref, "Frequency reference of the grid-forming branch, absolute per unit"},
              {Regfmc1SignalInputs::pcmdgfl, "Active-power command of the grid-following branch, system base"},
              {Regfmc1SignalInputs::qcmdgfl, "Reactive-power command of the grid-following branch, system base"},
          }},
          .outputs        = {{
              {Regfmc1SignalOutputs::ir, "Terminal current, real component"},
              {Regfmc1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Regfmc1SignalOutputs::pbranch, "Active power into the bus"},
              {Regfmc1SignalOutputs::qbranch, "Reactive power into the bus"},
              {Regfmc1SignalOutputs::vterm, "Terminal voltage magnitude"},
              {Regfmc1SignalOutputs::speed, "Internal frequency deviation"},
          }},
          .monitors       = {{
              {Regfmc1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Regfmc1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Regfmc1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Regfmc1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Regfmc1MonitorableVariables::vterm, "p.u.", "Terminal voltage magnitude"},
              {Regfmc1MonitorableVariables::speed, "p.u.", "Internal frequency deviation"},
              {Regfmc1MonitorableVariables::delta, "rad", "Internal voltage angle"},
              {Regfmc1MonitorableVariables::e, "p.u.", "Internal voltage magnitude"},
              {Regfmc1MonitorableVariables::ipgfl, "p.u.", "Active current of the grid-following branch, component base"},
              {Regfmc1MonitorableVariables::iqgfl, "p.u.", "Reactive current of the grid-following branch, component base"},
          }},
          .initial_values = {{
              {Regfmc1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Regfmc1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Regfmc1InitialValues::in_service, "boolean", "Initial service status"},
              {Regfmc1InitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Regfmc1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Regfmc1InitialValues::vterm, "p.u.", "Terminal voltage magnitude"},
              {Regfmc1InitialValues::speed, "p.u.", "Internal frequency deviation"},
              {Regfmc1InitialValues::vref, "p.u.", "Voltage reference of the grid-forming branch"},
              {Regfmc1InitialValues::wref, "p.u.", "Frequency reference of the grid-forming branch, absolute per unit"},
              {Regfmc1InitialValues::pcmdgfl, "p.u.", "Active-power command of the grid-following branch"},
              {Regfmc1InitialValues::qcmdgfl, "p.u.", "Reactive-power command of the grid-following branch"},
          }},
      };

      static_assert(REGFMC1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
