/**
 * @file DeraData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the DERA converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the DERA converter model.
      enum class DeraParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{base}\f$ Component power base
        PfFlag,    ///< \f$s_\mathrm{PF}\f$ Power-factor control flag
        FreqFlag,  ///< \f$s_\mathrm{freq}\f$ Active-power control flag
        PQFlag,    ///< \f$s_\mathrm{PQ}\f$ Current priority flag
        TypeFlag,  ///< \f$s_\mathrm{gen}\f$ Unit type
        VtripFlag, ///< \f$s_\mathrm{trip}\f$ Voltage cut-out flag
        FtripFlag, ///< \f$s_\mathrm{ftrip}\f$ Frequency relay flag
        Trv,       ///< \f$T_\mathrm{rv}\f$ Voltage filter time constant
        Trf,       ///< \f$T_\mathrm{rf}\f$ Frequency filter time constant
        dbd1,      ///< \f$D_1\f$ Lower voltage deadband threshold
        dbd2,      ///< \f$D_2\f$ Upper voltage deadband threshold
        Kqv,       ///< \f$K_\mathrm{qv}\f$ Reactive-current injection gain
        Vref0,     ///< \f$V_\mathrm{ref0}\f$ Voltage reference
        Tp,        ///< \f$T_\mathrm{p}\f$ Active-power filter time constant
        Tiq,       ///< \f$T_\mathrm{iq}\f$ Reactive-current control time constant
        Ddn,       ///< \f$D_\mathrm{dn}\f$ Droop gain above the reference frequency
        Dup,       ///< \f$D_\mathrm{up}\f$ Droop gain below the reference frequency
        fdbd1,     ///< \f$D_\mathrm{bd1}^f\f$ Lower frequency deadband threshold
        fdbd2,     ///< \f$D_\mathrm{bd2}^f\f$ Upper frequency deadband threshold
        femax,     ///< \f$e_P^{\max}\f$ Maximum active-loop error
        femin,     ///< \f$e_P^{\min}\f$ Minimum active-loop error
        Pmax,      ///< \f$P^{\max}\f$ Maximum active-power order
        Pmin,      ///< \f$P^{\min}\f$ Minimum active-power order
        dPmax,     ///< \f$R_P^{\max}\f$ Maximum rate of the active-power order
        dPmin,     ///< \f$R_P^{\min}\f$ Minimum rate of the active-power order
        Tpord,     ///< \f$T_\mathrm{pord}\f$ Active-power order lag time constant
        Kpg,       ///< \f$K_\mathrm{pg}\f$ Active-loop proportional gain
        Kig,       ///< \f$K_\mathrm{ig}\f$ Active-loop integral gain
        Imax,      ///< \f$I^{\max}\f$ Maximum current
        Vl0,       ///< \f$V_{l0}\f$ Low voltage of full cut-out
        Vl1,       ///< \f$V_{l1}\f$ Low voltage below which cut-out starts
        Vh0,       ///< \f$V_{h0}\f$ High voltage of full cut-out
        Vh1,       ///< \f$V_{h1}\f$ High voltage above which cut-out starts
        Vrfrac,    ///< \f$r_V\f$ Fraction that reconnects after a voltage cut-out
        Tv,        ///< \f$T_v\f$ Cut-out lag time constant
        Tg,        ///< \f$T_\mathrm{g}\f$ Current-command lag time constant
        rrpwr,     ///< \f$R_p\f$ Active-current magnitude rate limit
        Iqh1,      ///< \f$I_{qh1}\f$ Maximum injected reactive current
        Iql1,      ///< \f$I_{ql1}\f$ Minimum injected reactive current
      };

      /// Buses for the DERA converter model.
      enum class DeraBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the DERA converter model.
      enum class DeraSignalInputs : size_t
      {
        freq,    ///< Optional bus frequency, absolute per unit signal ID
        freqref, ///< Optional frequency reference, absolute per unit signal ID
        pref,    ///< Optional active-power reference signal ID
        qref,    ///< Optional reactive-power reference signal ID
        pfaref,  ///< Optional power-factor angle reference signal ID
      };

      /// Signal outputs for the DERA converter model.
      enum class DeraSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class DeraMonitorableVariables : size_t
      {
        ir,   ///< Terminal current, real component (system base)
        ii,   ///< Terminal current, imaginary component (system base)
        p,    ///< Active power into the bus (system base)
        q,    ///< Reactive power into the bus (system base)
        ip,   ///< Active current (component base)
        iq,   ///< Reactive current (component base)
        mult, ///< Connected fraction
        pord, ///< Active-power order (component base)
      };

      /// Initial values for the DERA converter model.
      enum class DeraInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        freq,       ///< Bus frequency, absolute per unit
        freqref,    ///< Frequency reference, absolute per unit
        pref,       ///< Active-power reference
        qref,       ///< Reactive-power reference
        pfaref,     ///< Power-factor angle reference
      };

      /**
       * @brief Model data for DERA: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Dera
       */
      template <typename real_type, typename index_type>
      using DeraData =
          ComponentData<real_type,
                        index_type,
                        DeraParameters,
                        DeraBuses,
                        DeraSignalInputs,
                        DeraSignalOutputs,
                        DeraMonitorableVariables,
                        DeraInitialValues>;

      /// Type of the manifest of the DERA data
      using DeraManifest = ComponentManifest<DeraParameters,
                                             DeraBuses,
                                             DeraSignalInputs,
                                             DeraSignalOutputs,
                                             DeraMonitorableVariables,
                                             DeraInitialValues>;

      /// Units, symbols and descriptions of the DERA data
      inline constexpr DeraManifest DERA_MANIFEST{
          .class_name     = "Dera",
          .description    = "Aggregate distributed-energy-resource model",
          .parameters     = {{
              {DeraParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {DeraParameters::PfFlag, "boolean", "s_\\mathrm{PF}", "Power-factor control flag"},
              {DeraParameters::FreqFlag, "boolean", "s_\\mathrm{freq}", "Active-power control flag"},
              {DeraParameters::PQFlag, "boolean", "s_\\mathrm{PQ}", "Current priority flag"},
              {DeraParameters::TypeFlag, "boolean", "s_\\mathrm{gen}", "Unit type"},
              {DeraParameters::VtripFlag, "boolean", "s_\\mathrm{trip}", "Voltage cut-out flag"},
              {DeraParameters::FtripFlag, "boolean", "s_\\mathrm{ftrip}", "Frequency relay flag"},
              {DeraParameters::Trv, "s", "T_\\mathrm{rv}", "Voltage filter time constant"},
              {DeraParameters::Trf, "s", "T_\\mathrm{rf}", "Frequency filter time constant"},
              {DeraParameters::dbd1, "p.u.", "D_1", "Lower voltage deadband threshold"},
              {DeraParameters::dbd2, "p.u.", "D_2", "Upper voltage deadband threshold"},
              {DeraParameters::Kqv, "p.u.", "K_\\mathrm{qv}", "Reactive-current injection gain"},
              {DeraParameters::Vref0, "p.u.", "V_\\mathrm{ref0}", "Voltage reference"},
              {DeraParameters::Tp, "s", "T_\\mathrm{p}", "Active-power filter time constant"},
              {DeraParameters::Tiq, "s", "T_\\mathrm{iq}", "Reactive-current control time constant"},
              {DeraParameters::Ddn, "p.u.", "D_\\mathrm{dn}", "Droop gain above the reference frequency"},
              {DeraParameters::Dup, "p.u.", "D_\\mathrm{up}", "Droop gain below the reference frequency"},
              {DeraParameters::fdbd1, "p.u.", "D_\\mathrm{bd1}^f", "Lower frequency deadband threshold"},
              {DeraParameters::fdbd2, "p.u.", "D_\\mathrm{bd2}^f", "Upper frequency deadband threshold"},
              {DeraParameters::femax, "p.u.", "e_P^{\\max}", "Maximum active-loop error"},
              {DeraParameters::femin, "p.u.", "e_P^{\\min}", "Minimum active-loop error"},
              {DeraParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power order"},
              {DeraParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power order"},
              {DeraParameters::dPmax, "p.u./s", "R_P^{\\max}", "Maximum rate of the active-power order"},
              {DeraParameters::dPmin, "p.u./s", "R_P^{\\min}", "Minimum rate of the active-power order"},
              {DeraParameters::Tpord, "s", "T_\\mathrm{pord}", "Active-power order lag time constant"},
              {DeraParameters::Kpg, "p.u.", "K_\\mathrm{pg}", "Active-loop proportional gain"},
              {DeraParameters::Kig, "p.u./s", "K_\\mathrm{ig}", "Active-loop integral gain"},
              {DeraParameters::Imax, "p.u.", "I^{\\max}", "Maximum current"},
              {DeraParameters::Vl0, "p.u.", "V_{l0}", "Low voltage of full cut-out"},
              {DeraParameters::Vl1, "p.u.", "V_{l1}", "Low voltage below which cut-out starts"},
              {DeraParameters::Vh0, "p.u.", "V_{h0}", "High voltage of full cut-out"},
              {DeraParameters::Vh1, "p.u.", "V_{h1}", "High voltage above which cut-out starts"},
              {DeraParameters::Vrfrac, "-", "r_V", "Fraction that reconnects after a voltage cut-out"},
              {DeraParameters::Tv, "s", "T_v", "Cut-out lag time constant"},
              {DeraParameters::Tg, "s", "T_\\mathrm{g}", "Current-command lag time constant"},
              {DeraParameters::rrpwr, "p.u./s", "R_p", "Active-current magnitude rate limit"},
              {DeraParameters::Iqh1, "p.u.", "I_{qh1}", "Maximum injected reactive current"},
              {DeraParameters::Iql1, "p.u.", "I_{ql1}", "Minimum injected reactive current"},
          }},
          .buses          = {{
              {DeraBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {DeraSignalInputs::freq, "Bus frequency, absolute per unit"},
              {DeraSignalInputs::freqref, "Frequency reference, absolute per unit"},
              {DeraSignalInputs::pref, "Active-power reference, system base"},
              {DeraSignalInputs::qref, "Reactive-power reference, system base"},
              {DeraSignalInputs::pfaref, "Power-factor angle reference"},
          }},
          .outputs        = {{
              {DeraSignalOutputs::ir, "Terminal current, real component"},
              {DeraSignalOutputs::ii, "Terminal current, imaginary component"},
              {DeraSignalOutputs::pbranch, "Active power into the bus"},
              {DeraSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {DeraMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {DeraMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {DeraMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {DeraMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {DeraMonitorableVariables::ip, "p.u.", "Active current, component base"},
              {DeraMonitorableVariables::iq, "p.u.", "Reactive current, component base"},
              {DeraMonitorableVariables::mult, "-", "Connected fraction"},
              {DeraMonitorableVariables::pord, "p.u.", "Active-power order, component base"},
          }},
          .initial_values = {{
              {DeraInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {DeraInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {DeraInitialValues::in_service, "boolean", "Initial service status"},
              {DeraInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {DeraInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {DeraInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
              {DeraInitialValues::freqref, "p.u.", "Frequency reference, absolute per unit"},
              {DeraInitialValues::pref, "p.u.", "Active-power reference"},
              {DeraInitialValues::qref, "p.u.", "Reactive-power reference"},
              {DeraInitialValues::pfaref, "rad", "Power-factor angle reference"},
          }},
      };

      static_assert(DERA_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
