/**
 * @file ReeccData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REECC electrical control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the REECC electrical control model.
      enum class ReeccParameters : size_t
      {
        PfFlag,  ///< \f$s_\mathrm{pf}\f$ Power-factor control flag
        VFlag,   ///< \f$s_V\f$ Voltage control flag
        QFlag,   ///< \f$s_Q\f$ Reactive control flag
        Pqflag,  ///< \f$s_\mathrm{pq}\f$ Current priority flag
        Vdip,    ///< \f$V_\mathrm{dip}\f$ Voltage below which the control states are frozen
        Vup,     ///< \f$V_\mathrm{up}\f$ Voltage above which the control states are frozen
        Trv,     ///< \f$T_\mathrm{rv}\f$ Voltage filter time constant
        dbd1,    ///< \f$D_1\f$ Lower deadband of the reactive-current injection
        dbd2,    ///< \f$D_2\f$ Upper deadband of the reactive-current injection
        kqv,     ///< \f$K_\mathrm{qv}\f$ Reactive-current injection gain
        Iqh1,    ///< \f$I_{qh1}\f$ Maximum reactive-current injection
        Iql1,    ///< \f$I_{ql1}\f$ Minimum reactive-current injection
        Vref0,   ///< \f$V_\mathrm{ref0}\f$ Voltage reference of the reactive-current injection
        Tp,      ///< \f$T_\mathrm{p}\f$ Power filter time constant
        Qmax,    ///< \f$Q^{\max}\f$ Maximum reactive power
        Qmin,    ///< \f$Q^{\min}\f$ Minimum reactive power
        Vmax,    ///< \f$V^{\max}\f$ Maximum voltage reference
        Vmin,    ///< \f$V^{\min}\f$ Minimum voltage reference
        Kqp,     ///< \f$K_\mathrm{qp}\f$ Reactive-power control proportional gain
        Kqi,     ///< \f$K_\mathrm{qi}\f$ Reactive-power control integral gain
        Kvp,     ///< \f$K_\mathrm{vp}\f$ Voltage control proportional gain
        Kvi,     ///< \f$K_\mathrm{vi}\f$ Voltage control integral gain
        Tiq,     ///< \f$T_\mathrm{iq}\f$ Reactive-current lag time constant
        dPmax,   ///< \f$R_P^{\max}\f$ Maximum active-power order ramp rate
        dPmin,   ///< \f$R_P^{\min}\f$ Minimum active-power order ramp rate
        Pmax,    ///< \f$P^{\max}\f$ Maximum active-power order
        Pmin,    ///< \f$P^{\min}\f$ Minimum active-power order
        Tpord,   ///< \f$T_\mathrm{pord}\f$ Active-power order time constant
        Imax,    ///< \f$I^{\max}\f$ Maximum converter current
        T,       ///< \f$T_\mathrm{SOC}\f$ Time from full to empty at rated power
        SOCini,  ///< \f$\mathrm{SOC}_\mathrm{ini}\f$ Initial state of charge
        SOCmax,  ///< \f$\mathrm{SOC}^{\max}\f$ Maximum state of charge
        SOCmin,  ///< \f$\mathrm{SOC}^{\min}\f$ Minimum state of charge
        vq1,     ///< \f$V_{q1}\f$ Voltage 1 of the reactive-current limit table
        lq1,     ///< \f$I_{q1}\f$ Current 1 of the reactive-current limit table
        vq2,     ///< \f$V_{q2}\f$ Voltage 2 of the reactive-current limit table
        lq2,     ///< \f$I_{q2}\f$ Current 2 of the reactive-current limit table
        vq3,     ///< \f$V_{q3}\f$ Voltage 3 of the reactive-current limit table
        lq3,     ///< \f$I_{q3}\f$ Current 3 of the reactive-current limit table
        vq4,     ///< \f$V_{q4}\f$ Voltage 4 of the reactive-current limit table
        lq4,     ///< \f$I_{q4}\f$ Current 4 of the reactive-current limit table
        vp1,     ///< \f$V_{p1}\f$ Voltage 1 of the active-current limit table
        lp1,     ///< \f$I_{p1}\f$ Current 1 of the active-current limit table
        vp2,     ///< \f$V_{p2}\f$ Voltage 2 of the active-current limit table
        lp2,     ///< \f$I_{p2}\f$ Current 2 of the active-current limit table
        vp3,     ///< \f$V_{p3}\f$ Voltage 3 of the active-current limit table
        lp3,     ///< \f$I_{p3}\f$ Current 3 of the active-current limit table
        vp4,     ///< \f$V_{p4}\f$ Voltage 4 of the active-current limit table
        lp4,     ///< \f$I_{p4}\f$ Current 4 of the active-current limit table
        MVABase, ///< \f$S^\mathrm{base}\f$ Component power base
      };

      /// Buses for the REECC electrical control model.
      enum class ReeccBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REECC electrical control model.
      enum class ReeccSignalInputs : size_t
      {
        pe,     ///< Required electrical power of the converter signal ID
        qgen,   ///< Required reactive power of the converter signal ID
        paux,   ///< Optional auxiliary active-power signal signal ID
        qext,   ///< Optional reactive-power reference signal ID
        pfaref, ///< Optional power-factor angle reference signal ID
        pref,   ///< Optional active-power reference signal ID
      };

      /// Signal outputs for the REECC electrical control model.
      enum class ReeccSignalOutputs : size_t
      {
        iqcmd, ///< Required reactive-current command output signal ID
        ipcmd, ///< Required active-current command output signal ID
      };

      /// Variables available through the monitor interface.
      enum class ReeccMonitorableVariables : size_t
      {
        iqcmd, ///< Reactive-current command output (system base)
        ipcmd, ///< Active-current command output (system base)
        pord,  ///< Active-power order (component base)
        soc,   ///< State of charge
      };

      /// Initial values for the REECC electrical control model.
      enum class ReeccInitialValues : size_t
      {
        iqcmd,  ///< Reactive-current command output
        ipcmd,  ///< Active-current command output
        pe,     ///< Electrical power of the converter
        qgen,   ///< Reactive power of the converter
        paux,   ///< Auxiliary active-power signal
        qext,   ///< Reactive-power reference
        pfaref, ///< Power-factor angle reference
        pref,   ///< Active-power reference
      };

      /**
       * @brief Model data for REECC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Reecc
       */
      template <typename real_type, typename index_type>
      using ReeccData =
          ComponentData<real_type,
                        index_type,
                        ReeccParameters,
                        ReeccBuses,
                        ReeccSignalInputs,
                        ReeccSignalOutputs,
                        ReeccMonitorableVariables,
                        ReeccInitialValues>;

      /// Type of the manifest of the REECC data
      using ReeccManifest = ComponentManifest<ReeccParameters,
                                              ReeccBuses,
                                              ReeccSignalInputs,
                                              ReeccSignalOutputs,
                                              ReeccMonitorableVariables,
                                              ReeccInitialValues>;

      /// Units, symbols and descriptions of the REECC data
      inline constexpr ReeccManifest REECC_MANIFEST{
          .class_name     = "Reecc",
          .description    = "Battery energy-storage electrical control model",
          .parameters     = {{
              {ReeccParameters::PfFlag, "boolean", "s_\\mathrm{pf}", "Power-factor control flag"},
              {ReeccParameters::VFlag, "boolean", "s_V", "Voltage control flag"},
              {ReeccParameters::QFlag, "boolean", "s_Q", "Reactive control flag"},
              {ReeccParameters::Pqflag, "boolean", "s_\\mathrm{pq}", "Current priority flag"},
              {ReeccParameters::Vdip, "p.u.", "V_\\mathrm{dip}", "Voltage below which the control states are frozen"},
              {ReeccParameters::Vup, "p.u.", "V_\\mathrm{up}", "Voltage above which the control states are frozen"},
              {ReeccParameters::Trv, "s", "T_\\mathrm{rv}", "Voltage filter time constant"},
              {ReeccParameters::dbd1, "p.u.", "D_1", "Lower deadband of the reactive-current injection"},
              {ReeccParameters::dbd2, "p.u.", "D_2", "Upper deadband of the reactive-current injection"},
              {ReeccParameters::kqv, "p.u.", "K_\\mathrm{qv}", "Reactive-current injection gain"},
              {ReeccParameters::Iqh1, "p.u.", "I_{qh1}", "Maximum reactive-current injection"},
              {ReeccParameters::Iql1, "p.u.", "I_{ql1}", "Minimum reactive-current injection"},
              {ReeccParameters::Vref0, "p.u.", "V_\\mathrm{ref0}", "Voltage reference of the reactive-current injection"},
              {ReeccParameters::Tp, "s", "T_\\mathrm{p}", "Power filter time constant"},
              {ReeccParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive power"},
              {ReeccParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive power"},
              {ReeccParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage reference"},
              {ReeccParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage reference"},
              {ReeccParameters::Kqp, "p.u.", "K_\\mathrm{qp}", "Reactive-power control proportional gain"},
              {ReeccParameters::Kqi, "p.u./s", "K_\\mathrm{qi}", "Reactive-power control integral gain"},
              {ReeccParameters::Kvp, "p.u.", "K_\\mathrm{vp}", "Voltage control proportional gain"},
              {ReeccParameters::Kvi, "p.u./s", "K_\\mathrm{vi}", "Voltage control integral gain"},
              {ReeccParameters::Tiq, "s", "T_\\mathrm{iq}", "Reactive-current lag time constant"},
              {ReeccParameters::dPmax, "p.u./s", "R_P^{\\max}", "Maximum active-power order ramp rate"},
              {ReeccParameters::dPmin, "p.u./s", "R_P^{\\min}", "Minimum active-power order ramp rate"},
              {ReeccParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power order"},
              {ReeccParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power order"},
              {ReeccParameters::Tpord, "s", "T_\\mathrm{pord}", "Active-power order time constant"},
              {ReeccParameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current"},
              {ReeccParameters::T, "s", "T_\\mathrm{SOC}", "Time from full to empty at rated power"},
              {ReeccParameters::SOCini, "p.u.", "\\mathrm{SOC}_\\mathrm{ini}", "Initial state of charge"},
              {ReeccParameters::SOCmax, "p.u.", "\\mathrm{SOC}^{\\max}", "Maximum state of charge"},
              {ReeccParameters::SOCmin, "p.u.", "\\mathrm{SOC}^{\\min}", "Minimum state of charge"},
              {ReeccParameters::vq1, "p.u.", "V_{q1}", "Voltage 1 of the reactive-current limit table"},
              {ReeccParameters::lq1, "p.u.", "I_{q1}", "Current 1 of the reactive-current limit table"},
              {ReeccParameters::vq2, "p.u.", "V_{q2}", "Voltage 2 of the reactive-current limit table"},
              {ReeccParameters::lq2, "p.u.", "I_{q2}", "Current 2 of the reactive-current limit table"},
              {ReeccParameters::vq3, "p.u.", "V_{q3}", "Voltage 3 of the reactive-current limit table"},
              {ReeccParameters::lq3, "p.u.", "I_{q3}", "Current 3 of the reactive-current limit table"},
              {ReeccParameters::vq4, "p.u.", "V_{q4}", "Voltage 4 of the reactive-current limit table"},
              {ReeccParameters::lq4, "p.u.", "I_{q4}", "Current 4 of the reactive-current limit table"},
              {ReeccParameters::vp1, "p.u.", "V_{p1}", "Voltage 1 of the active-current limit table"},
              {ReeccParameters::lp1, "p.u.", "I_{p1}", "Current 1 of the active-current limit table"},
              {ReeccParameters::vp2, "p.u.", "V_{p2}", "Voltage 2 of the active-current limit table"},
              {ReeccParameters::lp2, "p.u.", "I_{p2}", "Current 2 of the active-current limit table"},
              {ReeccParameters::vp3, "p.u.", "V_{p3}", "Voltage 3 of the active-current limit table"},
              {ReeccParameters::lp3, "p.u.", "I_{p3}", "Current 3 of the active-current limit table"},
              {ReeccParameters::vp4, "p.u.", "V_{p4}", "Voltage 4 of the active-current limit table"},
              {ReeccParameters::lp4, "p.u.", "I_{p4}", "Current 4 of the active-current limit table"},
              {ReeccParameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
          }},
          .buses          = {{
              {ReeccBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {ReeccSignalInputs::pe, "Electrical power of the converter, system base"},
              {ReeccSignalInputs::qgen, "Reactive power of the converter, system base"},
              {ReeccSignalInputs::paux, "Auxiliary active-power signal, system base"},
              {ReeccSignalInputs::qext, "Reactive-power reference"},
              {ReeccSignalInputs::pfaref, "Power-factor angle reference"},
              {ReeccSignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {ReeccSignalOutputs::iqcmd, "Reactive-current command output"},
              {ReeccSignalOutputs::ipcmd, "Active-current command output"},
          }},
          .monitors       = {{
              {ReeccMonitorableVariables::iqcmd, "p.u.", "Reactive-current command output, system base"},
              {ReeccMonitorableVariables::ipcmd, "p.u.", "Active-current command output, system base"},
              {ReeccMonitorableVariables::pord, "p.u.", "Active-power order, component base"},
              {ReeccMonitorableVariables::soc, "p.u.", "State of charge"},
          }},
          .initial_values = {{
              {ReeccInitialValues::iqcmd, "p.u.", "Reactive-current command output"},
              {ReeccInitialValues::ipcmd, "p.u.", "Active-current command output"},
              {ReeccInitialValues::pe, "p.u.", "Electrical power of the converter"},
              {ReeccInitialValues::qgen, "p.u.", "Reactive power of the converter"},
              {ReeccInitialValues::paux, "p.u.", "Auxiliary active-power signal"},
              {ReeccInitialValues::qext, "p.u.", "Reactive-power reference"},
              {ReeccInitialValues::pfaref, "rad", "Power-factor angle reference"},
              {ReeccInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(REECC_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
