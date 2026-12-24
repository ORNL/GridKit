/**
 * @file ReecaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REECA electrical control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the REECA electrical control model.
      enum class ReecaParameters : size_t
      {
        PfFlag,  ///< \f$s_\mathrm{pf}\f$ Power-factor control flag
        VFlag,   ///< \f$s_V\f$ Voltage control flag
        QFlag,   ///< \f$s_Q\f$ Reactive control flag
        Pqflag,  ///< \f$s_\mathrm{PQ}\f$ Current priority flag
        Pflag,   ///< \f$s_P\f$ Speed multiplier flag of the active-power reference
        Vdip,    ///< \f$V_\mathrm{dip}\f$ Voltage below which the dip logic acts
        Vup,     ///< \f$V_\mathrm{up}\f$ Voltage above which the dip logic acts
        Trv,     ///< \f$T_\mathrm{rv}\f$ Voltage filter time constant
        dbd1,    ///< \f$D_\mathrm{bd1}\f$ Overvoltage deadband of the reactive-current injection
        dbd2,    ///< \f$D_\mathrm{bd2}\f$ Undervoltage deadband of the reactive-current injection
        kqv,     ///< \f$K_\mathrm{qv}\f$ Reactive-current injection gain
        Iqh1,    ///< \f$I_\mathrm{qinj}^{\max}\f$ Maximum reactive-current injection
        Iql1,    ///< \f$I_\mathrm{qinj}^{\min}\f$ Minimum reactive-current injection
        Vref0,   ///< \f$V_\mathrm{ref0}\f$ Voltage reference of the reactive-current injection
        Iqfrz,   ///< \f$I_\mathrm{qinj}^\mathrm{frz}\f$ Reactive-current injection after a dip
        Thld,    ///< \f$T_\mathrm{hld}\f$ Duration of the reactive-current injection after a dip
        Thld2,   ///< \f$T_\mathrm{hld2}\f$ Duration of the constant active-current limit after a dip
        Tp,      ///< \f$T_\mathrm{p}\f$ Power filter time constant
        Qmax,    ///< \f$Q^{\max}\f$ Maximum reactive power
        Qmin,    ///< \f$Q^{\min}\f$ Minimum reactive power
        Vmax,    ///< \f$V^{\max}\f$ Maximum voltage reference
        Vmin,    ///< \f$V^{\min}\f$ Minimum voltage reference
        Kqp,     ///< \f$K_\mathrm{qp}\f$ Reactive-power control proportional gain
        Kqi,     ///< \f$K_\mathrm{qi}\f$ Reactive-power control integral gain
        Kvp,     ///< \f$K_\mathrm{vp}\f$ Voltage control proportional gain
        Kvi,     ///< \f$K_\mathrm{vi}\f$ Voltage control integral gain
        Vref1,   ///< \f$V_\mathrm{ref1}\f$ Bias of the direct voltage reference
        Tiq,     ///< \f$T_\mathrm{iq}\f$ Reactive-current lag time constant
        dPmax,   ///< \f$R_P^{\max}\f$ Maximum active-power order ramp rate
        dPmin,   ///< \f$R_P^{\min}\f$ Minimum active-power order ramp rate
        Pmax,    ///< \f$P^{\max}\f$ Maximum active-power order
        Pmin,    ///< \f$P^{\min}\f$ Minimum active-power order
        Tpord,   ///< \f$T_\mathrm{pord}\f$ Active-power order time constant
        Imax,    ///< \f$I^{\max}\f$ Maximum converter current
        vq1,     ///< \f$V_{\mathrm{q},1}\f$ Voltage 1 of the reactive-current limit table
        lq1,     ///< \f$I_{\mathrm{q},1}^{\max}\f$ Current 1 of the reactive-current limit table
        vq2,     ///< \f$V_{\mathrm{q},2}\f$ Voltage 2 of the reactive-current limit table
        lq2,     ///< \f$I_{\mathrm{q},2}^{\max}\f$ Current 2 of the reactive-current limit table
        vq3,     ///< \f$V_{\mathrm{q},3}\f$ Voltage 3 of the reactive-current limit table
        lq3,     ///< \f$I_{\mathrm{q},3}^{\max}\f$ Current 3 of the reactive-current limit table
        vq4,     ///< \f$V_{\mathrm{q},4}\f$ Voltage 4 of the reactive-current limit table
        lq4,     ///< \f$I_{\mathrm{q},4}^{\max}\f$ Current 4 of the reactive-current limit table
        vp1,     ///< \f$V_{\mathrm{p},1}\f$ Voltage 1 of the active-current limit table
        lp1,     ///< \f$I_{\mathrm{p},1}^{\max}\f$ Current 1 of the active-current limit table
        vp2,     ///< \f$V_{\mathrm{p},2}\f$ Voltage 2 of the active-current limit table
        lp2,     ///< \f$I_{\mathrm{p},2}^{\max}\f$ Current 2 of the active-current limit table
        vp3,     ///< \f$V_{\mathrm{p},3}\f$ Voltage 3 of the active-current limit table
        lp3,     ///< \f$I_{\mathrm{p},3}^{\max}\f$ Current 3 of the active-current limit table
        vp4,     ///< \f$V_{\mathrm{p},4}\f$ Voltage 4 of the active-current limit table
        lp4,     ///< \f$I_{\mathrm{p},4}^{\max}\f$ Current 4 of the active-current limit table
        MVABase, ///< \f$S^\mathrm{base}\f$ Component power base
      };

      /// Buses for the REECA electrical control model.
      enum class ReecaBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REECA electrical control model.
      enum class ReecaSignalInputs : size_t
      {
        speed,  ///< Optional generator speed deviation signal ID
        pe,     ///< Required active power of the converter signal ID
        qgen,   ///< Required reactive power of the converter signal ID
        qext,   ///< Optional reactive-power reference signal ID
        pfaref, ///< Optional power-factor angle reference signal ID
        pref,   ///< Optional active-power reference signal ID
      };

      /// Signal outputs for the REECA electrical control model.
      enum class ReecaSignalOutputs : size_t
      {
        iqcmd, ///< Required reactive-current command output signal ID
        ipcmd, ///< Required active-current command output signal ID
      };

      /// Variables available through the monitor interface.
      enum class ReecaMonitorableVariables : size_t
      {
        iqcmd,  ///< Reactive-current command output (system base)
        ipcmd,  ///< Active-current command output (system base)
        vmeas,  ///< Filtered terminal voltage
        pmeas,  ///< Filtered electrical power (component base)
        piq,    ///< Reactive-power control integrator
        piv,    ///< Voltage control integrator (component base)
        qv,     ///< Lagged reactive-current command (component base)
        pord,   ///< Active-power order (component base)
        qref,   ///< Selected reactive-power reference (component base)
        sdip,   ///< Voltage dip indicator ($s_\mathrm{dip}$)
        iqmax,  ///< Reactive-current limit (component base)
        ipmax,  ///< Active-current limit (component base)
        iqv,    ///< Reactive-current injection candidate (component base)
        vqctrl, ///< Reactive-power control output
        iqbase, ///< Voltage control output (component base)
      };

      /// Initial values for the REECA electrical control model.
      enum class ReecaInitialValues : size_t
      {
        iqcmd,  ///< Reactive-current command output
        ipcmd,  ///< Active-current command output
        speed,  ///< Generator speed deviation
        pe,     ///< Active power of the converter
        qgen,   ///< Reactive power of the converter
        qext,   ///< Reactive-power reference
        pfaref, ///< Power-factor angle reference
        pref,   ///< Active-power reference
      };

      /**
       * @brief Model data for REECA: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Reeca
       */
      template <typename real_type, typename index_type>
      using ReecaData =
          ComponentData<real_type,
                        index_type,
                        ReecaParameters,
                        ReecaBuses,
                        ReecaSignalInputs,
                        ReecaSignalOutputs,
                        ReecaMonitorableVariables,
                        ReecaInitialValues>;

      /// Type of the manifest of the REECA data
      using ReecaManifest = ComponentManifest<ReecaParameters,
                                              ReecaBuses,
                                              ReecaSignalInputs,
                                              ReecaSignalOutputs,
                                              ReecaMonitorableVariables,
                                              ReecaInitialValues>;

      /// Units, symbols and descriptions of the REECA data
      inline constexpr ReecaManifest REECA_MANIFEST{
          .class_name     = "Reeca",
          .description    = "Renewable energy electrical control model",
          .parameters     = {{
              {ReecaParameters::PfFlag, "boolean", "s_\\mathrm{pf}", "Power-factor control flag"},
              {ReecaParameters::VFlag, "boolean", "s_V", "Voltage control flag"},
              {ReecaParameters::QFlag, "boolean", "s_Q", "Reactive control flag"},
              {ReecaParameters::Pqflag, "boolean", "s_\\mathrm{PQ}", "Current priority flag"},
              {ReecaParameters::Pflag, "boolean", "s_P", "Speed multiplier flag of the active-power reference"},
              {ReecaParameters::Vdip, "p.u.", "V_\\mathrm{dip}", "Voltage below which the dip logic acts"},
              {ReecaParameters::Vup, "p.u.", "V_\\mathrm{up}", "Voltage above which the dip logic acts"},
              {ReecaParameters::Trv, "s", "T_\\mathrm{rv}", "Voltage filter time constant"},
              {ReecaParameters::dbd1, "p.u.", "D_\\mathrm{bd1}", "Overvoltage deadband of the reactive-current injection"},
              {ReecaParameters::dbd2, "p.u.", "D_\\mathrm{bd2}", "Undervoltage deadband of the reactive-current injection"},
              {ReecaParameters::kqv, "p.u.", "K_\\mathrm{qv}", "Reactive-current injection gain"},
              {ReecaParameters::Iqh1, "p.u.", "I_\\mathrm{qinj}^{\\max}", "Maximum reactive-current injection"},
              {ReecaParameters::Iql1, "p.u.", "I_\\mathrm{qinj}^{\\min}", "Minimum reactive-current injection"},
              {ReecaParameters::Vref0, "p.u.", "V_\\mathrm{ref0}", "Voltage reference of the reactive-current injection"},
              {ReecaParameters::Iqfrz, "p.u.", "I_\\mathrm{qinj}^\\mathrm{frz}", "Reactive-current injection after a dip"},
              {ReecaParameters::Thld, "s", "T_\\mathrm{hld}", "Duration of the reactive-current injection after a dip"},
              {ReecaParameters::Thld2, "s", "T_\\mathrm{hld2}", "Duration of the constant active-current limit after a dip"},
              {ReecaParameters::Tp, "s", "T_\\mathrm{p}", "Power filter time constant"},
              {ReecaParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive power"},
              {ReecaParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive power"},
              {ReecaParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage reference"},
              {ReecaParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage reference"},
              {ReecaParameters::Kqp, "p.u.", "K_\\mathrm{qp}", "Reactive-power control proportional gain"},
              {ReecaParameters::Kqi, "p.u./s", "K_\\mathrm{qi}", "Reactive-power control integral gain"},
              {ReecaParameters::Kvp, "p.u.", "K_\\mathrm{vp}", "Voltage control proportional gain"},
              {ReecaParameters::Kvi, "p.u./s", "K_\\mathrm{vi}", "Voltage control integral gain"},
              {ReecaParameters::Vref1, "p.u.", "V_\\mathrm{ref1}", "Bias of the direct voltage reference"},
              {ReecaParameters::Tiq, "s", "T_\\mathrm{iq}", "Reactive-current lag time constant"},
              {ReecaParameters::dPmax, "p.u./s", "R_P^{\\max}", "Maximum active-power order ramp rate"},
              {ReecaParameters::dPmin, "p.u./s", "R_P^{\\min}", "Minimum active-power order ramp rate"},
              {ReecaParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power order"},
              {ReecaParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power order"},
              {ReecaParameters::Tpord, "s", "T_\\mathrm{pord}", "Active-power order time constant"},
              {ReecaParameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current"},
              {ReecaParameters::vq1, "p.u.", "V_{\\mathrm{q},1}", "Voltage 1 of the reactive-current limit table"},
              {ReecaParameters::lq1, "p.u.", "I_{\\mathrm{q},1}^{\\max}", "Current 1 of the reactive-current limit table"},
              {ReecaParameters::vq2, "p.u.", "V_{\\mathrm{q},2}", "Voltage 2 of the reactive-current limit table"},
              {ReecaParameters::lq2, "p.u.", "I_{\\mathrm{q},2}^{\\max}", "Current 2 of the reactive-current limit table"},
              {ReecaParameters::vq3, "p.u.", "V_{\\mathrm{q},3}", "Voltage 3 of the reactive-current limit table"},
              {ReecaParameters::lq3, "p.u.", "I_{\\mathrm{q},3}^{\\max}", "Current 3 of the reactive-current limit table"},
              {ReecaParameters::vq4, "p.u.", "V_{\\mathrm{q},4}", "Voltage 4 of the reactive-current limit table"},
              {ReecaParameters::lq4, "p.u.", "I_{\\mathrm{q},4}^{\\max}", "Current 4 of the reactive-current limit table"},
              {ReecaParameters::vp1, "p.u.", "V_{\\mathrm{p},1}", "Voltage 1 of the active-current limit table"},
              {ReecaParameters::lp1, "p.u.", "I_{\\mathrm{p},1}^{\\max}", "Current 1 of the active-current limit table"},
              {ReecaParameters::vp2, "p.u.", "V_{\\mathrm{p},2}", "Voltage 2 of the active-current limit table"},
              {ReecaParameters::lp2, "p.u.", "I_{\\mathrm{p},2}^{\\max}", "Current 2 of the active-current limit table"},
              {ReecaParameters::vp3, "p.u.", "V_{\\mathrm{p},3}", "Voltage 3 of the active-current limit table"},
              {ReecaParameters::lp3, "p.u.", "I_{\\mathrm{p},3}^{\\max}", "Current 3 of the active-current limit table"},
              {ReecaParameters::vp4, "p.u.", "V_{\\mathrm{p},4}", "Voltage 4 of the active-current limit table"},
              {ReecaParameters::lp4, "p.u.", "I_{\\mathrm{p},4}^{\\max}", "Current 4 of the active-current limit table"},
              {ReecaParameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
          }},
          .buses          = {{
              {ReecaBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {ReecaSignalInputs::speed, "Generator speed deviation"},
              {ReecaSignalInputs::pe, "Active power of the converter, system base"},
              {ReecaSignalInputs::qgen, "Reactive power of the converter, system base"},
              {ReecaSignalInputs::qext, "Reactive-power reference"},
              {ReecaSignalInputs::pfaref, "Power-factor angle reference"},
              {ReecaSignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {ReecaSignalOutputs::iqcmd, "Reactive-current command output"},
              {ReecaSignalOutputs::ipcmd, "Active-current command output"},
          }},
          .monitors       = {{
              {ReecaMonitorableVariables::iqcmd, "p.u.", "Reactive-current command output, system base"},
              {ReecaMonitorableVariables::ipcmd, "p.u.", "Active-current command output, system base"},
              {ReecaMonitorableVariables::vmeas, "p.u.", "Filtered terminal voltage"},
              {ReecaMonitorableVariables::pmeas, "p.u.", "Filtered electrical power, component base"},
              {ReecaMonitorableVariables::piq, "p.u.", "Reactive-power control integrator"},
              {ReecaMonitorableVariables::piv, "p.u.", "Voltage control integrator, component base"},
              {ReecaMonitorableVariables::qv, "p.u.", "Lagged reactive-current command, component base"},
              {ReecaMonitorableVariables::pord, "p.u.", "Active-power order, component base"},
              {ReecaMonitorableVariables::qref, "p.u.", "Selected reactive-power reference, component base"},
              {ReecaMonitorableVariables::sdip, "-", "Voltage dip indicator, $s_\\mathrm{dip}$"},
              {ReecaMonitorableVariables::iqmax, "p.u.", "Reactive-current limit, component base"},
              {ReecaMonitorableVariables::ipmax, "p.u.", "Active-current limit, component base"},
              {ReecaMonitorableVariables::iqv, "p.u.", "Reactive-current injection candidate, component base"},
              {ReecaMonitorableVariables::vqctrl, "p.u.", "Reactive-power control output"},
              {ReecaMonitorableVariables::iqbase, "p.u.", "Voltage control output, component base"},
          }},
          .initial_values = {{
              {ReecaInitialValues::iqcmd, "p.u.", "Reactive-current command output"},
              {ReecaInitialValues::ipcmd, "p.u.", "Active-current command output"},
              {ReecaInitialValues::speed, "p.u.", "Generator speed deviation"},
              {ReecaInitialValues::pe, "p.u.", "Active power of the converter"},
              {ReecaInitialValues::qgen, "p.u.", "Reactive power of the converter"},
              {ReecaInitialValues::qext, "p.u.", "Reactive-power reference"},
              {ReecaInitialValues::pfaref, "rad", "Power-factor angle reference"},
              {ReecaInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(REECA_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
