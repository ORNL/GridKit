/**
 * @file ReecdData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REECD electrical control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the REECD electrical control model.
      enum class ReecdParameters : size_t
      {
        Vcmpflag,  ///< \f$s_\mathrm{cmp}\f$ Voltage compensation flag
        PfFlag,    ///< \f$s_\mathrm{pf}\f$ Power-factor control flag
        VFlag,     ///< \f$s_V\f$ Voltage control flag
        QFlag,     ///< \f$s_Q\f$ Reactive control flag
        Pflag,     ///< \f$s_P\f$ Speed multiplier flag of the active-power reference
        Pqflag,    ///< \f$s_\mathrm{PQ}\f$ Current priority flag
        MVABase,   ///< \f$S^\mathrm{base}\f$ Component power base
        Vdip,      ///< \f$V_\mathrm{dip}\f$ Voltage below which the dip logic acts
        Vup,       ///< \f$V_\mathrm{up}\f$ Voltage above which the dip logic acts
        Trv,       ///< \f$T_\mathrm{rv}\f$ Voltage filter time constant
        dbd1,      ///< \f$D_\mathrm{bd1}\f$ Overvoltage deadband of the reactive-current injection
        dbd2,      ///< \f$D_\mathrm{bd2}\f$ Undervoltage deadband of the reactive-current injection
        kqv,       ///< \f$K_\mathrm{qv}\f$ Reactive-current injection gain
        Iqh1,      ///< \f$I_\mathrm{qinj}^{\max}\f$ Maximum reactive-current injection
        Iql1,      ///< \f$I_\mathrm{qinj}^{\min}\f$ Minimum reactive-current injection
        Vref0,     ///< \f$V_\mathrm{ref0}\f$ Voltage reference of the reactive-current injection
        Iqfrz,     ///< \f$I_\mathrm{q}^\mathrm{frz}\f$ Reactive-current command after a dip
        Thld,      ///< \f$T_\mathrm{hld}\f$ Duration of the constant reactive-current command after a dip
        Thld2,     ///< \f$T_\mathrm{hld2}\f$ Duration of the constant active-current limit after a dip
        Tp,        ///< \f$T_\mathrm{p}\f$ Power filter time constant
        QVmax,     ///< \f$Q_V^{\max}\f$ Maximum reactive-power or voltage reference
        QVmin,     ///< \f$Q_V^{\min}\f$ Minimum reactive-power or voltage reference
        Vmax,      ///< \f$V^{\max}\f$ Maximum voltage reference
        Vmin,      ///< \f$V^{\min}\f$ Minimum voltage reference
        Kqp,       ///< \f$K_\mathrm{qp}\f$ Reactive-power control proportional gain
        Kqi,       ///< \f$K_\mathrm{qi}\f$ Reactive-power control integral gain
        Kvp,       ///< \f$K_\mathrm{vp}\f$ Voltage control proportional gain
        Kvi,       ///< \f$K_\mathrm{vi}\f$ Voltage control integral gain
        Vref1,     ///< \f$V_\mathrm{ref1}\f$ Bias of the direct voltage reference
        Tiq,       ///< \f$T_\mathrm{iq}\f$ Reactive-current lag time constant
        dPmax,     ///< \f$R_P^{\max}\f$ Maximum active-power order ramp rate
        dPmin,     ///< \f$R_P^{\min}\f$ Minimum active-power order ramp rate
        Pmax,      ///< \f$P^{\max}\f$ Maximum active-power order
        Pmin,      ///< \f$P^{\min}\f$ Minimum active-power order
        Imax,      ///< \f$I^{\max}\f$ Maximum converter current
        Tpord,     ///< \f$T_\mathrm{pord}\f$ Active-power order time constant
        Rc,        ///< \f$R_c\f$ Current compensation resistance
        Xc,        ///< \f$X_c\f$ Current compensation reactance
        Tr1,       ///< \f$T_{r1}\f$ Compensated voltage filter time constant
        Kc,        ///< \f$K_c\f$ Reactive droop gain
        Ke,        ///< \f$K_e\f$ Scale of the negative active-current limit
        Vblkh,     ///< \f$V_\mathrm{blkh}\f$ Voltage above which the converter is blocked
        Vblkl,     ///< \f$V_\mathrm{blkl}\f$ Voltage below which the converter is blocked
        Tblkdelay, ///< \f$T_\mathrm{blk}\f$ Release delay after a block
        Vq1,       ///< \f$V_{\mathrm{q},1}\f$ Voltage 1 of the reactive-current limit table
        Iq1,       ///< \f$I_{\mathrm{q},1}^{\max}\f$ Current 1 of the reactive-current limit table
        Vq2,       ///< \f$V_{\mathrm{q},2}\f$ Voltage 2 of the reactive-current limit table
        Iq2,       ///< \f$I_{\mathrm{q},2}^{\max}\f$ Current 2 of the reactive-current limit table
        Vq3,       ///< \f$V_{\mathrm{q},3}\f$ Voltage 3 of the reactive-current limit table
        Iq3,       ///< \f$I_{\mathrm{q},3}^{\max}\f$ Current 3 of the reactive-current limit table
        Vq4,       ///< \f$V_{\mathrm{q},4}\f$ Voltage 4 of the reactive-current limit table
        Iq4,       ///< \f$I_{\mathrm{q},4}^{\max}\f$ Current 4 of the reactive-current limit table
        Vq5,       ///< \f$V_{\mathrm{q},5}\f$ Voltage 5 of the reactive-current limit table
        Iq5,       ///< \f$I_{\mathrm{q},5}^{\max}\f$ Current 5 of the reactive-current limit table
        Vq6,       ///< \f$V_{\mathrm{q},6}\f$ Voltage 6 of the reactive-current limit table
        Iq6,       ///< \f$I_{\mathrm{q},6}^{\max}\f$ Current 6 of the reactive-current limit table
        Vq7,       ///< \f$V_{\mathrm{q},7}\f$ Voltage 7 of the reactive-current limit table
        Iq7,       ///< \f$I_{\mathrm{q},7}^{\max}\f$ Current 7 of the reactive-current limit table
        Vq8,       ///< \f$V_{\mathrm{q},8}\f$ Voltage 8 of the reactive-current limit table
        Iq8,       ///< \f$I_{\mathrm{q},8}^{\max}\f$ Current 8 of the reactive-current limit table
        Vq9,       ///< \f$V_{\mathrm{q},9}\f$ Voltage 9 of the reactive-current limit table
        Iq9,       ///< \f$I_{\mathrm{q},9}^{\max}\f$ Current 9 of the reactive-current limit table
        Vq10,      ///< \f$V_{\mathrm{q},10}\f$ Voltage 10 of the reactive-current limit table
        Iq10,      ///< \f$I_{\mathrm{q},10}^{\max}\f$ Current 10 of the reactive-current limit table
        Vp1,       ///< \f$V_{\mathrm{p},1}\f$ Voltage 1 of the active-current limit table
        Ip1,       ///< \f$I_{\mathrm{p},1}^{\max}\f$ Current 1 of the active-current limit table
        Vp2,       ///< \f$V_{\mathrm{p},2}\f$ Voltage 2 of the active-current limit table
        Ip2,       ///< \f$I_{\mathrm{p},2}^{\max}\f$ Current 2 of the active-current limit table
        Vp3,       ///< \f$V_{\mathrm{p},3}\f$ Voltage 3 of the active-current limit table
        Ip3,       ///< \f$I_{\mathrm{p},3}^{\max}\f$ Current 3 of the active-current limit table
        Vp4,       ///< \f$V_{\mathrm{p},4}\f$ Voltage 4 of the active-current limit table
        Ip4,       ///< \f$I_{\mathrm{p},4}^{\max}\f$ Current 4 of the active-current limit table
        Vp5,       ///< \f$V_{\mathrm{p},5}\f$ Voltage 5 of the active-current limit table
        Ip5,       ///< \f$I_{\mathrm{p},5}^{\max}\f$ Current 5 of the active-current limit table
        Vp6,       ///< \f$V_{\mathrm{p},6}\f$ Voltage 6 of the active-current limit table
        Ip6,       ///< \f$I_{\mathrm{p},6}^{\max}\f$ Current 6 of the active-current limit table
        Vp7,       ///< \f$V_{\mathrm{p},7}\f$ Voltage 7 of the active-current limit table
        Ip7,       ///< \f$I_{\mathrm{p},7}^{\max}\f$ Current 7 of the active-current limit table
        Vp8,       ///< \f$V_{\mathrm{p},8}\f$ Voltage 8 of the active-current limit table
        Ip8,       ///< \f$I_{\mathrm{p},8}^{\max}\f$ Current 8 of the active-current limit table
        Vp9,       ///< \f$V_{\mathrm{p},9}\f$ Voltage 9 of the active-current limit table
        Ip9,       ///< \f$I_{\mathrm{p},9}^{\max}\f$ Current 9 of the active-current limit table
        Vp10,      ///< \f$V_{\mathrm{p},10}\f$ Voltage 10 of the active-current limit table
        Ip10,      ///< \f$I_{\mathrm{p},10}^{\max}\f$ Current 10 of the active-current limit table
      };

      /// Buses for the REECD electrical control model.
      enum class ReecdBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REECD electrical control model.
      enum class ReecdSignalInputs : size_t
      {
        speed,  ///< Optional generator speed deviation signal ID
        pe,     ///< Required active power of the converter signal ID
        qgen,   ///< Required reactive power of the converter signal ID
        ir,     ///< Optional terminal current of the converter, real component signal ID
        ii,     ///< Optional terminal current of the converter, imaginary component signal ID
        paux,   ///< Optional auxiliary active-power signal signal ID
        qext,   ///< Optional reactive-power reference signal ID
        pfaref, ///< Optional power-factor angle reference signal ID
        pref,   ///< Optional active-power reference signal ID
      };

      /// Signal outputs for the REECD electrical control model.
      enum class ReecdSignalOutputs : size_t
      {
        iqcmd, ///< Required reactive-current command output signal ID
        ipcmd, ///< Required active-current command output signal ID
      };

      /// Variables available through the monitor interface.
      enum class ReecdMonitorableVariables : size_t
      {
        iqcmd,  ///< Reactive-current command output (system base)
        ipcmd,  ///< Active-current command output (system base)
        vmeas,  ///< Filtered terminal voltage
        pmeas,  ///< Filtered electrical power (component base)
        vcomp,  ///< Filtered compensated voltage
        pord,   ///< Active-power order (component base)
        qref,   ///< Selected reactive-power reference (component base)
        sdip,   ///< Voltage dip indicator ($s_\mathrm{dip}$)
        iqmax,  ///< Reactive-current limit (component base)
        ipmax,  ///< Active-current limit (component base)
        iqv,    ///< Reactive-current injection (component base)
        vqctrl, ///< Reactive-power control output
        iqbase, ///< Voltage control output (component base)
      };

      /// Initial values for the REECD electrical control model.
      enum class ReecdInitialValues : size_t
      {
        iqcmd,  ///< Reactive-current command output
        ipcmd,  ///< Active-current command output
        speed,  ///< Generator speed deviation
        pe,     ///< Active power of the converter
        qgen,   ///< Reactive power of the converter
        ir,     ///< Terminal current of the converter, real component
        ii,     ///< Terminal current of the converter, imaginary component
        paux,   ///< Auxiliary active-power signal
        qext,   ///< Reactive-power reference
        pfaref, ///< Power-factor angle reference
        pref,   ///< Active-power reference
      };

      /**
       * @brief Model data for REECD: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Reecd
       */
      template <typename real_type, typename index_type>
      using ReecdData =
          ComponentData<real_type,
                        index_type,
                        ReecdParameters,
                        ReecdBuses,
                        ReecdSignalInputs,
                        ReecdSignalOutputs,
                        ReecdMonitorableVariables,
                        ReecdInitialValues>;

      /// Type of the manifest of the REECD data
      using ReecdManifest = ComponentManifest<ReecdParameters,
                                              ReecdBuses,
                                              ReecdSignalInputs,
                                              ReecdSignalOutputs,
                                              ReecdMonitorableVariables,
                                              ReecdInitialValues>;

      /// Units, symbols and descriptions of the REECD data
      inline constexpr ReecdManifest REECD_MANIFEST{
          .class_name     = "Reecd",
          .description    = "Renewable energy electrical control model with voltage compensation and converter blocking",
          .parameters     = {{
              {ReecdParameters::Vcmpflag, "boolean", "s_\\mathrm{cmp}", "Voltage compensation flag"},
              {ReecdParameters::PfFlag, "boolean", "s_\\mathrm{pf}", "Power-factor control flag"},
              {ReecdParameters::VFlag, "boolean", "s_V", "Voltage control flag"},
              {ReecdParameters::QFlag, "boolean", "s_Q", "Reactive control flag"},
              {ReecdParameters::Pflag, "boolean", "s_P", "Speed multiplier flag of the active-power reference"},
              {ReecdParameters::Pqflag, "boolean", "s_\\mathrm{PQ}", "Current priority flag"},
              {ReecdParameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
              {ReecdParameters::Vdip, "p.u.", "V_\\mathrm{dip}", "Voltage below which the dip logic acts"},
              {ReecdParameters::Vup, "p.u.", "V_\\mathrm{up}", "Voltage above which the dip logic acts"},
              {ReecdParameters::Trv, "s", "T_\\mathrm{rv}", "Voltage filter time constant"},
              {ReecdParameters::dbd1, "p.u.", "D_\\mathrm{bd1}", "Overvoltage deadband of the reactive-current injection"},
              {ReecdParameters::dbd2, "p.u.", "D_\\mathrm{bd2}", "Undervoltage deadband of the reactive-current injection"},
              {ReecdParameters::kqv, "p.u.", "K_\\mathrm{qv}", "Reactive-current injection gain"},
              {ReecdParameters::Iqh1, "p.u.", "I_\\mathrm{qinj}^{\\max}", "Maximum reactive-current injection"},
              {ReecdParameters::Iql1, "p.u.", "I_\\mathrm{qinj}^{\\min}", "Minimum reactive-current injection"},
              {ReecdParameters::Vref0, "p.u.", "V_\\mathrm{ref0}", "Voltage reference of the reactive-current injection"},
              {ReecdParameters::Iqfrz, "p.u.", "I_\\mathrm{q}^\\mathrm{frz}", "Reactive-current command after a dip"},
              {ReecdParameters::Thld, "s", "T_\\mathrm{hld}", "Duration of the constant reactive-current command after a dip"},
              {ReecdParameters::Thld2, "s", "T_\\mathrm{hld2}", "Duration of the constant active-current limit after a dip"},
              {ReecdParameters::Tp, "s", "T_\\mathrm{p}", "Power filter time constant"},
              {ReecdParameters::QVmax, "p.u.", "Q_V^{\\max}", "Maximum reactive-power or voltage reference"},
              {ReecdParameters::QVmin, "p.u.", "Q_V^{\\min}", "Minimum reactive-power or voltage reference"},
              {ReecdParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage reference"},
              {ReecdParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage reference"},
              {ReecdParameters::Kqp, "p.u.", "K_\\mathrm{qp}", "Reactive-power control proportional gain"},
              {ReecdParameters::Kqi, "p.u./s", "K_\\mathrm{qi}", "Reactive-power control integral gain"},
              {ReecdParameters::Kvp, "p.u.", "K_\\mathrm{vp}", "Voltage control proportional gain"},
              {ReecdParameters::Kvi, "p.u./s", "K_\\mathrm{vi}", "Voltage control integral gain"},
              {ReecdParameters::Vref1, "p.u.", "V_\\mathrm{ref1}", "Bias of the direct voltage reference"},
              {ReecdParameters::Tiq, "s", "T_\\mathrm{iq}", "Reactive-current lag time constant"},
              {ReecdParameters::dPmax, "p.u./s", "R_P^{\\max}", "Maximum active-power order ramp rate"},
              {ReecdParameters::dPmin, "p.u./s", "R_P^{\\min}", "Minimum active-power order ramp rate"},
              {ReecdParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power order"},
              {ReecdParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power order"},
              {ReecdParameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current"},
              {ReecdParameters::Tpord, "s", "T_\\mathrm{pord}", "Active-power order time constant"},
              {ReecdParameters::Rc, "p.u.", "R_c", "Current compensation resistance"},
              {ReecdParameters::Xc, "p.u.", "X_c", "Current compensation reactance"},
              {ReecdParameters::Tr1, "s", "T_{r1}", "Compensated voltage filter time constant"},
              {ReecdParameters::Kc, "p.u.", "K_c", "Reactive droop gain"},
              {ReecdParameters::Ke, "p.u.", "K_e", "Scale of the negative active-current limit"},
              {ReecdParameters::Vblkh, "p.u.", "V_\\mathrm{blkh}", "Voltage above which the converter is blocked"},
              {ReecdParameters::Vblkl, "p.u.", "V_\\mathrm{blkl}", "Voltage below which the converter is blocked"},
              {ReecdParameters::Tblkdelay, "s", "T_\\mathrm{blk}", "Release delay after a block"},
              {ReecdParameters::Vq1, "p.u.", "V_{\\mathrm{q},1}", "Voltage 1 of the reactive-current limit table"},
              {ReecdParameters::Iq1, "p.u.", "I_{\\mathrm{q},1}^{\\max}", "Current 1 of the reactive-current limit table"},
              {ReecdParameters::Vq2, "p.u.", "V_{\\mathrm{q},2}", "Voltage 2 of the reactive-current limit table"},
              {ReecdParameters::Iq2, "p.u.", "I_{\\mathrm{q},2}^{\\max}", "Current 2 of the reactive-current limit table"},
              {ReecdParameters::Vq3, "p.u.", "V_{\\mathrm{q},3}", "Voltage 3 of the reactive-current limit table"},
              {ReecdParameters::Iq3, "p.u.", "I_{\\mathrm{q},3}^{\\max}", "Current 3 of the reactive-current limit table"},
              {ReecdParameters::Vq4, "p.u.", "V_{\\mathrm{q},4}", "Voltage 4 of the reactive-current limit table"},
              {ReecdParameters::Iq4, "p.u.", "I_{\\mathrm{q},4}^{\\max}", "Current 4 of the reactive-current limit table"},
              {ReecdParameters::Vq5, "p.u.", "V_{\\mathrm{q},5}", "Voltage 5 of the reactive-current limit table"},
              {ReecdParameters::Iq5, "p.u.", "I_{\\mathrm{q},5}^{\\max}", "Current 5 of the reactive-current limit table"},
              {ReecdParameters::Vq6, "p.u.", "V_{\\mathrm{q},6}", "Voltage 6 of the reactive-current limit table"},
              {ReecdParameters::Iq6, "p.u.", "I_{\\mathrm{q},6}^{\\max}", "Current 6 of the reactive-current limit table"},
              {ReecdParameters::Vq7, "p.u.", "V_{\\mathrm{q},7}", "Voltage 7 of the reactive-current limit table"},
              {ReecdParameters::Iq7, "p.u.", "I_{\\mathrm{q},7}^{\\max}", "Current 7 of the reactive-current limit table"},
              {ReecdParameters::Vq8, "p.u.", "V_{\\mathrm{q},8}", "Voltage 8 of the reactive-current limit table"},
              {ReecdParameters::Iq8, "p.u.", "I_{\\mathrm{q},8}^{\\max}", "Current 8 of the reactive-current limit table"},
              {ReecdParameters::Vq9, "p.u.", "V_{\\mathrm{q},9}", "Voltage 9 of the reactive-current limit table"},
              {ReecdParameters::Iq9, "p.u.", "I_{\\mathrm{q},9}^{\\max}", "Current 9 of the reactive-current limit table"},
              {ReecdParameters::Vq10, "p.u.", "V_{\\mathrm{q},10}", "Voltage 10 of the reactive-current limit table"},
              {ReecdParameters::Iq10, "p.u.", "I_{\\mathrm{q},10}^{\\max}", "Current 10 of the reactive-current limit table"},
              {ReecdParameters::Vp1, "p.u.", "V_{\\mathrm{p},1}", "Voltage 1 of the active-current limit table"},
              {ReecdParameters::Ip1, "p.u.", "I_{\\mathrm{p},1}^{\\max}", "Current 1 of the active-current limit table"},
              {ReecdParameters::Vp2, "p.u.", "V_{\\mathrm{p},2}", "Voltage 2 of the active-current limit table"},
              {ReecdParameters::Ip2, "p.u.", "I_{\\mathrm{p},2}^{\\max}", "Current 2 of the active-current limit table"},
              {ReecdParameters::Vp3, "p.u.", "V_{\\mathrm{p},3}", "Voltage 3 of the active-current limit table"},
              {ReecdParameters::Ip3, "p.u.", "I_{\\mathrm{p},3}^{\\max}", "Current 3 of the active-current limit table"},
              {ReecdParameters::Vp4, "p.u.", "V_{\\mathrm{p},4}", "Voltage 4 of the active-current limit table"},
              {ReecdParameters::Ip4, "p.u.", "I_{\\mathrm{p},4}^{\\max}", "Current 4 of the active-current limit table"},
              {ReecdParameters::Vp5, "p.u.", "V_{\\mathrm{p},5}", "Voltage 5 of the active-current limit table"},
              {ReecdParameters::Ip5, "p.u.", "I_{\\mathrm{p},5}^{\\max}", "Current 5 of the active-current limit table"},
              {ReecdParameters::Vp6, "p.u.", "V_{\\mathrm{p},6}", "Voltage 6 of the active-current limit table"},
              {ReecdParameters::Ip6, "p.u.", "I_{\\mathrm{p},6}^{\\max}", "Current 6 of the active-current limit table"},
              {ReecdParameters::Vp7, "p.u.", "V_{\\mathrm{p},7}", "Voltage 7 of the active-current limit table"},
              {ReecdParameters::Ip7, "p.u.", "I_{\\mathrm{p},7}^{\\max}", "Current 7 of the active-current limit table"},
              {ReecdParameters::Vp8, "p.u.", "V_{\\mathrm{p},8}", "Voltage 8 of the active-current limit table"},
              {ReecdParameters::Ip8, "p.u.", "I_{\\mathrm{p},8}^{\\max}", "Current 8 of the active-current limit table"},
              {ReecdParameters::Vp9, "p.u.", "V_{\\mathrm{p},9}", "Voltage 9 of the active-current limit table"},
              {ReecdParameters::Ip9, "p.u.", "I_{\\mathrm{p},9}^{\\max}", "Current 9 of the active-current limit table"},
              {ReecdParameters::Vp10, "p.u.", "V_{\\mathrm{p},10}", "Voltage 10 of the active-current limit table"},
              {ReecdParameters::Ip10, "p.u.", "I_{\\mathrm{p},10}^{\\max}", "Current 10 of the active-current limit table"},
          }},
          .buses          = {{
              {ReecdBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {ReecdSignalInputs::speed, "Generator speed deviation"},
              {ReecdSignalInputs::pe, "Active power of the converter, system base"},
              {ReecdSignalInputs::qgen, "Reactive power of the converter, system base"},
              {ReecdSignalInputs::ir, "Terminal current of the converter, real component, system base"},
              {ReecdSignalInputs::ii, "Terminal current of the converter, imaginary component, system base"},
              {ReecdSignalInputs::paux, "Auxiliary active-power signal, system base"},
              {ReecdSignalInputs::qext, "Reactive-power reference"},
              {ReecdSignalInputs::pfaref, "Power-factor angle reference"},
              {ReecdSignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {ReecdSignalOutputs::iqcmd, "Reactive-current command output"},
              {ReecdSignalOutputs::ipcmd, "Active-current command output"},
          }},
          .monitors       = {{
              {ReecdMonitorableVariables::iqcmd, "p.u.", "Reactive-current command output, system base"},
              {ReecdMonitorableVariables::ipcmd, "p.u.", "Active-current command output, system base"},
              {ReecdMonitorableVariables::vmeas, "p.u.", "Filtered terminal voltage"},
              {ReecdMonitorableVariables::pmeas, "p.u.", "Filtered electrical power, component base"},
              {ReecdMonitorableVariables::vcomp, "p.u.", "Filtered compensated voltage"},
              {ReecdMonitorableVariables::pord, "p.u.", "Active-power order, component base"},
              {ReecdMonitorableVariables::qref, "p.u.", "Selected reactive-power reference, component base"},
              {ReecdMonitorableVariables::sdip, "-", "Voltage dip indicator, $s_\\mathrm{dip}$"},
              {ReecdMonitorableVariables::iqmax, "p.u.", "Reactive-current limit, component base"},
              {ReecdMonitorableVariables::ipmax, "p.u.", "Active-current limit, component base"},
              {ReecdMonitorableVariables::iqv, "p.u.", "Reactive-current injection, component base"},
              {ReecdMonitorableVariables::vqctrl, "p.u.", "Reactive-power control output"},
              {ReecdMonitorableVariables::iqbase, "p.u.", "Voltage control output, component base"},
          }},
          .initial_values = {{
              {ReecdInitialValues::iqcmd, "p.u.", "Reactive-current command output"},
              {ReecdInitialValues::ipcmd, "p.u.", "Active-current command output"},
              {ReecdInitialValues::speed, "p.u.", "Generator speed deviation"},
              {ReecdInitialValues::pe, "p.u.", "Active power of the converter"},
              {ReecdInitialValues::qgen, "p.u.", "Reactive power of the converter"},
              {ReecdInitialValues::ir, "p.u.", "Terminal current of the converter, real component"},
              {ReecdInitialValues::ii, "p.u.", "Terminal current of the converter, imaginary component"},
              {ReecdInitialValues::paux, "p.u.", "Auxiliary active-power signal"},
              {ReecdInitialValues::qext, "p.u.", "Reactive-power reference"},
              {ReecdInitialValues::pfaref, "rad", "Power-factor angle reference"},
              {ReecdInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(REECD_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
