/**
 * @file ReeceData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REECE electrical control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the REECE electrical control model.
      enum class ReeceParameters : size_t
      {
        Vcmpflag,  ///< \f$s_\mathrm{cmp}\f$ Voltage compensation flag
        PfFlag,    ///< \f$s_\mathrm{pf}\f$ Power-factor control flag
        VFlag,     ///< \f$s_V\f$ Voltage control flag
        QFlag,     ///< \f$M_Q\f$ Reactive control selector
        PEflag,    ///< \f$s_\mathrm{PE}\f$ Active-power control flag
        Pflag,     ///< \f$s_P\f$ Speed multiplier flag of the active-power reference
        Pqflag,    ///< \f$s_\mathrm{PQ}\f$ Current priority flag
        PqflagFRT, ///< \f$s_\mathrm{PQ}^\mathrm{FRT}\f$ Current priority flag during a voltage dip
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
        Kpp,       ///< \f$K_\mathrm{pp}\f$ Active-power control proportional gain
        Kpi,       ///< \f$K_\mathrm{pi}\f$ Active-power control integral gain
        Kvp,       ///< \f$K_\mathrm{vp}\f$ Voltage control proportional gain
        Kvi,       ///< \f$K_\mathrm{vi}\f$ Voltage control integral gain
        Vref1,     ///< \f$V_\mathrm{ref1}\f$ Bias of the direct voltage reference
        Tiq,       ///< \f$T_\mathrm{iq}\f$ Reactive-current lag time constant
        dPmax,     ///< \f$R_P^{\max}\f$ Maximum active-power reference ramp rate
        dPmin,     ///< \f$R_P^{\min}\f$ Minimum active-power reference ramp rate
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

      /// Buses for the REECE electrical control model.
      enum class ReeceBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REECE electrical control model.
      enum class ReeceSignalInputs : size_t
      {
        speed, ///< Optional generator speed deviation signal ID
        pe,    ///< Required active power of the converter signal ID
        qgen,  ///< Required reactive power of the converter signal ID
        ir,    ///< Optional terminal current of the converter, real component signal ID
        ii,    ///< Optional terminal current of the converter, imaginary component signal ID
        paux,  ///< Optional auxiliary active-power signal signal ID
        qext,  ///< Optional reactive-power reference signal ID
        pref,  ///< Optional active-power reference signal ID
      };

      /// Signal outputs for the REECE electrical control model.
      enum class ReeceSignalOutputs : size_t
      {
        iqcmd, ///< Required reactive-current command output signal ID
        ipcmd, ///< Required active-current command output signal ID
      };

      /// Variables available through the monitor interface.
      enum class ReeceMonitorableVariables : size_t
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
        vqctrl, ///< Reactive-power control output (current on component base with $M_Q = 2$)
        iqbase, ///< Voltage control output (component base)
      };

      /// Initial values for the REECE electrical control model.
      enum class ReeceInitialValues : size_t
      {
        iqcmd, ///< Reactive-current command output
        ipcmd, ///< Active-current command output
        speed, ///< Generator speed deviation
        pe,    ///< Active power of the converter
        qgen,  ///< Reactive power of the converter
        ir,    ///< Terminal current of the converter, real component
        ii,    ///< Terminal current of the converter, imaginary component
        paux,  ///< Auxiliary active-power signal
        qext,  ///< Reactive-power reference
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for REECE: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Reece
       */
      template <typename real_type, typename index_type>
      using ReeceData =
          ComponentData<real_type,
                        index_type,
                        ReeceParameters,
                        ReeceBuses,
                        ReeceSignalInputs,
                        ReeceSignalOutputs,
                        ReeceMonitorableVariables,
                        ReeceInitialValues>;

      /// Type of the manifest of the REECE data
      using ReeceManifest = ComponentManifest<ReeceParameters,
                                              ReeceBuses,
                                              ReeceSignalInputs,
                                              ReeceSignalOutputs,
                                              ReeceMonitorableVariables,
                                              ReeceInitialValues>;

      /// Units, symbols and descriptions of the REECE data
      inline constexpr ReeceManifest REECE_MANIFEST{
          .class_name     = "Reece",
          .description    = "Renewable energy electrical control model with a local active-power control",
          .parameters     = {{
              {ReeceParameters::Vcmpflag, "boolean", "s_\\mathrm{cmp}", "Voltage compensation flag"},
              {ReeceParameters::PfFlag, "boolean", "s_\\mathrm{pf}", "Power-factor control flag"},
              {ReeceParameters::VFlag, "boolean", "s_V", "Voltage control flag"},
              {ReeceParameters::QFlag, "integer", "M_Q", "Reactive control selector"},
              {ReeceParameters::PEflag, "boolean", "s_\\mathrm{PE}", "Active-power control flag"},
              {ReeceParameters::Pflag, "boolean", "s_P", "Speed multiplier flag of the active-power reference"},
              {ReeceParameters::Pqflag, "boolean", "s_\\mathrm{PQ}", "Current priority flag"},
              {ReeceParameters::PqflagFRT, "boolean", "s_\\mathrm{PQ}^\\mathrm{FRT}", "Current priority flag during a voltage dip"},
              {ReeceParameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
              {ReeceParameters::Vdip, "p.u.", "V_\\mathrm{dip}", "Voltage below which the dip logic acts"},
              {ReeceParameters::Vup, "p.u.", "V_\\mathrm{up}", "Voltage above which the dip logic acts"},
              {ReeceParameters::Trv, "s", "T_\\mathrm{rv}", "Voltage filter time constant"},
              {ReeceParameters::dbd1, "p.u.", "D_\\mathrm{bd1}", "Overvoltage deadband of the reactive-current injection"},
              {ReeceParameters::dbd2, "p.u.", "D_\\mathrm{bd2}", "Undervoltage deadband of the reactive-current injection"},
              {ReeceParameters::kqv, "p.u.", "K_\\mathrm{qv}", "Reactive-current injection gain"},
              {ReeceParameters::Iqh1, "p.u.", "I_\\mathrm{qinj}^{\\max}", "Maximum reactive-current injection"},
              {ReeceParameters::Iql1, "p.u.", "I_\\mathrm{qinj}^{\\min}", "Minimum reactive-current injection"},
              {ReeceParameters::Vref0, "p.u.", "V_\\mathrm{ref0}", "Voltage reference of the reactive-current injection"},
              {ReeceParameters::Iqfrz, "p.u.", "I_\\mathrm{q}^\\mathrm{frz}", "Reactive-current command after a dip"},
              {ReeceParameters::Thld, "s", "T_\\mathrm{hld}", "Duration of the constant reactive-current command after a dip"},
              {ReeceParameters::Thld2, "s", "T_\\mathrm{hld2}", "Duration of the constant active-current limit after a dip"},
              {ReeceParameters::Tp, "s", "T_\\mathrm{p}", "Power filter time constant"},
              {ReeceParameters::QVmax, "p.u.", "Q_V^{\\max}", "Maximum reactive-power or voltage reference"},
              {ReeceParameters::QVmin, "p.u.", "Q_V^{\\min}", "Minimum reactive-power or voltage reference"},
              {ReeceParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage reference"},
              {ReeceParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage reference"},
              {ReeceParameters::Kqp, "p.u.", "K_\\mathrm{qp}", "Reactive-power control proportional gain"},
              {ReeceParameters::Kqi, "p.u./s", "K_\\mathrm{qi}", "Reactive-power control integral gain"},
              {ReeceParameters::Kpp, "p.u.", "K_\\mathrm{pp}", "Active-power control proportional gain"},
              {ReeceParameters::Kpi, "p.u./s", "K_\\mathrm{pi}", "Active-power control integral gain"},
              {ReeceParameters::Kvp, "p.u.", "K_\\mathrm{vp}", "Voltage control proportional gain"},
              {ReeceParameters::Kvi, "p.u./s", "K_\\mathrm{vi}", "Voltage control integral gain"},
              {ReeceParameters::Vref1, "p.u.", "V_\\mathrm{ref1}", "Bias of the direct voltage reference"},
              {ReeceParameters::Tiq, "s", "T_\\mathrm{iq}", "Reactive-current lag time constant"},
              {ReeceParameters::dPmax, "p.u./s", "R_P^{\\max}", "Maximum active-power reference ramp rate"},
              {ReeceParameters::dPmin, "p.u./s", "R_P^{\\min}", "Minimum active-power reference ramp rate"},
              {ReeceParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power order"},
              {ReeceParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power order"},
              {ReeceParameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current"},
              {ReeceParameters::Tpord, "s", "T_\\mathrm{pord}", "Active-power order time constant"},
              {ReeceParameters::Rc, "p.u.", "R_c", "Current compensation resistance"},
              {ReeceParameters::Xc, "p.u.", "X_c", "Current compensation reactance"},
              {ReeceParameters::Tr1, "s", "T_{r1}", "Compensated voltage filter time constant"},
              {ReeceParameters::Kc, "p.u.", "K_c", "Reactive droop gain"},
              {ReeceParameters::Ke, "p.u.", "K_e", "Scale of the negative active-current limit"},
              {ReeceParameters::Vblkh, "p.u.", "V_\\mathrm{blkh}", "Voltage above which the converter is blocked"},
              {ReeceParameters::Vblkl, "p.u.", "V_\\mathrm{blkl}", "Voltage below which the converter is blocked"},
              {ReeceParameters::Tblkdelay, "s", "T_\\mathrm{blk}", "Release delay after a block"},
              {ReeceParameters::Vq1, "p.u.", "V_{\\mathrm{q},1}", "Voltage 1 of the reactive-current limit table"},
              {ReeceParameters::Iq1, "p.u.", "I_{\\mathrm{q},1}^{\\max}", "Current 1 of the reactive-current limit table"},
              {ReeceParameters::Vq2, "p.u.", "V_{\\mathrm{q},2}", "Voltage 2 of the reactive-current limit table"},
              {ReeceParameters::Iq2, "p.u.", "I_{\\mathrm{q},2}^{\\max}", "Current 2 of the reactive-current limit table"},
              {ReeceParameters::Vq3, "p.u.", "V_{\\mathrm{q},3}", "Voltage 3 of the reactive-current limit table"},
              {ReeceParameters::Iq3, "p.u.", "I_{\\mathrm{q},3}^{\\max}", "Current 3 of the reactive-current limit table"},
              {ReeceParameters::Vq4, "p.u.", "V_{\\mathrm{q},4}", "Voltage 4 of the reactive-current limit table"},
              {ReeceParameters::Iq4, "p.u.", "I_{\\mathrm{q},4}^{\\max}", "Current 4 of the reactive-current limit table"},
              {ReeceParameters::Vq5, "p.u.", "V_{\\mathrm{q},5}", "Voltage 5 of the reactive-current limit table"},
              {ReeceParameters::Iq5, "p.u.", "I_{\\mathrm{q},5}^{\\max}", "Current 5 of the reactive-current limit table"},
              {ReeceParameters::Vq6, "p.u.", "V_{\\mathrm{q},6}", "Voltage 6 of the reactive-current limit table"},
              {ReeceParameters::Iq6, "p.u.", "I_{\\mathrm{q},6}^{\\max}", "Current 6 of the reactive-current limit table"},
              {ReeceParameters::Vq7, "p.u.", "V_{\\mathrm{q},7}", "Voltage 7 of the reactive-current limit table"},
              {ReeceParameters::Iq7, "p.u.", "I_{\\mathrm{q},7}^{\\max}", "Current 7 of the reactive-current limit table"},
              {ReeceParameters::Vq8, "p.u.", "V_{\\mathrm{q},8}", "Voltage 8 of the reactive-current limit table"},
              {ReeceParameters::Iq8, "p.u.", "I_{\\mathrm{q},8}^{\\max}", "Current 8 of the reactive-current limit table"},
              {ReeceParameters::Vq9, "p.u.", "V_{\\mathrm{q},9}", "Voltage 9 of the reactive-current limit table"},
              {ReeceParameters::Iq9, "p.u.", "I_{\\mathrm{q},9}^{\\max}", "Current 9 of the reactive-current limit table"},
              {ReeceParameters::Vq10, "p.u.", "V_{\\mathrm{q},10}", "Voltage 10 of the reactive-current limit table"},
              {ReeceParameters::Iq10, "p.u.", "I_{\\mathrm{q},10}^{\\max}", "Current 10 of the reactive-current limit table"},
              {ReeceParameters::Vp1, "p.u.", "V_{\\mathrm{p},1}", "Voltage 1 of the active-current limit table"},
              {ReeceParameters::Ip1, "p.u.", "I_{\\mathrm{p},1}^{\\max}", "Current 1 of the active-current limit table"},
              {ReeceParameters::Vp2, "p.u.", "V_{\\mathrm{p},2}", "Voltage 2 of the active-current limit table"},
              {ReeceParameters::Ip2, "p.u.", "I_{\\mathrm{p},2}^{\\max}", "Current 2 of the active-current limit table"},
              {ReeceParameters::Vp3, "p.u.", "V_{\\mathrm{p},3}", "Voltage 3 of the active-current limit table"},
              {ReeceParameters::Ip3, "p.u.", "I_{\\mathrm{p},3}^{\\max}", "Current 3 of the active-current limit table"},
              {ReeceParameters::Vp4, "p.u.", "V_{\\mathrm{p},4}", "Voltage 4 of the active-current limit table"},
              {ReeceParameters::Ip4, "p.u.", "I_{\\mathrm{p},4}^{\\max}", "Current 4 of the active-current limit table"},
              {ReeceParameters::Vp5, "p.u.", "V_{\\mathrm{p},5}", "Voltage 5 of the active-current limit table"},
              {ReeceParameters::Ip5, "p.u.", "I_{\\mathrm{p},5}^{\\max}", "Current 5 of the active-current limit table"},
              {ReeceParameters::Vp6, "p.u.", "V_{\\mathrm{p},6}", "Voltage 6 of the active-current limit table"},
              {ReeceParameters::Ip6, "p.u.", "I_{\\mathrm{p},6}^{\\max}", "Current 6 of the active-current limit table"},
              {ReeceParameters::Vp7, "p.u.", "V_{\\mathrm{p},7}", "Voltage 7 of the active-current limit table"},
              {ReeceParameters::Ip7, "p.u.", "I_{\\mathrm{p},7}^{\\max}", "Current 7 of the active-current limit table"},
              {ReeceParameters::Vp8, "p.u.", "V_{\\mathrm{p},8}", "Voltage 8 of the active-current limit table"},
              {ReeceParameters::Ip8, "p.u.", "I_{\\mathrm{p},8}^{\\max}", "Current 8 of the active-current limit table"},
              {ReeceParameters::Vp9, "p.u.", "V_{\\mathrm{p},9}", "Voltage 9 of the active-current limit table"},
              {ReeceParameters::Ip9, "p.u.", "I_{\\mathrm{p},9}^{\\max}", "Current 9 of the active-current limit table"},
              {ReeceParameters::Vp10, "p.u.", "V_{\\mathrm{p},10}", "Voltage 10 of the active-current limit table"},
              {ReeceParameters::Ip10, "p.u.", "I_{\\mathrm{p},10}^{\\max}", "Current 10 of the active-current limit table"},
          }},
          .buses          = {{
              {ReeceBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {ReeceSignalInputs::speed, "Generator speed deviation"},
              {ReeceSignalInputs::pe, "Active power of the converter, system base"},
              {ReeceSignalInputs::qgen, "Reactive power of the converter, system base"},
              {ReeceSignalInputs::ir, "Terminal current of the converter, real component, system base"},
              {ReeceSignalInputs::ii, "Terminal current of the converter, imaginary component, system base"},
              {ReeceSignalInputs::paux, "Auxiliary active-power signal, system base"},
              {ReeceSignalInputs::qext, "Reactive-power reference"},
              {ReeceSignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {ReeceSignalOutputs::iqcmd, "Reactive-current command output"},
              {ReeceSignalOutputs::ipcmd, "Active-current command output"},
          }},
          .monitors       = {{
              {ReeceMonitorableVariables::iqcmd, "p.u.", "Reactive-current command output, system base"},
              {ReeceMonitorableVariables::ipcmd, "p.u.", "Active-current command output, system base"},
              {ReeceMonitorableVariables::vmeas, "p.u.", "Filtered terminal voltage"},
              {ReeceMonitorableVariables::pmeas, "p.u.", "Filtered electrical power, component base"},
              {ReeceMonitorableVariables::vcomp, "p.u.", "Filtered compensated voltage"},
              {ReeceMonitorableVariables::pord, "p.u.", "Active-power order, component base"},
              {ReeceMonitorableVariables::qref, "p.u.", "Selected reactive-power reference, component base"},
              {ReeceMonitorableVariables::sdip, "-", "Voltage dip indicator, $s_\\mathrm{dip}$"},
              {ReeceMonitorableVariables::iqmax, "p.u.", "Reactive-current limit, component base"},
              {ReeceMonitorableVariables::ipmax, "p.u.", "Active-current limit, component base"},
              {ReeceMonitorableVariables::iqv, "p.u.", "Reactive-current injection, component base"},
              {ReeceMonitorableVariables::vqctrl, "p.u.", "Reactive-power control output, current on component base with $M_Q = 2$"},
              {ReeceMonitorableVariables::iqbase, "p.u.", "Voltage control output, component base"},
          }},
          .initial_values = {{
              {ReeceInitialValues::iqcmd, "p.u.", "Reactive-current command output"},
              {ReeceInitialValues::ipcmd, "p.u.", "Active-current command output"},
              {ReeceInitialValues::speed, "p.u.", "Generator speed deviation"},
              {ReeceInitialValues::pe, "p.u.", "Active power of the converter"},
              {ReeceInitialValues::qgen, "p.u.", "Reactive power of the converter"},
              {ReeceInitialValues::ir, "p.u.", "Terminal current of the converter, real component"},
              {ReeceInitialValues::ii, "p.u.", "Terminal current of the converter, imaginary component"},
              {ReeceInitialValues::paux, "p.u.", "Auxiliary active-power signal"},
              {ReeceInitialValues::qext, "p.u.", "Reactive-power reference"},
              {ReeceInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(REECE_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
