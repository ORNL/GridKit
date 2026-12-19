/**
 * @file ReeceData.hpp
 * @brief Modeling data for REECE.
 */
#pragma once
#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      enum class ReeceParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{base}\f$ Converter power base
        Vcmpflag,  ///< \f$s_\mathrm{comp}\f$ Voltage compensation
        PfFlag,    ///< \f$s_\mathrm{pf}\f$ Power-factor control
        VFlag,     ///< \f$s_V\f$ Voltage-reference selector
        QFlag,     ///< \f$s_Q\f$ Reactive control mode
        PEflag,    ///< \f$s_\mathrm{pe}\f$ Local active-power PI control
        Pflag,     ///< \f$s_P\f$ Multiply active-power reference by generator speed
        Pqflag,    ///< \f$s_\mathrm{pq}\f$ Normal and fault current priority
        PqflagFRT, ///< \f$s_\mathrm{frt}\f$ Normal and fault current priority
        Trv,       ///< \f$T_\mathrm{rv}\f$ Terminal and compensated voltage filter time constants
        Tr1,       ///< \f$T_\mathrm{r1}\f$ Terminal and compensated voltage filter time constants
        Rc,        ///< \f$R_c\f$ Compensation resistance and reactance
        Xc,        ///< \f$X_c\f$ Compensation resistance and reactance
        Kc,        ///< \f$K_c\f$ Reactive droop gain
        Vdip,      ///< \f$V_\mathrm{dip}\f$ Voltage-dip thresholds
        Vup,       ///< \f$V_\mathrm{up}\f$ Voltage-dip thresholds
        Vref0,     ///< \f$V^\mathrm{ref}\f$ Injection reference and voltage bias
        Vref1,     ///< \f$V^\mathrm{bias}\f$ Injection reference and voltage bias
        dbd1,      ///< \f$D_1^\mathrm{db}\f$ Voltage-error deadband thresholds
        dbd2,      ///< \f$D_2^\mathrm{db}\f$ Voltage-error deadband thresholds
        kqv,       ///< \f$K_\mathrm{qv}\f$ Reactive-current injection gain
        Iql1,      ///< \f$I_{q,\mathrm{inj}}^{\min},I_{q,\mathrm{inj}}^{\max}\f$ Reactive-current injection limits
        Iqh1,      ///< \f$I_{q,\mathrm{inj}}^{\min},I_{q,\mathrm{inj}}^{\max}\f$ Reactive-current injection limits
        Iqfrz,     ///< \f$I_q^\mathrm{frz}\f$ Post-dip reactive current
        Thld,      ///< \f$T_\mathrm{hld}\f$ Reactive and active current hold times
        Thld2,     ///< \f$T_\mathrm{hld2}\f$ Reactive and active current hold times
        Tp,        ///< \f$T_\mathrm{p}\f$ Electrical-power filter time constant
        QVmin,     ///< \f$Q_V^{\min}\f$ Incoming Q or voltage limits
        QVmax,     ///< \f$Q_V^{\max}\f$ Incoming Q or voltage limits
        Vmin,      ///< \f$V^{\min}\f$ Voltage-reference limits
        Vmax,      ///< \f$V^{\max}\f$ Voltage-reference limits
        Kqp,       ///< \f$K_\mathrm{qp}\f$ Q, voltage, and active-power proportional gains
        Kvp,       ///< \f$K_\mathrm{vp}\f$ Q, voltage, and active-power proportional gains
        Kpp,       ///< \f$K_\mathrm{pp}\f$ Q, voltage, and active-power proportional gains
        Kqi,       ///< \f$K_\mathrm{qi}\f$ Q, voltage, and active-power integral gains
        Kvi,       ///< \f$K_\mathrm{vi}\f$ Q, voltage, and active-power integral gains
        Kpi,       ///< \f$K_\mathrm{pi}\f$ Q, voltage, and active-power integral gains
        Tiq,       ///< \f$T_\mathrm{iq}\f$ Reactive-current and power-order lag time constants
        Tpord,     ///< \f$T_\mathrm{pord}\f$ Reactive-current and power-order lag time constants
        dPmin,     ///< \f$R_P^{\min}\f$ Active-power reference rate limits
        dPmax,     ///< \f$R_P^{\max}\f$ Active-power reference rate limits
        Pmin,      ///< \f$P^{\min}\f$ Power-order limits
        Pmax,      ///< \f$P^{\max}\f$ Power-order limits
        Imax,      ///< \f$I^{\max}\f$ Total converter current limit
        Ke,        ///< \f$K_\mathrm{e}\f$ Charging-current fraction
        Vblkl,     ///< \f$V_\mathrm{blk}^{\min}\f$ Blocking thresholds
        Vblkh,     ///< \f$V_\mathrm{blk}^{\max}\f$ Blocking thresholds
        Tblkdelay, ///< \f$T_\mathrm{blk}\f$ Unblocking delay
        Vp1,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Ip1,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Vp2,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Ip2,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Vp3,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Ip3,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Vp4,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Ip4,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Vp5,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Ip5,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Vp6,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Ip6,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Vp7,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Ip7,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Vp8,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Ip8,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Vp9,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Ip9,       ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Vp10,      ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Ip10,      ///< \f$V_{p,j},I_{p,j}\f$ Active-current limit curve
        Vq1,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Iq1,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Vq2,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Iq2,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Vq3,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Iq3,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Vq4,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Iq4,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Vq5,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Iq5,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Vq6,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Iq6,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Vq7,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Iq7,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Vq8,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Iq8,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Vq9,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Iq9,       ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Vq10,      ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
        Iq10,      ///< \f$V_{q,j},I_{q,j}\f$ Reactive-current limit curve
      };

      enum class ReeceBuses : size_t
      {
        bus, ///< Terminal voltage
      };

      enum class ReeceSignalInputs : size_t
      {
        ir,     ///< Terminal-current real component
        ii,     ///< Terminal-current imaginary component
        pe,     ///< Electrical active power
        qgen,   ///< Electrical reactive power
        speed,  ///< Generator speed deviation
        paux,   ///< Auxiliary active power
        qext,   ///< Reactive-power or voltage reference
        pfaref, ///< Power-factor angle reference
        pref,   ///< Active-power reference
      };

      enum class ReeceSignalOutputs : size_t
      {
        iqcmd, ///< Reactive-current command
        ipcmd, ///< Active-current command
        pord,  ///< Active-power order
        dip,   ///< Voltage-dip indication
        block, ///< Converter blocking signal
      };

      enum class ReeceMonitorableVariables : size_t
      {
        ipcmd, ///< Active-current command
        iqcmd, ///< Reactive-current command
        pord,  ///< Active-power order
        vmeas, ///< Filtered terminal voltage
        dip,   ///< Voltage-dip indication
        block, ///< Converter blocking signal
      };

      enum class ReeceInitialValues : size_t
      {
        ir,     ///< Terminal-current real component
        ii,     ///< Terminal-current imaginary component
        pe,     ///< Electrical active power
        qgen,   ///< Electrical reactive power
        speed,  ///< Generator speed deviation
        paux,   ///< Auxiliary active power
        qext,   ///< Reactive-power or voltage reference
        pfaref, ///< Power-factor angle reference
        pref,   ///< Active-power reference
        iqcmd,  ///< Reactive-current command
        ipcmd,  ///< Active-current command
        pord,   ///< Active-power order
        dip,    ///< Voltage-dip indication
        block,  ///< Converter blocking signal
      };

      template <typename real_type, typename index_type>
      using ReeceData = ComponentData<real_type, index_type, ReeceParameters, ReeceBuses, ReeceSignalInputs, ReeceSignalOutputs, ReeceMonitorableVariables, ReeceInitialValues>;

      using ReeceManifest = ComponentManifest<ReeceParameters,
                                              ReeceBuses,
                                              ReeceSignalInputs,
                                              ReeceSignalOutputs,
                                              ReeceMonitorableVariables,
                                              ReeceInitialValues>;

      inline constexpr ReeceManifest REECE_MANIFEST{
          .class_name     = "Reece",
          .description    = "REECE supplies active- and reactive-current commands to a renewable generator/converter.",
          .parameters     = {{
              {ReeceParameters::mva, "MVA", "S^\\mathrm{base}", "Converter power base"},
              {ReeceParameters::Vcmpflag, "boolean", "s_\\mathrm{comp}", "Voltage compensation"},
              {ReeceParameters::PfFlag, "boolean", "s_\\mathrm{pf}", "Power-factor control"},
              {ReeceParameters::VFlag, "boolean", "s_V", "Voltage-reference selector"},
              {ReeceParameters::QFlag, "integer", "s_Q", "Reactive control mode"},
              {ReeceParameters::PEflag, "boolean", "s_\\mathrm{pe}", "Local active-power PI control"},
              {ReeceParameters::Pflag, "boolean", "s_P", "Multiply active-power reference by generator speed"},
              {ReeceParameters::Pqflag, "boolean", "s_\\mathrm{pq}", "Normal and fault current priority"},
              {ReeceParameters::PqflagFRT, "boolean", "s_\\mathrm{frt}", "Normal and fault current priority"},
              {ReeceParameters::Trv, "s", "T_\\mathrm{rv}", "Terminal and compensated voltage filter time constants"},
              {ReeceParameters::Tr1, "s", "T_\\mathrm{r1}", "Terminal and compensated voltage filter time constants"},
              {ReeceParameters::Rc, "p.u.", "R_c", "Compensation resistance and reactance"},
              {ReeceParameters::Xc, "p.u.", "X_c", "Compensation resistance and reactance"},
              {ReeceParameters::Kc, "p.u.", "K_c", "Reactive droop gain"},
              {ReeceParameters::Vdip, "p.u.", "V_\\mathrm{dip}", "Voltage-dip thresholds"},
              {ReeceParameters::Vup, "p.u.", "V_\\mathrm{up}", "Voltage-dip thresholds"},
              {ReeceParameters::Vref0, "p.u.", "V^\\mathrm{ref}", "Injection reference and voltage bias"},
              {ReeceParameters::Vref1, "p.u.", "V^\\mathrm{bias}", "Injection reference and voltage bias"},
              {ReeceParameters::dbd1, "p.u.", "D_1^\\mathrm{db}", "Voltage-error deadband thresholds"},
              {ReeceParameters::dbd2, "p.u.", "D_2^\\mathrm{db}", "Voltage-error deadband thresholds"},
              {ReeceParameters::kqv, "p.u.", "K_\\mathrm{qv}", "Reactive-current injection gain"},
              {ReeceParameters::Iql1, "p.u.", "I_{q,\\mathrm{inj}}^{\\min},I_{q,\\mathrm{inj}}^{\\max}", "Reactive-current injection limits"},
              {ReeceParameters::Iqh1, "p.u.", "I_{q,\\mathrm{inj}}^{\\min},I_{q,\\mathrm{inj}}^{\\max}", "Reactive-current injection limits"},
              {ReeceParameters::Iqfrz, "p.u.", "I_q^\\mathrm{frz}", "Post-dip reactive current"},
              {ReeceParameters::Thld, "s", "T_\\mathrm{hld}", "Reactive and active current hold times"},
              {ReeceParameters::Thld2, "s", "T_\\mathrm{hld2}", "Reactive and active current hold times"},
              {ReeceParameters::Tp, "s", "T_\\mathrm{p}", "Electrical-power filter time constant"},
              {ReeceParameters::QVmin, "p.u.", "Q_V^{\\min}", "Incoming Q or voltage limits"},
              {ReeceParameters::QVmax, "p.u.", "Q_V^{\\max}", "Incoming Q or voltage limits"},
              {ReeceParameters::Vmin, "p.u.", "V^{\\min}", "Voltage-reference limits"},
              {ReeceParameters::Vmax, "p.u.", "V^{\\max}", "Voltage-reference limits"},
              {ReeceParameters::Kqp, "p.u.", "K_\\mathrm{qp}", "Q, voltage, and active-power proportional gains"},
              {ReeceParameters::Kvp, "p.u.", "K_\\mathrm{vp}", "Q, voltage, and active-power proportional gains"},
              {ReeceParameters::Kpp, "p.u.", "K_\\mathrm{pp}", "Q, voltage, and active-power proportional gains"},
              {ReeceParameters::Kqi, "p.u./s", "K_\\mathrm{qi}", "Q, voltage, and active-power integral gains"},
              {ReeceParameters::Kvi, "p.u./s", "K_\\mathrm{vi}", "Q, voltage, and active-power integral gains"},
              {ReeceParameters::Kpi, "p.u./s", "K_\\mathrm{pi}", "Q, voltage, and active-power integral gains"},
              {ReeceParameters::Tiq, "s", "T_\\mathrm{iq}", "Reactive-current and power-order lag time constants"},
              {ReeceParameters::Tpord, "s", "T_\\mathrm{pord}", "Reactive-current and power-order lag time constants"},
              {ReeceParameters::dPmin, "p.u./s", "R_P^{\\min}", "Active-power reference rate limits"},
              {ReeceParameters::dPmax, "p.u./s", "R_P^{\\max}", "Active-power reference rate limits"},
              {ReeceParameters::Pmin, "p.u.", "P^{\\min}", "Power-order limits"},
              {ReeceParameters::Pmax, "p.u.", "P^{\\max}", "Power-order limits"},
              {ReeceParameters::Imax, "p.u.", "I^{\\max}", "Total converter current limit"},
              {ReeceParameters::Ke, "-", "K_\\mathrm{e}", "Charging-current fraction"},
              {ReeceParameters::Vblkl, "p.u.", "V_\\mathrm{blk}^{\\min}", "Blocking thresholds"},
              {ReeceParameters::Vblkh, "p.u.", "V_\\mathrm{blk}^{\\max}", "Blocking thresholds"},
              {ReeceParameters::Tblkdelay, "s", "T_\\mathrm{blk}", "Unblocking delay"},
              {ReeceParameters::Vp1, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Ip1, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Vp2, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Ip2, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Vp3, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Ip3, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Vp4, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Ip4, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Vp5, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Ip5, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Vp6, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Ip6, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Vp7, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Ip7, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Vp8, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Ip8, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Vp9, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Ip9, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Vp10, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Ip10, "p.u.", "V_{p,j},I_{p,j}", "Active-current limit curve"},
              {ReeceParameters::Vq1, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Iq1, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Vq2, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Iq2, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Vq3, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Iq3, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Vq4, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Iq4, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Vq5, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Iq5, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Vq6, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Iq6, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Vq7, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Iq7, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Vq8, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Iq8, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Vq9, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Iq9, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Vq10, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
              {ReeceParameters::Iq10, "p.u.", "V_{q,j},I_{q,j}", "Reactive-current limit curve"},
          }},
          .buses          = {{
              {ReeceBuses::bus, "Terminal voltage"},
          }},
          .inputs         = {{
              {ReeceSignalInputs::ir, "Terminal-current real component"},
              {ReeceSignalInputs::ii, "Terminal-current imaginary component"},
              {ReeceSignalInputs::pe, "Electrical active power"},
              {ReeceSignalInputs::qgen, "Electrical reactive power"},
              {ReeceSignalInputs::speed, "Generator speed deviation"},
              {ReeceSignalInputs::paux, "Auxiliary active power"},
              {ReeceSignalInputs::qext, "Reactive-power or voltage reference"},
              {ReeceSignalInputs::pfaref, "Power-factor angle reference"},
              {ReeceSignalInputs::pref, "Active-power reference"},
          }},
          .outputs        = {{
              {ReeceSignalOutputs::iqcmd, "Reactive-current command"},
              {ReeceSignalOutputs::ipcmd, "Active-current command"},
              {ReeceSignalOutputs::pord, "Active-power order"},
              {ReeceSignalOutputs::dip, "Voltage-dip indication"},
              {ReeceSignalOutputs::block, "Converter blocking signal"},
          }},
          .monitors       = {{
              {ReeceMonitorableVariables::ipcmd, "p.u.", "Active-current command"},
              {ReeceMonitorableVariables::iqcmd, "p.u.", "Reactive-current command"},
              {ReeceMonitorableVariables::pord, "p.u.", "Active-power order"},
              {ReeceMonitorableVariables::vmeas, "p.u.", "Filtered terminal voltage"},
              {ReeceMonitorableVariables::dip, "-", "Voltage-dip indication"},
              {ReeceMonitorableVariables::block, "-", "Converter blocking signal"},
          }},
          .initial_values = {{
              {ReeceInitialValues::ir, "p.u.", "Terminal-current real component"},
              {ReeceInitialValues::ii, "p.u.", "Terminal-current imaginary component"},
              {ReeceInitialValues::pe, "p.u.", "Electrical active power"},
              {ReeceInitialValues::qgen, "p.u.", "Electrical reactive power"},
              {ReeceInitialValues::speed, "p.u.", "Generator speed deviation"},
              {ReeceInitialValues::paux, "p.u.", "Auxiliary active power"},
              {ReeceInitialValues::qext, "p.u.", "Reactive-power or voltage reference"},
              {ReeceInitialValues::pfaref, "rad", "Power-factor angle reference"},
              {ReeceInitialValues::pref, "p.u.", "Active-power reference"},
              {ReeceInitialValues::iqcmd, "p.u.", "Reactive-current command"},
              {ReeceInitialValues::ipcmd, "p.u.", "Active-current command"},
              {ReeceInitialValues::pord, "p.u.", "Active-power order"},
              {ReeceInitialValues::dip, "binary", "Voltage-dip indication"},
              {ReeceInitialValues::block, "binary", "Converter blocking signal"},
          }},
      };
      static_assert(REECE_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
