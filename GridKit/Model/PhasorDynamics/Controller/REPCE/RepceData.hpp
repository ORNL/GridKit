/**
 * @file RepceData.hpp
 * @brief Modeling data for REPCE.
 */
#pragma once
#include <cmath>
#include <stdexcept>

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
// Numbered keys are contiguous so all ports use the standard component schema.
#define GRIDKIT_REPCE_KEYS(name) name##1, name##2, name##3, name##4, name##5, name##6, name##7, name##8, name##9, name##10,          \
                                 name##11, name##12, name##13, name##14, name##15, name##16, name##17, name##18, name##19, name##20, \
                                 name##21, name##22, name##23, name##24, name##25, name##26, name##27, name##28, name##29, name##30, \
                                 name##31, name##32, name##33, name##34, name##35, name##36, name##37, name##38, name##39, name##40, \
                                 name##41, name##42, name##43, name##44, name##45, name##46, name##47, name##48, name##49, name##50

      enum class RepceParameters : size_t
      {
        mva,         ///< \f$S^\mathrm{base}\f$ Plant power base
        RefFlag,     ///< \f$s_\mathrm{ref}\f$ Reactive control mode
        VcompFlag,   ///< \f$s_\mathrm{comp}\f$ Voltage compensation
        QVCntrlMode, ///< \f$s_\mathrm{v}\f$ Unit command selector
        PFlimFlag,   ///< \f$s_\mathrm{pf}\f$ Derive Q limits from initial power factor bounds
        Qffwrd_flag, ///< \f$s_\mathrm{qff}\f$ Reactive feedforward
        Pefd_flag,   ///< \f$s_\mathrm{pfb}\f$ Active-power feedback
        Ffwrd_flag,  ///< \f$s_\mathrm{pff}\f$ Active feedforward
        Pfdbk_Flag,  ///< \f$s_\mathrm{set}\f$ Power-factor calculation
        Freqflag,    ///< \f$s_\mathrm{freq}\f$ Primary and secondary frequency response
        SFRflag,     ///< \f$s_\mathrm{sfr}\f$ Primary and secondary frequency response
        Tfltr,       ///< \f$T_\mathrm{fltr}\f$ Voltage, Q, and P measurement time constants
        Tq,          ///< \f$T_\mathrm{q}\f$ Voltage, Q, and P measurement time constants
        Tp,          ///< \f$T_\mathrm{p}\f$ Voltage, Q, and P measurement time constants
        Rc,          ///< \f$R_c\f$ Line-drop resistance and reactance
        Xc,          ///< \f$X_c\f$ Line-drop resistance and reactance
        Kc,          ///< \f$K_c\f$ Reactive droop gain and filter time constant
        Tc,          ///< \f$T_c\f$ Reactive droop gain and filter time constant
        Vfrz,        ///< \f$V_\mathrm{frz}\f$ Control freeze thresholds
        Vfrzhigh,    ///< \f$V_\mathrm{frz}^\mathrm{high}\f$ Control freeze thresholds
        Tfrz,        ///< \f$T_\mathrm{frz}\f$ Post-fault freeze duration
        Vrefmin,     ///< \f$V_\mathrm{ref}^{\min}\f$ Voltage reference limits
        Vrefmax,     ///< \f$V_\mathrm{ref}^{\max}\f$ Voltage reference limits
        Qrefmin,     ///< \f$Q_\mathrm{ref}^{\min}\f$ Reactive-power reference limits
        Qrefmax,     ///< \f$Q_\mathrm{ref}^{\max}\f$ Reactive-power reference limits
        dqrefmin,    ///< \f$R_{Q,\mathrm{ref}}^{\min},R_{Q,\mathrm{ref}}^{\max}\f$ Q reference rate limits
        dqrefmax,    ///< \f$R_{Q,\mathrm{ref}}^{\min},R_{Q,\mathrm{ref}}^{\max}\f$ Q reference rate limits
        pfmin,       ///< \f$F^{\min}\f$ Signed power-factor bounds
        pfmax,       ///< \f$F^{\max}\f$ Signed power-factor bounds
        Qminpom,     ///< \f$Q_\mathrm{pom}^{\min}\f$ Reactive-power setpoint limits
        Qmaxpom,     ///< \f$Q_\mathrm{pom}^{\max}\f$ Reactive-power setpoint limits
        Kdqdv,       ///< \f$K_\mathrm{dq}\f$ Voltage-to-Q droop gain
        Dbdqv,       ///< \f$D_\mathrm{qv}\f$ Symmetric voltage deadband half-width
        Kpqv,        ///< \f$K_\mathrm{pqv}\f$ Outer voltage PI gains
        Kiqv,        ///< \f$K_\mathrm{iqv}\f$ Outer voltage PI gains
        Eqvmin,      ///< \f$e_\mathrm{qv}^{\min}\f$ Outer voltage error limits
        Eqvmax,      ///< \f$e_\mathrm{qv}^{\max}\f$ Outer voltage error limits
        Tqv,         ///< \f$T_\mathrm{qv}\f$ Outer voltage PI output lag
        dbd1q,       ///< \f$D_{Q,1},D_{Q,2}\f$ Q error deadband
        dbd2q,       ///< \f$D_{Q,1},D_{Q,2}\f$ Q error deadband
        dbd1v,       ///< \f$D_{V,1},D_{V,2}\f$ Voltage error deadband
        dbd2v,       ///< \f$D_{V,1},D_{V,2}\f$ Voltage error deadband
        Qemin,       ///< \f$e_Q^{\min}\f$ Q error limits
        Qemax,       ///< \f$e_Q^{\max}\f$ Q error limits
        Vemin,       ///< \f$e_V^{\min}\f$ Voltage error limits
        Vemax,       ///< \f$e_V^{\max}\f$ Voltage error limits
        Kpq,         ///< \f$K_\mathrm{pq}\f$ Main PI gains for Q error
        Kiq,         ///< \f$K_\mathrm{iq}\f$ Main PI gains for Q error
        Kpv,         ///< \f$K_\mathrm{pv}\f$ Main PI gains for voltage error
        Kiv,         ///< \f$K_\mathrm{iv}\f$ Main PI gains for voltage error
        Qimin,       ///< \f$Q_\mathrm{i}^{\min}\f$ Reactive PI limits
        Qimax,       ///< \f$Q_\mathrm{i}^{\max}\f$ Reactive PI limits
        Qmin,        ///< \f$Q^{\min}\f$ Reactive command limits
        Qmax,        ///< \f$Q^{\max}\f$ Reactive command limits
        Vmin,        ///< \f$V^{\min}\f$ Voltage command limits
        Vmax,        ///< \f$V^{\max}\f$ Voltage command limits
        Qrmin,       ///< \f$R_Q^{\min}\f$ Reactive command rate limits
        Qrmax,       ///< \f$R_Q^{\max}\f$ Reactive command rate limits
        Vrmin,       ///< \f$R_V^{\min}\f$ Voltage command rate limits
        Vrmax,       ///< \f$R_V^{\max}\f$ Voltage command rate limits
        Tfv,         ///< \f$T_\mathrm{fv}\f$ Reactive command lag
        Tfrq,        ///< \f$T_\mathrm{frq}\f$ Frequency measurement time constant
        frmin,       ///< \f$f^{\min}\f$ Measured frequency limits
        frmax,       ///< \f$f^{\max}\f$ Measured frequency limits
        fdbd1,       ///< \f$D_1^f\f$ Primary and secondary deadbands
        fdbd2,       ///< \f$D_2^f\f$ Primary and secondary deadbands
        fdbd3,       ///< \f$D_3^f\f$ Primary and secondary deadbands
        fdbd4,       ///< \f$D_4^f\f$ Primary and secondary deadbands
        dfmin,       ///< \f$\Delta f_1^{\min}\f$ Primary frequency error limits
        dfmax,       ///< \f$\Delta f_1^{\max}\f$ Primary frequency error limits
        dfmin1,      ///< \f$\Delta f_2^{\min}\f$ Secondary frequency error limits
        dfmax1,      ///< \f$\Delta f_2^{\max}\f$ Secondary frequency error limits
        Ddn,         ///< \f$D_{\mathrm{dn},1},D_{\mathrm{up},1}\f$ Primary over- and underfrequency gains
        Dup,         ///< \f$D_{\mathrm{dn},1},D_{\mathrm{up},1}\f$ Primary over- and underfrequency gains
        Ddn1,        ///< \f$D_{\mathrm{dn},2},D_{\mathrm{up},2}\f$ Secondary over- and underfrequency gains
        Dup1,        ///< \f$D_{\mathrm{dn},2},D_{\mathrm{up},2}\f$ Secondary over- and underfrequency gains
        Tpfr,        ///< \f$T_1^f\f$ Primary and secondary response lags
        Tsfr,        ///< \f$T_2^f\f$ Primary and secondary response lags
        dprmin,      ///< \f$R_{P,\mathrm{ref}}^{\min},R_{P,\mathrm{ref}}^{\max}\f$ Plant reference rate limits
        dprmax,      ///< \f$R_{P,\mathrm{ref}}^{\min},R_{P,\mathrm{ref}}^{\max}\f$ Plant reference rate limits
        Prefmin,     ///< \f$P_\mathrm{ref}^{\min}\f$ Total active-power setpoint limits
        Prefmax,     ///< \f$P_\mathrm{ref}^{\max}\f$ Total active-power setpoint limits
        femin,       ///< \f$e_P^{\min}\f$ Active-power error limits
        femax,       ///< \f$e_P^{\max}\f$ Active-power error limits
        Kpg,         ///< \f$K_\mathrm{pg}\f$ Active-power PI gains
        Kig,         ///< \f$K_\mathrm{ig}\f$ Active-power PI gains
        Pimin,       ///< \f$P_\mathrm{i}^{\min}\f$ Active PI limits
        Pimax,       ///< \f$P_\mathrm{i}^{\max}\f$ Active PI limits
        Pmin,        ///< \f$P^{\min}\f$ Active command limits
        Pmax,        ///< \f$P^{\max}\f$ Active command limits
        Prmin,       ///< \f$R_P^{\min}\f$ Active command rate limits
        Prmax,       ///< \f$R_P^{\max}\f$ Active command rate limits
        Tlag,        ///< \f$T_\mathrm{lag}\f$ Active command lag
        Rloss,       ///< \f$R_\mathrm{loss}\f$ Loss coefficients
        Xloss,       ///< \f$X_\mathrm{loss}\f$ Loss coefficients
        nshunt,      ///< \f$n_\mathrm{sh}\f$ Number of switched shunts
        Qdn1,        ///< \f$Q_{\mathrm{dn},1},Q_{\mathrm{dn},2}\f$ Inductive thresholds
        Qdn2,        ///< \f$Q_{\mathrm{dn},1},Q_{\mathrm{dn},2}\f$ Inductive thresholds
        Qup1,        ///< \f$Q_{\mathrm{up},1},Q_{\mathrm{up},2}\f$ Capacitive thresholds
        Qup2,        ///< \f$Q_{\mathrm{up},1},Q_{\mathrm{up},2}\f$ Capacitive thresholds
        Tdelay1,     ///< \f$T_{\mathrm{delay},1},T_{\mathrm{delay},2}\f$ Stage delays
        Tdelay2,     ///< \f$T_{\mathrm{delay},1},T_{\mathrm{delay},2}\f$ Stage delays
        Tmssbrk,     ///< \f$T_\mathrm{brk}\f$ Breaker delay
        Tout,        ///< \f$T_\mathrm{out}\f$ Capacitor discharge time
        GRIDKIT_REPCE_KEYS(mva),
        GRIDKIT_REPCE_KEYS(Kz),
        GRIDKIT_REPCE_KEYS(Kw),
        GRIDKIT_REPCE_KEYS(Tz),
        GRIDKIT_REPCE_KEYS(Tw),
        GRIDKIT_REPCE_KEYS(reactor),
      };
      auto adl_magic_enum_define_range(RepceParameters) -> magic_enum::customize::adl_info<0, static_cast<int>(RepceParameters::reactor50)>;

      enum class RepceBuses : size_t
      {
        bus, ///< Regulated bus voltage
      };

      enum class RepceSignalInputs : size_t
      {
        ir,      ///< Branch-current real component
        ii,      ///< Branch-current imaginary component
        p,       ///< Branch active power
        q,       ///< Branch reactive power
        freq,    ///< Absolute frequency
        freqref, ///< Absolute frequency reference
        vaux,    ///< Auxiliary voltage
        paux,    ///< Auxiliary active power
        vref,    ///< Voltage reference
        qref,    ///< Reactive-power reference
        pfref,   ///< Signed power-factor reference
        pref,    ///< Plant active-power reference
        qinv,    ///< Total inverter reactive power
        online,  ///< Unit status, 1 online and 0 offline
        GRIDKIT_REPCE_KEYS(online),
      };

      enum class RepceSignalOutputs : size_t
      {
        pext, ///< Unit active-power command
        qext, ///< Unit reactive-power or voltage command
        GRIDKIT_REPCE_KEYS(pext),
        GRIDKIT_REPCE_KEYS(qext),
        GRIDKIT_REPCE_KEYS(shunt),
      };
      auto adl_magic_enum_define_range(RepceSignalOutputs) -> magic_enum::customize::adl_info<0, static_cast<int>(RepceSignalOutputs::shunt50)>;

      enum class RepceMonitorableVariables : size_t
      {
        pext,  ///< Unit active-power command
        qext,  ///< Unit reactive-power or voltage command
        vmeas, ///< Filtered regulated voltage
        pmeas, ///< Filtered branch active power
        qmeas, ///< Filtered branch reactive power
        frz,   ///< Control freeze indication
        GRIDKIT_REPCE_KEYS(pext),
        GRIDKIT_REPCE_KEYS(qext),
      };

      enum class RepceInitialValues : size_t
      {
        ir,      ///< Branch-current real component
        ii,      ///< Branch-current imaginary component
        p,       ///< Branch active power
        q,       ///< Branch reactive power
        freq,    ///< Absolute frequency
        freqref, ///< Absolute frequency reference
        vaux,    ///< Auxiliary voltage
        paux,    ///< Auxiliary active power
        vref,    ///< Voltage reference
        qref,    ///< Reactive-power reference
        pfref,   ///< Signed power-factor reference
        pref,    ///< Plant active-power reference
        qinv,    ///< Total inverter reactive power
        online,  ///< Unit status, 1 online and 0 offline
        pext,    ///< Unit active-power command
        qext,    ///< Unit reactive-power or voltage command
        vtavg,   ///< Mean online terminal voltage
        GRIDKIT_REPCE_KEYS(online),
        GRIDKIT_REPCE_KEYS(pext),
        GRIDKIT_REPCE_KEYS(qext),
        GRIDKIT_REPCE_KEYS(shunt),
      };
      auto adl_magic_enum_define_range(RepceInitialValues) -> magic_enum::customize::adl_info<0, static_cast<int>(RepceInitialValues::shunt50)>;

#undef GRIDKIT_REPCE_KEYS

      inline constexpr size_t REPCE_MAX_UNITS = 50;

      template <typename Key>
      constexpr Key numbered(Key first, size_t index)
      {
        return static_cast<Key>(static_cast<size_t>(first) + index);
      }

      template <typename real_type, typename index_type>
      using RepceData = ComponentData<real_type, index_type, RepceParameters, RepceBuses, RepceSignalInputs, RepceSignalOutputs, RepceMonitorableVariables, RepceInitialValues>;

      template <typename DataT>
      size_t unitCount(const DataT& data)
      {
        size_t count = 0;
        while (count < REPCE_MAX_UNITS && data.parameters.contains(numbered(RepceParameters::mva1, count)))
          ++count;
        return count;
      }

      template <typename DataT>
      size_t shuntCount(const DataT& data)
      {
        const auto n = Model::ParameterReader(data, "Repce").readReal(RepceParameters::nshunt).value_or(0);
        if (n < 0 || n > REPCE_MAX_UNITS || n != std::floor(n))
          throw std::invalid_argument("Repce: nshunt must be an integer in [0,50]");
        return static_cast<size_t>(n);
      }

      /// Single-unit plants use unnumbered signals. Only configured ports require state.
      template <typename DataT>
      bool requiredValue(const DataT& data, RepceInitialValues key)
      {
        using Value = RepceInitialValues;
        if (key < Value::qinv)
          return true;
        if (key == Value::vtavg)
          return Model::ParameterReader(data, "Repce").readBool(RepceParameters::QVCntrlMode).value_or(false);
        if (key == Value::qinv)
          return shuntCount(data) > 0;
        if (key >= Value::shunt1)
          return key < numbered(Value::shunt1, shuntCount(data));
        const auto n = unitCount(data);
        if (key < Value::online1)
          return n == 1;
        const auto first = key >= Value::qext1 ? Value::qext1 : key >= Value::pext1 ? Value::pext1
                                                                                    : Value::online1;
        return n > 1 && key < numbered(first, n);
      }

      using RepceManifest = ComponentManifest<RepceParameters,
                                              RepceBuses,
                                              RepceSignalInputs,
                                              RepceSignalOutputs,
                                              RepceMonitorableVariables,
                                              RepceInitialValues>;

      consteval RepceManifest repceManifest()
      {
        RepceManifest manifest{
            .class_name     = "Repce",
            .description    = "REPCE regulates plant active and reactive power at the measurement branch and distributes commands to aggregated inverter units.",
            .parameters     = {{
                {RepceParameters::mva, "MVA", "S^\\mathrm{base}", "Plant power base"},
                {RepceParameters::RefFlag, "integer", "s_\\mathrm{ref}", "Reactive control mode"},
                {RepceParameters::VcompFlag, "boolean", "s_\\mathrm{comp}", "Voltage compensation"},
                {RepceParameters::QVCntrlMode, "boolean", "s_\\mathrm{v}", "Unit command selector"},
                {RepceParameters::PFlimFlag, "boolean", "s_\\mathrm{pf}", "Derive Q limits from initial power factor bounds"},
                {RepceParameters::Qffwrd_flag, "boolean", "s_\\mathrm{qff}", "Reactive feedforward"},
                {RepceParameters::Pefd_flag, "boolean", "s_\\mathrm{pfb}", "Active-power feedback"},
                {RepceParameters::Ffwrd_flag, "boolean", "s_\\mathrm{pff}", "Active feedforward"},
                {RepceParameters::Pfdbk_Flag, "boolean", "s_\\mathrm{set}", "Power-factor calculation"},
                {RepceParameters::Freqflag, "boolean", "s_\\mathrm{freq}", "Primary and secondary frequency response"},
                {RepceParameters::SFRflag, "boolean", "s_\\mathrm{sfr}", "Primary and secondary frequency response"},
                {RepceParameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage, Q, and P measurement time constants"},
                {RepceParameters::Tq, "s", "T_\\mathrm{q}", "Voltage, Q, and P measurement time constants"},
                {RepceParameters::Tp, "s", "T_\\mathrm{p}", "Voltage, Q, and P measurement time constants"},
                {RepceParameters::Rc, "p.u.", "R_c", "Line-drop resistance and reactance"},
                {RepceParameters::Xc, "p.u.", "X_c", "Line-drop resistance and reactance"},
                {RepceParameters::Kc, "p.u.", "K_c", "Reactive droop gain and filter time constant"},
                {RepceParameters::Tc, "s", "T_c", "Reactive droop gain and filter time constant"},
                {RepceParameters::Vfrz, "p.u.", "V_\\mathrm{frz}", "Control freeze thresholds"},
                {RepceParameters::Vfrzhigh, "p.u.", "V_\\mathrm{frz}^\\mathrm{high}", "Control freeze thresholds"},
                {RepceParameters::Tfrz, "s", "T_\\mathrm{frz}", "Post-fault freeze duration"},
                {RepceParameters::Vrefmin, "p.u.", "V_\\mathrm{ref}^{\\min}", "Voltage reference limits"},
                {RepceParameters::Vrefmax, "p.u.", "V_\\mathrm{ref}^{\\max}", "Voltage reference limits"},
                {RepceParameters::Qrefmin, "p.u.", "Q_\\mathrm{ref}^{\\min}", "Reactive-power reference limits"},
                {RepceParameters::Qrefmax, "p.u.", "Q_\\mathrm{ref}^{\\max}", "Reactive-power reference limits"},
                {RepceParameters::dqrefmin, "p.u./s", "R_{Q,\\mathrm{ref}}^{\\min},R_{Q,\\mathrm{ref}}^{\\max}", "Q reference rate limits"},
                {RepceParameters::dqrefmax, "p.u./s", "R_{Q,\\mathrm{ref}}^{\\min},R_{Q,\\mathrm{ref}}^{\\max}", "Q reference rate limits"},
                {RepceParameters::pfmin, "-", "F^{\\min}", "Signed power-factor bounds"},
                {RepceParameters::pfmax, "-", "F^{\\max}", "Signed power-factor bounds"},
                {RepceParameters::Qminpom, "p.u.", "Q_\\mathrm{pom}^{\\min}", "Reactive-power setpoint limits"},
                {RepceParameters::Qmaxpom, "p.u.", "Q_\\mathrm{pom}^{\\max}", "Reactive-power setpoint limits"},
                {RepceParameters::Kdqdv, "p.u.", "K_\\mathrm{dq}", "Voltage-to-Q droop gain"},
                {RepceParameters::Dbdqv, "p.u.", "D_\\mathrm{qv}", "Symmetric voltage deadband half-width"},
                {RepceParameters::Kpqv, "p.u.", "K_\\mathrm{pqv}", "Outer voltage PI gains"},
                {RepceParameters::Kiqv, "p.u./s", "K_\\mathrm{iqv}", "Outer voltage PI gains"},
                {RepceParameters::Eqvmin, "p.u.", "e_\\mathrm{qv}^{\\min}", "Outer voltage error limits"},
                {RepceParameters::Eqvmax, "p.u.", "e_\\mathrm{qv}^{\\max}", "Outer voltage error limits"},
                {RepceParameters::Tqv, "s", "T_\\mathrm{qv}", "Outer voltage PI output lag"},
                {RepceParameters::dbd1q, "p.u.", "D_{Q,1},D_{Q,2}", "Q error deadband"},
                {RepceParameters::dbd2q, "p.u.", "D_{Q,1},D_{Q,2}", "Q error deadband"},
                {RepceParameters::dbd1v, "p.u.", "D_{V,1},D_{V,2}", "Voltage error deadband"},
                {RepceParameters::dbd2v, "p.u.", "D_{V,1},D_{V,2}", "Voltage error deadband"},
                {RepceParameters::Qemin, "p.u.", "e_Q^{\\min}", "Q error limits"},
                {RepceParameters::Qemax, "p.u.", "e_Q^{\\max}", "Q error limits"},
                {RepceParameters::Vemin, "p.u.", "e_V^{\\min}", "Voltage error limits"},
                {RepceParameters::Vemax, "p.u.", "e_V^{\\max}", "Voltage error limits"},
                {RepceParameters::Kpq, "p.u.", "K_\\mathrm{pq}", "Main PI gains for Q error"},
                {RepceParameters::Kiq, "p.u./s", "K_\\mathrm{iq}", "Main PI gains for Q error"},
                {RepceParameters::Kpv, "p.u.", "K_\\mathrm{pv}", "Main PI gains for voltage error"},
                {RepceParameters::Kiv, "p.u./s", "K_\\mathrm{iv}", "Main PI gains for voltage error"},
                {RepceParameters::Qimin, "p.u.", "Q_\\mathrm{i}^{\\min}", "Reactive PI limits"},
                {RepceParameters::Qimax, "p.u.", "Q_\\mathrm{i}^{\\max}", "Reactive PI limits"},
                {RepceParameters::Qmin, "p.u.", "Q^{\\min}", "Reactive command limits"},
                {RepceParameters::Qmax, "p.u.", "Q^{\\max}", "Reactive command limits"},
                {RepceParameters::Vmin, "p.u.", "V^{\\min}", "Voltage command limits"},
                {RepceParameters::Vmax, "p.u.", "V^{\\max}", "Voltage command limits"},
                {RepceParameters::Qrmin, "p.u./s", "R_Q^{\\min}", "Reactive command rate limits"},
                {RepceParameters::Qrmax, "p.u./s", "R_Q^{\\max}", "Reactive command rate limits"},
                {RepceParameters::Vrmin, "p.u./s", "R_V^{\\min}", "Voltage command rate limits"},
                {RepceParameters::Vrmax, "p.u./s", "R_V^{\\max}", "Voltage command rate limits"},
                {RepceParameters::Tfv, "s", "T_\\mathrm{fv}", "Reactive command lag"},
                {RepceParameters::Tfrq, "s", "T_\\mathrm{frq}", "Frequency measurement time constant"},
                {RepceParameters::frmin, "p.u.", "f^{\\min}", "Measured frequency limits"},
                {RepceParameters::frmax, "p.u.", "f^{\\max}", "Measured frequency limits"},
                {RepceParameters::fdbd1, "p.u.", "D_1^f", "Primary and secondary deadbands"},
                {RepceParameters::fdbd2, "p.u.", "D_2^f", "Primary and secondary deadbands"},
                {RepceParameters::fdbd3, "p.u.", "D_3^f", "Primary and secondary deadbands"},
                {RepceParameters::fdbd4, "p.u.", "D_4^f", "Primary and secondary deadbands"},
                {RepceParameters::dfmin, "p.u.", "\\Delta f_1^{\\min}", "Primary frequency error limits"},
                {RepceParameters::dfmax, "p.u.", "\\Delta f_1^{\\max}", "Primary frequency error limits"},
                {RepceParameters::dfmin1, "p.u.", "\\Delta f_2^{\\min}", "Secondary frequency error limits"},
                {RepceParameters::dfmax1, "p.u.", "\\Delta f_2^{\\max}", "Secondary frequency error limits"},
                {RepceParameters::Ddn, "p.u./p.u.", "D_{\\mathrm{dn},1},D_{\\mathrm{up},1}", "Primary over- and underfrequency gains"},
                {RepceParameters::Dup, "p.u./p.u.", "D_{\\mathrm{dn},1},D_{\\mathrm{up},1}", "Primary over- and underfrequency gains"},
                {RepceParameters::Ddn1, "p.u./p.u.", "D_{\\mathrm{dn},2},D_{\\mathrm{up},2}", "Secondary over- and underfrequency gains"},
                {RepceParameters::Dup1, "p.u./p.u.", "D_{\\mathrm{dn},2},D_{\\mathrm{up},2}", "Secondary over- and underfrequency gains"},
                {RepceParameters::Tpfr, "s", "T_1^f", "Primary and secondary response lags"},
                {RepceParameters::Tsfr, "s", "T_2^f", "Primary and secondary response lags"},
                {RepceParameters::dprmin, "p.u./s", "R_{P,\\mathrm{ref}}^{\\min},R_{P,\\mathrm{ref}}^{\\max}", "Plant reference rate limits"},
                {RepceParameters::dprmax, "p.u./s", "R_{P,\\mathrm{ref}}^{\\min},R_{P,\\mathrm{ref}}^{\\max}", "Plant reference rate limits"},
                {RepceParameters::Prefmin, "p.u.", "P_\\mathrm{ref}^{\\min}", "Total active-power setpoint limits"},
                {RepceParameters::Prefmax, "p.u.", "P_\\mathrm{ref}^{\\max}", "Total active-power setpoint limits"},
                {RepceParameters::femin, "p.u.", "e_P^{\\min}", "Active-power error limits"},
                {RepceParameters::femax, "p.u.", "e_P^{\\max}", "Active-power error limits"},
                {RepceParameters::Kpg, "p.u.", "K_\\mathrm{pg}", "Active-power PI gains"},
                {RepceParameters::Kig, "p.u./s", "K_\\mathrm{ig}", "Active-power PI gains"},
                {RepceParameters::Pimin, "p.u.", "P_\\mathrm{i}^{\\min}", "Active PI limits"},
                {RepceParameters::Pimax, "p.u.", "P_\\mathrm{i}^{\\max}", "Active PI limits"},
                {RepceParameters::Pmin, "p.u.", "P^{\\min}", "Active command limits"},
                {RepceParameters::Pmax, "p.u.", "P^{\\max}", "Active command limits"},
                {RepceParameters::Prmin, "p.u./s", "R_P^{\\min}", "Active command rate limits"},
                {RepceParameters::Prmax, "p.u./s", "R_P^{\\max}", "Active command rate limits"},
                {RepceParameters::Tlag, "s", "T_\\mathrm{lag}", "Active command lag"},
                {RepceParameters::Rloss, "p.u.", "R_\\mathrm{loss}", "Loss coefficients"},
                {RepceParameters::Xloss, "p.u.", "X_\\mathrm{loss}", "Loss coefficients"},
                {RepceParameters::nshunt, "integer", "n_\\mathrm{sh}", "Number of switched shunts"},
                {RepceParameters::Qdn1, "Mvar", "Q_{\\mathrm{dn},1},Q_{\\mathrm{dn},2}", "Inductive thresholds"},
                {RepceParameters::Qdn2, "Mvar", "Q_{\\mathrm{dn},1},Q_{\\mathrm{dn},2}", "Inductive thresholds"},
                {RepceParameters::Qup1, "Mvar", "Q_{\\mathrm{up},1},Q_{\\mathrm{up},2}", "Capacitive thresholds"},
                {RepceParameters::Qup2, "Mvar", "Q_{\\mathrm{up},1},Q_{\\mathrm{up},2}", "Capacitive thresholds"},
                {RepceParameters::Tdelay1, "s", "T_{\\mathrm{delay},1},T_{\\mathrm{delay},2}", "Stage delays"},
                {RepceParameters::Tdelay2, "s", "T_{\\mathrm{delay},1},T_{\\mathrm{delay},2}", "Stage delays"},
                {RepceParameters::Tmssbrk, "s", "T_\\mathrm{brk}", "Breaker delay"},
                {RepceParameters::Tout, "s", "T_\\mathrm{out}", "Capacitor discharge time"},
            }},
            .buses          = {{
                {RepceBuses::bus, "Regulated bus voltage"},
            }},
            .inputs         = {{
                {RepceSignalInputs::ir, "Branch-current real component"},
                {RepceSignalInputs::ii, "Branch-current imaginary component"},
                {RepceSignalInputs::p, "Branch active power"},
                {RepceSignalInputs::q, "Branch reactive power"},
                {RepceSignalInputs::freq, "Absolute frequency"},
                {RepceSignalInputs::freqref, "Absolute frequency reference"},
                {RepceSignalInputs::vaux, "Auxiliary voltage"},
                {RepceSignalInputs::paux, "Auxiliary active power"},
                {RepceSignalInputs::vref, "Voltage reference"},
                {RepceSignalInputs::qref, "Reactive-power reference"},
                {RepceSignalInputs::pfref, "Signed power-factor reference"},
                {RepceSignalInputs::pref, "Plant active-power reference"},
                {RepceSignalInputs::qinv, "Total inverter reactive power"},
                {RepceSignalInputs::online, "Unit status, 1 online and 0 offline"},
            }},
            .outputs        = {{
                {RepceSignalOutputs::pext, "Unit active-power command"},
                {RepceSignalOutputs::qext, "Unit reactive-power or voltage command"},
            }},
            .monitors       = {{
                {RepceMonitorableVariables::pext, "p.u.", "Unit active-power command"},
                {RepceMonitorableVariables::qext, "p.u.", "Unit reactive-power or voltage command"},
                {RepceMonitorableVariables::vmeas, "p.u.", "Filtered regulated voltage"},
                {RepceMonitorableVariables::pmeas, "p.u.", "Filtered branch active power"},
                {RepceMonitorableVariables::qmeas, "p.u.", "Filtered branch reactive power"},
                {RepceMonitorableVariables::frz, "-", "Control freeze indication"},
            }},
            .initial_values = {{
                {RepceInitialValues::ir, "p.u.", "Branch-current real component"},
                {RepceInitialValues::ii, "p.u.", "Branch-current imaginary component"},
                {RepceInitialValues::p, "p.u.", "Branch active power"},
                {RepceInitialValues::q, "p.u.", "Branch reactive power"},
                {RepceInitialValues::freq, "p.u.", "Absolute frequency"},
                {RepceInitialValues::freqref, "p.u.", "Absolute frequency reference"},
                {RepceInitialValues::vaux, "p.u.", "Auxiliary voltage"},
                {RepceInitialValues::paux, "p.u.", "Auxiliary active power"},
                {RepceInitialValues::vref, "p.u.", "Voltage reference"},
                {RepceInitialValues::qref, "p.u.", "Reactive-power reference"},
                {RepceInitialValues::pfref, "-", "Signed power-factor reference"},
                {RepceInitialValues::pref, "p.u.", "Plant active-power reference"},
                {RepceInitialValues::qinv, "p.u.", "Total inverter reactive power"},
                {RepceInitialValues::online, "binary", "Unit status, 1 online and 0 offline"},
                {RepceInitialValues::pext, "p.u.", "Unit active-power command"},
                {RepceInitialValues::qext, "p.u.", "Unit reactive-power or voltage command"},
                {RepceInitialValues::vtavg, "p.u.", "Mean online terminal voltage"},
            }},
        };
        const auto series = [](auto& entries, auto first, auto... description)
        {
          for (size_t i = 0; i < REPCE_MAX_UNITS; ++i)
          {
            const auto key                    = numbered(first, i);
            entries[static_cast<size_t>(key)] = {key, description...};
          }
        };
        series(manifest.parameters, RepceParameters::mva1, "MVA", "S_i", "Unit rating");
        series(manifest.parameters, RepceParameters::Kz1, "-", "K_{z,i}", "Active participation");
        series(manifest.parameters, RepceParameters::Kw1, "-", "K_{w,i}", "Reactive participation");
        series(manifest.parameters, RepceParameters::Tz1, "s", "T_{z,i}", "Active command lag");
        series(manifest.parameters, RepceParameters::Tw1, "s", "T_{w,i}", "Reactive command lag");
        series(manifest.parameters, RepceParameters::reactor1, "boolean", "s_{r,i}", "Inductive shunt");
        series(manifest.inputs, RepceSignalInputs::online1, "Unit in service");
        series(manifest.outputs, RepceSignalOutputs::pext1, "Unit active command");
        series(manifest.outputs, RepceSignalOutputs::qext1, "Unit reactive or voltage command");
        series(manifest.outputs, RepceSignalOutputs::shunt1, "Shunt status command");
        series(manifest.monitors, RepceMonitorableVariables::pext1, "p.u.", "Unit active command");
        series(manifest.monitors, RepceMonitorableVariables::qext1, "p.u.", "Unit reactive or voltage command");
        series(manifest.initial_values, RepceInitialValues::online1, "binary", "Unit in service");
        series(manifest.initial_values, RepceInitialValues::pext1, "p.u.", "Unit active command");
        series(manifest.initial_values, RepceInitialValues::qext1, "p.u.", "Unit reactive or voltage command");
        series(manifest.initial_values, RepceInitialValues::shunt1, "binary", "Shunt status command");
        return manifest;
      }

      inline constexpr RepceManifest REPCE_MANIFEST = repceManifest();
      static_assert(REPCE_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
