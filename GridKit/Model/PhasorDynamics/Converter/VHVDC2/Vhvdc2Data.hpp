/**
 * @file Vhvdc2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the VHVDC2 VSC DC line model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the VHVDC2 VSC DC line model.
      enum class Vhvdc2Parameters : size_t
      {
        ACMVABase, ///< \f$S^\mathrm{base}\f$ AC power base of both converters
        DCMWRate,  ///< \f$P_\mathrm{rate}^\mathrm{dc}\f$ DC power rating of the line
        Rdc,       ///< \f$R_\mathrm{dc}\f$ Resistance of the DC line
        L,         ///< \f$L\f$ Inductance of the DC line
        C,         ///< \f$C\f$ Capacitance of the DC line
        Kii,       ///< \f$K_\mathrm{ii}\f$ DC voltage control integral gain
        Kpi,       ///< \f$K_\mathrm{pi}\f$ DC voltage control proportional gain
        Idmax,     ///< \f$I_d^{\max}\f$ Maximum DC current
        Idmin,     ///< \f$I_d^{\min}\f$ Minimum DC current
        Kiu,       ///< \f$K_\mathrm{iu}\f$ DC current control integral gain
        Kpu,       ///< \f$K_\mathrm{pu}\f$ DC current control proportional gain
        Udmax,     ///< \f$U_d^{\max}\f$ Maximum DC voltage of the inverter
        Udmin,     ///< \f$U_d^{\min}\f$ Minimum DC voltage of the inverter
        dPmax,     ///< \f$R_P^{\max}\f$ Maximum ramp rate of the power reference
        dPmin,     ///< \f$R_P^{\min}\f$ Minimum ramp rate of the power reference
        Pmin,      ///< \f$P^{\min}\f$ Minimum power reference
        VPFlag,    ///< \f$s_\mathrm{VP}\f$ Voltage-dependent power limit flag
        Pmax,      ///< \f$P^{\max}\f$ Maximum power reference
        P1,        ///< \f$P_{c1}\f$ Power 1 of the power limit curve
        P2,        ///< \f$P_{c2}\f$ Power 2 of the power limit curve
        P3,        ///< \f$P_{c3}\f$ Power 3 of the power limit curve
        P4,        ///< \f$P_{c4}\f$ Power 4 of the power limit curve
        V1,        ///< \f$V_{c1}\f$ Voltage 1 of the power limit curve
        V2,        ///< \f$V_{c2}\f$ Voltage 2 of the power limit curve
        V3,        ///< \f$V_{c3}\f$ Voltage 3 of the power limit curve
        V4,        ///< \f$V_{c4}\f$ Voltage 4 of the power limit curve
        V5,        ///< \f$V_{c5}\f$ Voltage 5 of the power limit curve
        V6,        ///< \f$V_{c6}\f$ Voltage 6 of the power limit curve
        Tq,        ///< \f$T_q\f$ Reactive power filter time constant
        Tr,        ///< \f$T_r\f$ Voltage filter time constant
        Tp,        ///< \f$T_p\f$ Active power filter time constant
        Kc,        ///< \f$K_c\f$ Reactive droop gain
        dbd1,      ///< \f$D_1\f$ Voltage deadband
        Kpv,       ///< \f$K_\mathrm{pv}\f$ Voltage control proportional gain
        Kiv,       ///< \f$K_\mathrm{iv}\f$ Voltage control integral gain
        RefFlag,   ///< \f$n_\mathrm{ref}\f$ Reactive control mode
        dbd2,      ///< \f$D_2\f$ Reactive power deadband
        Kpq,       ///< \f$K_\mathrm{pq}\f$ Reactive power control proportional gain
        Kiq,       ///< \f$K_\mathrm{iq}\f$ Reactive power control integral gain
        dQmax,     ///< \f$R_Q^{\max}\f$ Maximum ramp rate of the reactive control
        dQmin,     ///< \f$R_Q^{\min}\f$ Minimum ramp rate of the reactive control
        DFlag,     ///< \f$s_D\f$ Capability curve flag
        Imax,      ///< \f$I^{\max}\f$ Maximum converter current
        Ipmax1,    ///< \f$I_{p1}^{\max}\f$ Active current 1 of the upper capability curve
        Ipmax2,    ///< \f$I_{p2}^{\max}\f$ Active current 2 of the upper capability curve
        Ipmax3,    ///< \f$I_{p3}^{\max}\f$ Active current 3 of the upper capability curve
        Iqmax2,    ///< \f$I_{q2}^{\max}\f$ Reactive current 2 of the upper capability curve
        Iqmax3,    ///< \f$I_{q3}^{\max}\f$ Reactive current 3 of the upper capability curve
        Ipmin1,    ///< \f$I_{p1}^{\min}\f$ Active current 1 of the lower capability curve
        Ipmin2,    ///< \f$I_{p2}^{\min}\f$ Active current 2 of the lower capability curve
        Ipmin3,    ///< \f$I_{p3}^{\min}\f$ Active current 3 of the lower capability curve
        Iqmin2,    ///< \f$I_{q2}^{\min}\f$ Reactive current 2 of the lower capability curve
        Iqmin3,    ///< \f$I_{q3}^{\min}\f$ Reactive current 3 of the lower capability curve
        Pb1,       ///< \f$P_{b1}\f$ Power 1 of the blocking voltage tables
        Pb2,       ///< \f$P_{b2}\f$ Power 2 of the blocking voltage tables
        Pb3,       ///< \f$P_{b3}\f$ Power 3 of the blocking voltage tables
        Pb4,       ///< \f$P_{b4}\f$ Power 4 of the blocking voltage tables
        Vbf1,      ///< \f$V_{bf1}\f$ Blocking voltage 1 of the From converter
        Vbf2,      ///< \f$V_{bf2}\f$ Blocking voltage 2 of the From converter
        Vbf3,      ///< \f$V_{bf3}\f$ Blocking voltage 3 of the From converter
        Vbf4,      ///< \f$V_{bf4}\f$ Blocking voltage 4 of the From converter
        Vbt1,      ///< \f$V_{bt1}\f$ Blocking voltage 1 of the To converter
        Vbt2,      ///< \f$V_{bt2}\f$ Blocking voltage 2 of the To converter
        Vbt3,      ///< \f$V_{bt3}\f$ Blocking voltage 3 of the To converter
        Vbt4,      ///< \f$V_{bt4}\f$ Blocking voltage 4 of the To converter
        Vunblk,    ///< \f$V_\mathrm{unblk}\f$ Voltage above which a converter restarts
        plldelay,  ///< \f$T_\mathrm{pll}\f$ Restart delay
      };

      /// Buses for the VHVDC2 VSC DC line model.
      enum class Vhvdc2Buses : size_t
      {
        bus1, ///< Required bus-1 terminal ID
        bus2, ///< Required bus-2 terminal ID
      };

      /// Signal inputs for the VHVDC2 VSC DC line model.
      enum class Vhvdc2SignalInputs : size_t
      {
        pref,   ///< Optional active power reference of the inverter signal ID
        udcref, ///< Optional DC voltage reference of the rectifier signal ID
        vqref1, ///< Optional reactive control reference of bus 1 signal ID
        vqref2, ///< Optional reactive control reference of bus 2 signal ID
      };

      /// Signal outputs for the VHVDC2 VSC DC line model.
      enum class Vhvdc2SignalOutputs : size_t
      {
      };

      /// Variables available through the monitor interface.
      enum class Vhvdc2MonitorableVariables : size_t
      {
        p1,      ///< Active power into bus 1 (system base)
        q1,      ///< Reactive power into bus 1 (system base)
        p2,      ///< Active power into bus 2 (system base)
        q2,      ///< Reactive power into bus 2 (system base)
        udcrect, ///< DC voltage of the rectifier
        udcinv,  ///< DC voltage of the inverter
        idcrect, ///< DC current of the rectifier
        idcinv,  ///< DC current of the inverter
      };

      /// Initial values for the VHVDC2 VSC DC line model.
      enum class Vhvdc2InitialValues : size_t
      {
        ir1,        ///< Initial real current into bus 1 on system base
        ii1,        ///< Initial imaginary current into bus 1 on system base
        ir2,        ///< Initial real current into bus 2 on system base
        ii2,        ///< Initial imaginary current into bus 2 on system base
        in_service, ///< Initial service status
        udc,        ///< Initial DC voltage of the rectifier
        idc,        ///< Initial current of the DC line
        pref,       ///< Active power reference of the inverter
        udcref,     ///< DC voltage reference of the rectifier
        vqref1,     ///< Reactive control reference of bus 1
        vqref2,     ///< Reactive control reference of bus 2
      };

      /**
       * @brief Model data for VHVDC2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Vhvdc2
       */
      template <typename real_type, typename index_type>
      using Vhvdc2Data =
          ComponentData<real_type,
                        index_type,
                        Vhvdc2Parameters,
                        Vhvdc2Buses,
                        Vhvdc2SignalInputs,
                        Vhvdc2SignalOutputs,
                        Vhvdc2MonitorableVariables,
                        Vhvdc2InitialValues>;

      /// Type of the manifest of the VHVDC2 data
      using Vhvdc2Manifest = ComponentManifest<Vhvdc2Parameters,
                                               Vhvdc2Buses,
                                               Vhvdc2SignalInputs,
                                               Vhvdc2SignalOutputs,
                                               Vhvdc2MonitorableVariables,
                                               Vhvdc2InitialValues>;

      /// Units, symbols and descriptions of the VHVDC2 data
      inline constexpr Vhvdc2Manifest VHVDC2_MANIFEST{
          .class_name     = "Vhvdc2",
          .description    = "Voltage-source-converter DC line model with separate AC and DC bases",
          .parameters     = {{
              {Vhvdc2Parameters::ACMVABase, "MVA", "S^\\mathrm{base}", "AC power base of both converters"},
              {Vhvdc2Parameters::DCMWRate, "MW", "P_\\mathrm{rate}^\\mathrm{dc}", "DC power rating of the line"},
              {Vhvdc2Parameters::Rdc, "Ohm", "R_\\mathrm{dc}", "Resistance of the DC line"},
              {Vhvdc2Parameters::L, "mH", "L", "Inductance of the DC line"},
              {Vhvdc2Parameters::C, "uF", "C", "Capacitance of the DC line"},
              {Vhvdc2Parameters::Kii, "kA/(kV s)", "K_\\mathrm{ii}", "DC voltage control integral gain"},
              {Vhvdc2Parameters::Kpi, "kA/kV", "K_\\mathrm{pi}", "DC voltage control proportional gain"},
              {Vhvdc2Parameters::Idmax, "kA", "I_d^{\\max}", "Maximum DC current"},
              {Vhvdc2Parameters::Idmin, "kA", "I_d^{\\min}", "Minimum DC current"},
              {Vhvdc2Parameters::Kiu, "kV/(kA s)", "K_\\mathrm{iu}", "DC current control integral gain"},
              {Vhvdc2Parameters::Kpu, "kV/kA", "K_\\mathrm{pu}", "DC current control proportional gain"},
              {Vhvdc2Parameters::Udmax, "kV", "U_d^{\\max}", "Maximum DC voltage of the inverter"},
              {Vhvdc2Parameters::Udmin, "kV", "U_d^{\\min}", "Minimum DC voltage of the inverter"},
              {Vhvdc2Parameters::dPmax, "p.u./s", "R_P^{\\max}", "Maximum ramp rate of the power reference"},
              {Vhvdc2Parameters::dPmin, "p.u./s", "R_P^{\\min}", "Minimum ramp rate of the power reference"},
              {Vhvdc2Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum power reference"},
              {Vhvdc2Parameters::VPFlag, "boolean", "s_\\mathrm{VP}", "Voltage-dependent power limit flag"},
              {Vhvdc2Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum power reference"},
              {Vhvdc2Parameters::P1, "p.u.", "P_{c1}", "Power 1 of the power limit curve"},
              {Vhvdc2Parameters::P2, "p.u.", "P_{c2}", "Power 2 of the power limit curve"},
              {Vhvdc2Parameters::P3, "p.u.", "P_{c3}", "Power 3 of the power limit curve"},
              {Vhvdc2Parameters::P4, "p.u.", "P_{c4}", "Power 4 of the power limit curve"},
              {Vhvdc2Parameters::V1, "p.u.", "V_{c1}", "Voltage 1 of the power limit curve"},
              {Vhvdc2Parameters::V2, "p.u.", "V_{c2}", "Voltage 2 of the power limit curve"},
              {Vhvdc2Parameters::V3, "p.u.", "V_{c3}", "Voltage 3 of the power limit curve"},
              {Vhvdc2Parameters::V4, "p.u.", "V_{c4}", "Voltage 4 of the power limit curve"},
              {Vhvdc2Parameters::V5, "p.u.", "V_{c5}", "Voltage 5 of the power limit curve"},
              {Vhvdc2Parameters::V6, "p.u.", "V_{c6}", "Voltage 6 of the power limit curve"},
              {Vhvdc2Parameters::Tq, "s", "T_q", "Reactive power filter time constant"},
              {Vhvdc2Parameters::Tr, "s", "T_r", "Voltage filter time constant"},
              {Vhvdc2Parameters::Tp, "s", "T_p", "Active power filter time constant"},
              {Vhvdc2Parameters::Kc, "p.u.", "K_c", "Reactive droop gain"},
              {Vhvdc2Parameters::dbd1, "p.u.", "D_1", "Voltage deadband"},
              {Vhvdc2Parameters::Kpv, "p.u.", "K_\\mathrm{pv}", "Voltage control proportional gain"},
              {Vhvdc2Parameters::Kiv, "p.u./s", "K_\\mathrm{iv}", "Voltage control integral gain"},
              {Vhvdc2Parameters::RefFlag, "integer", "n_\\mathrm{ref}", "Reactive control mode"},
              {Vhvdc2Parameters::dbd2, "p.u.", "D_2", "Reactive power deadband"},
              {Vhvdc2Parameters::Kpq, "p.u.", "K_\\mathrm{pq}", "Reactive power control proportional gain"},
              {Vhvdc2Parameters::Kiq, "p.u./s", "K_\\mathrm{iq}", "Reactive power control integral gain"},
              {Vhvdc2Parameters::dQmax, "p.u./s", "R_Q^{\\max}", "Maximum ramp rate of the reactive control"},
              {Vhvdc2Parameters::dQmin, "p.u./s", "R_Q^{\\min}", "Minimum ramp rate of the reactive control"},
              {Vhvdc2Parameters::DFlag, "boolean", "s_D", "Capability curve flag"},
              {Vhvdc2Parameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current"},
              {Vhvdc2Parameters::Ipmax1, "p.u.", "I_{p1}^{\\max}", "Active current 1 of the upper capability curve"},
              {Vhvdc2Parameters::Ipmax2, "p.u.", "I_{p2}^{\\max}", "Active current 2 of the upper capability curve"},
              {Vhvdc2Parameters::Ipmax3, "p.u.", "I_{p3}^{\\max}", "Active current 3 of the upper capability curve"},
              {Vhvdc2Parameters::Iqmax2, "p.u.", "I_{q2}^{\\max}", "Reactive current 2 of the upper capability curve"},
              {Vhvdc2Parameters::Iqmax3, "p.u.", "I_{q3}^{\\max}", "Reactive current 3 of the upper capability curve"},
              {Vhvdc2Parameters::Ipmin1, "p.u.", "I_{p1}^{\\min}", "Active current 1 of the lower capability curve"},
              {Vhvdc2Parameters::Ipmin2, "p.u.", "I_{p2}^{\\min}", "Active current 2 of the lower capability curve"},
              {Vhvdc2Parameters::Ipmin3, "p.u.", "I_{p3}^{\\min}", "Active current 3 of the lower capability curve"},
              {Vhvdc2Parameters::Iqmin2, "p.u.", "I_{q2}^{\\min}", "Reactive current 2 of the lower capability curve"},
              {Vhvdc2Parameters::Iqmin3, "p.u.", "I_{q3}^{\\min}", "Reactive current 3 of the lower capability curve"},
              {Vhvdc2Parameters::Pb1, "p.u.", "P_{b1}", "Power 1 of the blocking voltage tables"},
              {Vhvdc2Parameters::Pb2, "p.u.", "P_{b2}", "Power 2 of the blocking voltage tables"},
              {Vhvdc2Parameters::Pb3, "p.u.", "P_{b3}", "Power 3 of the blocking voltage tables"},
              {Vhvdc2Parameters::Pb4, "p.u.", "P_{b4}", "Power 4 of the blocking voltage tables"},
              {Vhvdc2Parameters::Vbf1, "p.u.", "V_{bf1}", "Blocking voltage 1 of the From converter"},
              {Vhvdc2Parameters::Vbf2, "p.u.", "V_{bf2}", "Blocking voltage 2 of the From converter"},
              {Vhvdc2Parameters::Vbf3, "p.u.", "V_{bf3}", "Blocking voltage 3 of the From converter"},
              {Vhvdc2Parameters::Vbf4, "p.u.", "V_{bf4}", "Blocking voltage 4 of the From converter"},
              {Vhvdc2Parameters::Vbt1, "p.u.", "V_{bt1}", "Blocking voltage 1 of the To converter"},
              {Vhvdc2Parameters::Vbt2, "p.u.", "V_{bt2}", "Blocking voltage 2 of the To converter"},
              {Vhvdc2Parameters::Vbt3, "p.u.", "V_{bt3}", "Blocking voltage 3 of the To converter"},
              {Vhvdc2Parameters::Vbt4, "p.u.", "V_{bt4}", "Blocking voltage 4 of the To converter"},
              {Vhvdc2Parameters::Vunblk, "p.u.", "V_\\mathrm{unblk}", "Voltage above which a converter restarts"},
              {Vhvdc2Parameters::plldelay, "s", "T_\\mathrm{pll}", "Restart delay"},
          }},
          .buses          = {{
              {Vhvdc2Buses::bus1, "Required bus-1 terminal"},
              {Vhvdc2Buses::bus2, "Required bus-2 terminal"},
          }},
          .inputs         = {{
              {Vhvdc2SignalInputs::pref, "Active power reference of the inverter, system base"},
              {Vhvdc2SignalInputs::udcref, "DC voltage reference of the rectifier"},
              {Vhvdc2SignalInputs::vqref1, "Reactive control reference of bus 1"},
              {Vhvdc2SignalInputs::vqref2, "Reactive control reference of bus 2"},
          }},
          .outputs        = {},
          .monitors       = {{
              {Vhvdc2MonitorableVariables::p1, "p.u.", "Active power into bus 1, system base"},
              {Vhvdc2MonitorableVariables::q1, "p.u.", "Reactive power into bus 1, system base"},
              {Vhvdc2MonitorableVariables::p2, "p.u.", "Active power into bus 2, system base"},
              {Vhvdc2MonitorableVariables::q2, "p.u.", "Reactive power into bus 2, system base"},
              {Vhvdc2MonitorableVariables::udcrect, "kV", "DC voltage of the rectifier"},
              {Vhvdc2MonitorableVariables::udcinv, "kV", "DC voltage of the inverter"},
              {Vhvdc2MonitorableVariables::idcrect, "kA", "DC current of the rectifier"},
              {Vhvdc2MonitorableVariables::idcinv, "kA", "DC current of the inverter"},
          }},
          .initial_values = {{
              {Vhvdc2InitialValues::ir1, "p.u.", "Initial real current into bus 1 on system base"},
              {Vhvdc2InitialValues::ii1, "p.u.", "Initial imaginary current into bus 1 on system base"},
              {Vhvdc2InitialValues::ir2, "p.u.", "Initial real current into bus 2 on system base"},
              {Vhvdc2InitialValues::ii2, "p.u.", "Initial imaginary current into bus 2 on system base"},
              {Vhvdc2InitialValues::in_service, "boolean", "Initial service status"},
              {Vhvdc2InitialValues::udc, "kV", "Initial DC voltage of the rectifier"},
              {Vhvdc2InitialValues::idc, "kA", "Initial current of the DC line"},
              {Vhvdc2InitialValues::pref, "p.u.", "Active power reference of the inverter"},
              {Vhvdc2InitialValues::udcref, "kV", "DC voltage reference of the rectifier"},
              {Vhvdc2InitialValues::vqref1, "p.u.", "Reactive control reference of bus 1"},
              {Vhvdc2InitialValues::vqref2, "p.u.", "Reactive control reference of bus 2"},
          }},
      };

      static_assert(VHVDC2_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
