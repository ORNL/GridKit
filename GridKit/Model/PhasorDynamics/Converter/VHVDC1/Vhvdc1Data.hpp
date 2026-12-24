/**
 * @file Vhvdc1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the VHVDC1 VSC DC line model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the VHVDC1 VSC DC line model.
      enum class Vhvdc1Parameters : size_t
      {
        MWRate,   ///< \f$S^\mathrm{base}\f$ Power rating of the line
        Rdc,      ///< \f$R_\mathrm{dc}\f$ Resistance of the DC line
        L,        ///< \f$L\f$ Inductance of the DC line
        C,        ///< \f$C\f$ Capacitance of the DC line
        Kii,      ///< \f$K_\mathrm{ii}\f$ DC voltage control integral gain
        Kpi,      ///< \f$K_\mathrm{pi}\f$ DC voltage control proportional gain
        Idmax,    ///< \f$I_d^{\max}\f$ Maximum DC current
        Idmin,    ///< \f$I_d^{\min}\f$ Minimum DC current
        Kiu,      ///< \f$K_\mathrm{iu}\f$ DC current control integral gain
        Kpu,      ///< \f$K_\mathrm{pu}\f$ DC current control proportional gain
        Udmax,    ///< \f$U_d^{\max}\f$ Maximum DC voltage of the inverter
        Udmin,    ///< \f$U_d^{\min}\f$ Minimum DC voltage of the inverter
        dPmax,    ///< \f$R_P^{\max}\f$ Maximum ramp rate of the power reference
        dPmin,    ///< \f$R_P^{\min}\f$ Minimum ramp rate of the power reference
        Pmin,     ///< \f$P^{\min}\f$ Minimum power reference
        PmaxPU,   ///< \f$P^{\max}\f$ Maximum power reference
        P1,       ///< \f$P_{c1}\f$ Power 1 of the power limit curve
        P2,       ///< \f$P_{c2}\f$ Power 2 of the power limit curve
        P3,       ///< \f$P_{c3}\f$ Power 3 of the power limit curve
        P4,       ///< \f$P_{c4}\f$ Power 4 of the power limit curve
        V1,       ///< \f$V_{c1}\f$ Voltage 1 of the power limit curve
        V2,       ///< \f$V_{c2}\f$ Voltage 2 of the power limit curve
        V3,       ///< \f$V_{c3}\f$ Voltage 3 of the power limit curve
        V4,       ///< \f$V_{c4}\f$ Voltage 4 of the power limit curve
        V5,       ///< \f$V_{c5}\f$ Voltage 5 of the power limit curve
        V6,       ///< \f$V_{c6}\f$ Voltage 6 of the power limit curve
        Tq,       ///< \f$T_q\f$ Reactive power filter time constant
        Tr,       ///< \f$T_r\f$ Voltage filter time constant
        Tp,       ///< \f$T_p\f$ Active power filter time constant
        Kc,       ///< \f$K_c\f$ Reactive droop gain
        dbd1,     ///< \f$D_1\f$ Voltage deadband
        Kpv,      ///< \f$K_\mathrm{pv}\f$ Voltage control proportional gain
        Kiv,      ///< \f$K_\mathrm{iv}\f$ Voltage control integral gain
        RefFlag,  ///< \f$n_\mathrm{ref}\f$ Reactive control mode
        dbd2,     ///< \f$D_2\f$ Reactive power deadband
        Kpq,      ///< \f$K_\mathrm{pq}\f$ Reactive power control proportional gain
        Kiq,      ///< \f$K_\mathrm{iq}\f$ Reactive power control integral gain
        dQmax,    ///< \f$R_Q^{\max}\f$ Maximum ramp rate of the reactive control
        dQmin,    ///< \f$R_Q^{\min}\f$ Minimum ramp rate of the reactive control
        Imax,     ///< \f$I^{\max}\f$ Maximum converter current
        Ipmax1,   ///< \f$I_{p1}^{\max}\f$ Active current 1 of the upper capability curve
        Ipmax2,   ///< \f$I_{p2}^{\max}\f$ Active current 2 of the upper capability curve
        Ipmax3,   ///< \f$I_{p3}^{\max}\f$ Active current 3 of the upper capability curve
        Iqmax2,   ///< \f$I_{q2}^{\max}\f$ Reactive current 2 of the upper capability curve
        Iqmax3,   ///< \f$I_{q3}^{\max}\f$ Reactive current 3 of the upper capability curve
        Ipmin1,   ///< \f$I_{p1}^{\min}\f$ Active current 1 of the lower capability curve
        Ipmin2,   ///< \f$I_{p2}^{\min}\f$ Active current 2 of the lower capability curve
        Ipmin3,   ///< \f$I_{p3}^{\min}\f$ Active current 3 of the lower capability curve
        Iqmin2,   ///< \f$I_{q2}^{\min}\f$ Reactive current 2 of the lower capability curve
        Iqmin3,   ///< \f$I_{q3}^{\min}\f$ Reactive current 3 of the lower capability curve
        Vblkf,    ///< \f$V_\mathrm{blkf}\f$ Blocking voltage of the From converter
        Vblkt,    ///< \f$V_\mathrm{blkt}\f$ Blocking voltage of the To converter
        Vunblk,   ///< \f$V_\mathrm{unblk}\f$ Voltage above which a converter restarts
        plldelay, ///< \f$T_\mathrm{pll}\f$ Restart delay
        Xe,       ///< \f$X_e\f$ Reactance of the reactive current source
        Vmaxf,    ///< \f$V^{\max}_\mathrm{f}\f$ High-voltage limit of the From terminal
        Vmaxt,    ///< \f$V^{\max}_\mathrm{t}\f$ High-voltage limit of the To terminal
      };

      /// Buses for the VHVDC1 VSC DC line model.
      enum class Vhvdc1Buses : size_t
      {
        bus1, ///< Required bus-1 terminal ID
        bus2, ///< Required bus-2 terminal ID
      };

      /// Signal inputs for the VHVDC1 VSC DC line model.
      enum class Vhvdc1SignalInputs : size_t
      {
        pref,   ///< Optional active power reference of the inverter signal ID
        udcref, ///< Optional DC voltage reference of the rectifier signal ID
        vqref1, ///< Optional reactive control reference of bus 1 signal ID
        vqref2, ///< Optional reactive control reference of bus 2 signal ID
      };

      /// Signal outputs for the VHVDC1 VSC DC line model.
      enum class Vhvdc1SignalOutputs : size_t
      {
      };

      /// Variables available through the monitor interface.
      enum class Vhvdc1MonitorableVariables : size_t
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

      /// Initial values for the VHVDC1 VSC DC line model.
      enum class Vhvdc1InitialValues : size_t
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
       * @brief Model data for VHVDC1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Vhvdc1
       */
      template <typename real_type, typename index_type>
      using Vhvdc1Data =
          ComponentData<real_type,
                        index_type,
                        Vhvdc1Parameters,
                        Vhvdc1Buses,
                        Vhvdc1SignalInputs,
                        Vhvdc1SignalOutputs,
                        Vhvdc1MonitorableVariables,
                        Vhvdc1InitialValues>;

      /// Type of the manifest of the VHVDC1 data
      using Vhvdc1Manifest = ComponentManifest<Vhvdc1Parameters,
                                               Vhvdc1Buses,
                                               Vhvdc1SignalInputs,
                                               Vhvdc1SignalOutputs,
                                               Vhvdc1MonitorableVariables,
                                               Vhvdc1InitialValues>;

      /// Units, symbols and descriptions of the VHVDC1 data
      inline constexpr Vhvdc1Manifest VHVDC1_MANIFEST{
          .class_name     = "Vhvdc1",
          .description    = "Voltage-source-converter DC line model",
          .parameters     = {{
              {Vhvdc1Parameters::MWRate, "MW", "S^\\mathrm{base}", "Power rating of the line"},
              {Vhvdc1Parameters::Rdc, "Ohm", "R_\\mathrm{dc}", "Resistance of the DC line"},
              {Vhvdc1Parameters::L, "mH", "L", "Inductance of the DC line"},
              {Vhvdc1Parameters::C, "uF", "C", "Capacitance of the DC line"},
              {Vhvdc1Parameters::Kii, "kA/(kV s)", "K_\\mathrm{ii}", "DC voltage control integral gain"},
              {Vhvdc1Parameters::Kpi, "kA/kV", "K_\\mathrm{pi}", "DC voltage control proportional gain"},
              {Vhvdc1Parameters::Idmax, "kA", "I_d^{\\max}", "Maximum DC current"},
              {Vhvdc1Parameters::Idmin, "kA", "I_d^{\\min}", "Minimum DC current"},
              {Vhvdc1Parameters::Kiu, "kV/(kA s)", "K_\\mathrm{iu}", "DC current control integral gain"},
              {Vhvdc1Parameters::Kpu, "kV/kA", "K_\\mathrm{pu}", "DC current control proportional gain"},
              {Vhvdc1Parameters::Udmax, "kV", "U_d^{\\max}", "Maximum DC voltage of the inverter"},
              {Vhvdc1Parameters::Udmin, "kV", "U_d^{\\min}", "Minimum DC voltage of the inverter"},
              {Vhvdc1Parameters::dPmax, "MW/s", "R_P^{\\max}", "Maximum ramp rate of the power reference"},
              {Vhvdc1Parameters::dPmin, "MW/s", "R_P^{\\min}", "Minimum ramp rate of the power reference"},
              {Vhvdc1Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum power reference"},
              {Vhvdc1Parameters::PmaxPU, "p.u.", "P^{\\max}", "Maximum power reference"},
              {Vhvdc1Parameters::P1, "p.u.", "P_{c1}", "Power 1 of the power limit curve"},
              {Vhvdc1Parameters::P2, "p.u.", "P_{c2}", "Power 2 of the power limit curve"},
              {Vhvdc1Parameters::P3, "p.u.", "P_{c3}", "Power 3 of the power limit curve"},
              {Vhvdc1Parameters::P4, "p.u.", "P_{c4}", "Power 4 of the power limit curve"},
              {Vhvdc1Parameters::V1, "p.u.", "V_{c1}", "Voltage 1 of the power limit curve"},
              {Vhvdc1Parameters::V2, "p.u.", "V_{c2}", "Voltage 2 of the power limit curve"},
              {Vhvdc1Parameters::V3, "p.u.", "V_{c3}", "Voltage 3 of the power limit curve"},
              {Vhvdc1Parameters::V4, "p.u.", "V_{c4}", "Voltage 4 of the power limit curve"},
              {Vhvdc1Parameters::V5, "p.u.", "V_{c5}", "Voltage 5 of the power limit curve"},
              {Vhvdc1Parameters::V6, "p.u.", "V_{c6}", "Voltage 6 of the power limit curve"},
              {Vhvdc1Parameters::Tq, "s", "T_q", "Reactive power filter time constant"},
              {Vhvdc1Parameters::Tr, "s", "T_r", "Voltage filter time constant"},
              {Vhvdc1Parameters::Tp, "s", "T_p", "Active power filter time constant"},
              {Vhvdc1Parameters::Kc, "p.u./Mvar", "K_c", "Reactive droop gain"},
              {Vhvdc1Parameters::dbd1, "p.u.", "D_1", "Voltage deadband"},
              {Vhvdc1Parameters::Kpv, "Mvar/p.u.", "K_\\mathrm{pv}", "Voltage control proportional gain"},
              {Vhvdc1Parameters::Kiv, "Mvar/(p.u. s)", "K_\\mathrm{iv}", "Voltage control integral gain"},
              {Vhvdc1Parameters::RefFlag, "integer", "n_\\mathrm{ref}", "Reactive control mode"},
              {Vhvdc1Parameters::dbd2, "Mvar", "D_2", "Reactive power deadband"},
              {Vhvdc1Parameters::Kpq, "p.u.", "K_\\mathrm{pq}", "Reactive power control proportional gain"},
              {Vhvdc1Parameters::Kiq, "p.u./s", "K_\\mathrm{iq}", "Reactive power control integral gain"},
              {Vhvdc1Parameters::dQmax, "Mvar/s", "R_Q^{\\max}", "Maximum ramp rate of the reactive control"},
              {Vhvdc1Parameters::dQmin, "Mvar/s", "R_Q^{\\min}", "Minimum ramp rate of the reactive control"},
              {Vhvdc1Parameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current"},
              {Vhvdc1Parameters::Ipmax1, "p.u.", "I_{p1}^{\\max}", "Active current 1 of the upper capability curve"},
              {Vhvdc1Parameters::Ipmax2, "p.u.", "I_{p2}^{\\max}", "Active current 2 of the upper capability curve"},
              {Vhvdc1Parameters::Ipmax3, "p.u.", "I_{p3}^{\\max}", "Active current 3 of the upper capability curve"},
              {Vhvdc1Parameters::Iqmax2, "p.u.", "I_{q2}^{\\max}", "Reactive current 2 of the upper capability curve"},
              {Vhvdc1Parameters::Iqmax3, "p.u.", "I_{q3}^{\\max}", "Reactive current 3 of the upper capability curve"},
              {Vhvdc1Parameters::Ipmin1, "p.u.", "I_{p1}^{\\min}", "Active current 1 of the lower capability curve"},
              {Vhvdc1Parameters::Ipmin2, "p.u.", "I_{p2}^{\\min}", "Active current 2 of the lower capability curve"},
              {Vhvdc1Parameters::Ipmin3, "p.u.", "I_{p3}^{\\min}", "Active current 3 of the lower capability curve"},
              {Vhvdc1Parameters::Iqmin2, "p.u.", "I_{q2}^{\\min}", "Reactive current 2 of the lower capability curve"},
              {Vhvdc1Parameters::Iqmin3, "p.u.", "I_{q3}^{\\min}", "Reactive current 3 of the lower capability curve"},
              {Vhvdc1Parameters::Vblkf, "p.u.", "V_\\mathrm{blkf}", "Blocking voltage of the From converter"},
              {Vhvdc1Parameters::Vblkt, "p.u.", "V_\\mathrm{blkt}", "Blocking voltage of the To converter"},
              {Vhvdc1Parameters::Vunblk, "p.u.", "V_\\mathrm{unblk}", "Voltage above which a converter restarts"},
              {Vhvdc1Parameters::plldelay, "s", "T_\\mathrm{pll}", "Restart delay"},
              {Vhvdc1Parameters::Xe, "p.u.", "X_e", "Reactance of the reactive current source"},
              {Vhvdc1Parameters::Vmaxf, "p.u.", "V^{\\max}_\\mathrm{f}", "High-voltage limit of the From terminal"},
              {Vhvdc1Parameters::Vmaxt, "p.u.", "V^{\\max}_\\mathrm{t}", "High-voltage limit of the To terminal"},
          }},
          .buses          = {{
              {Vhvdc1Buses::bus1, "Required bus-1 terminal"},
              {Vhvdc1Buses::bus2, "Required bus-2 terminal"},
          }},
          .inputs         = {{
              {Vhvdc1SignalInputs::pref, "Active power reference of the inverter, system base"},
              {Vhvdc1SignalInputs::udcref, "DC voltage reference of the rectifier"},
              {Vhvdc1SignalInputs::vqref1, "Reactive control reference of bus 1"},
              {Vhvdc1SignalInputs::vqref2, "Reactive control reference of bus 2"},
          }},
          .outputs        = {},
          .monitors       = {{
              {Vhvdc1MonitorableVariables::p1, "p.u.", "Active power into bus 1, system base"},
              {Vhvdc1MonitorableVariables::q1, "p.u.", "Reactive power into bus 1, system base"},
              {Vhvdc1MonitorableVariables::p2, "p.u.", "Active power into bus 2, system base"},
              {Vhvdc1MonitorableVariables::q2, "p.u.", "Reactive power into bus 2, system base"},
              {Vhvdc1MonitorableVariables::udcrect, "kV", "DC voltage of the rectifier"},
              {Vhvdc1MonitorableVariables::udcinv, "kV", "DC voltage of the inverter"},
              {Vhvdc1MonitorableVariables::idcrect, "kA", "DC current of the rectifier"},
              {Vhvdc1MonitorableVariables::idcinv, "kA", "DC current of the inverter"},
          }},
          .initial_values = {{
              {Vhvdc1InitialValues::ir1, "p.u.", "Initial real current into bus 1 on system base"},
              {Vhvdc1InitialValues::ii1, "p.u.", "Initial imaginary current into bus 1 on system base"},
              {Vhvdc1InitialValues::ir2, "p.u.", "Initial real current into bus 2 on system base"},
              {Vhvdc1InitialValues::ii2, "p.u.", "Initial imaginary current into bus 2 on system base"},
              {Vhvdc1InitialValues::in_service, "boolean", "Initial service status"},
              {Vhvdc1InitialValues::udc, "kV", "Initial DC voltage of the rectifier"},
              {Vhvdc1InitialValues::idc, "kA", "Initial current of the DC line"},
              {Vhvdc1InitialValues::pref, "p.u.", "Active power reference of the inverter"},
              {Vhvdc1InitialValues::udcref, "kV", "DC voltage reference of the rectifier"},
              {Vhvdc1InitialValues::vqref1, "p.u.", "Reactive control reference of bus 1"},
              {Vhvdc1InitialValues::vqref2, "p.u.", "Reactive control reference of bus 2"},
          }},
      };

      static_assert(VHVDC1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
