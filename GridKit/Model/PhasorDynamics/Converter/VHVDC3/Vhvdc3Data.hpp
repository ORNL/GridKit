/**
 * @file Vhvdc3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the VHVDC3 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the VHVDC3 converter model.
      enum class Vhvdc3Parameters : size_t
      {
        MWRate,   ///< \f$S^\mathrm{base}\f$ Power rating of the line
        GFMflag,  ///< \f$s_G\f$ Control mode of converter 1
        Vdcrated, ///< \f$U_\mathrm{rated}\f$ Rated DC voltage
        Rdc,      ///< \f$R_\mathrm{dc}\f$ Resistance of the DC line
        Ldc,      ///< \f$L_\mathrm{dc}\f$ Inductance of the DC line
        Cdc,      ///< \f$C_\mathrm{dc}\f$ Capacitance at each end of the DC line
        Effrec,   ///< \f$\eta_R\f$ Efficiency of a converter as a rectifier
        Effinv,   ///< \f$\eta_I\f$ Efficiency of a converter as an inverter
        Rchop,    ///< \f$R_\mathrm{ch}\f$ Chopper resistance
        Vchopon,  ///< \f$U_\mathrm{on}\f$ Chopper activation voltage
        Vchopoff, ///< \f$U_\mathrm{off}\f$ Chopper deactivation voltage
        Tdiss,    ///< \f$T_\mathrm{diss}\f$ Heat dissipation time constant of the chopper
        ECHmax,   ///< \f$E_\mathrm{CH}^{\max}\f$ Maximum chopper energy
        Tr,       ///< \f$T_r\f$ Voltage, frequency and active power filter time constant
        Qdrp,     ///< \f$D_Q\f$ Grid-forming reactive power droop
        K_pv,     ///< \f$K_\mathrm{pg}\f$ Grid-forming voltage control proportional gain
        K_iv,     ///< \f$K_\mathrm{ig}\f$ Grid-forming voltage control integral gain
        Idmax,    ///< \f$I_d^{\max}\f$ Maximum active current
        Idmin,    ///< \f$I_d^{\min}\f$ Minimum active current
        Iqmax,    ///< \f$I_q^{\max}\f$ Maximum grid-forming reactive current
        Iqmin,    ///< \f$I_q^{\min}\f$ Minimum grid-forming reactive current
        Tg_r,     ///< \f$T_\mathrm{gr}\f$ Grid-forming inner control time constant
        kpw,      ///< \f$K_\mathrm{p\omega}\f$ Secondary frequency control proportional gain
        kiw,      ///< \f$K_\mathrm{i\omega}\f$ Secondary frequency control integral gain
        Drp,      ///< \f$D_P\f$ Active power and frequency droop gain
        d,        ///< \f$d\f$ Damping
        M,        ///< \f$M\f$ Virtual inertia
        kplim,    ///< \f$K_\mathrm{pl}\f$ Active power limiter proportional gain
        kilim,    ///< \f$K_\mathrm{il}\f$ Active power limiter integral gain
        dbdup,    ///< \f$D_{f\mathrm{up}}\f$ Deadband below nominal frequency
        dbddn,    ///< \f$D_{f\mathrm{dn}}\f$ Deadband above nominal frequency
        Drpup,    ///< \f$D_\mathrm{up}\f$ Droop gain below nominal frequency
        Drpdn,    ///< \f$D_\mathrm{dn}\f$ Droop gain above nominal frequency
        dPmax,    ///< \f$R_P^{\max}\f$ Maximum ramp rate of the power reference
        dPmin,    ///< \f$R_P^{\min}\f$ Minimum ramp rate of the power reference
        Pmin,     ///< \f$P^{\min}\f$ Minimum active power of converter 1
        Pmax,     ///< \f$P^{\max}\f$ Maximum active power of converter 1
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
        kpp_ir,   ///< \f$K_\mathrm{pp}\f$ Active power control proportional gain
        kip_ir,   ///< \f$K_\mathrm{ip}\f$ Active power control integral gain
        kpp_i,    ///< \f$K_\mathrm{pi}\f$ DC voltage control proportional gain
        kip_i,    ///< \f$K_\mathrm{ii}\f$ DC voltage control integral gain
        Tg,       ///< \f$T_g\f$ Active current command time constant
        Tq,       ///< \f$T_q\f$ Reactive power filter time constant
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
        Ipmax1,   ///< \f$I_{p1}^{\max}\f$ Active current 1 of the capability curve
        Ipmax2,   ///< \f$I_{p2}^{\max}\f$ Active current 2 of the capability curve
        Ipmax3,   ///< \f$I_{p3}^{\max}\f$ Active current 3 of the capability curve
        Iqmax2,   ///< \f$I_{q2}^{\max}\f$ Maximum reactive current 2 of the capability curve
        Iqmax3,   ///< \f$I_{q3}^{\max}\f$ Maximum reactive current 3 of the capability curve
        Iqmin2,   ///< \f$I_{q2}^{\min}\f$ Minimum reactive current 2 of the capability curve
        Iqmin3,   ///< \f$I_{q3}^{\min}\f$ Minimum reactive current 3 of the capability curve
        Vblkf,    ///< \f$V_\mathrm{blkf}\f$ Blocking voltage of converter 1
        Vblkt,    ///< \f$V_\mathrm{blkt}\f$ Blocking voltage of converter 2
        Vunblk,   ///< \f$V_\mathrm{unblk}\f$ Voltage above which a converter restarts
        plldelay, ///< \f$T_\mathrm{pll}\f$ Restart delay
        Te,       ///< \f$T_e\f$ Source voltage time constant
        Rfilt,    ///< \f$R_f\f$ Filter resistance
        Xfilt,    ///< \f$X_f\f$ Filter reactance
      };

      /// Buses for the VHVDC3 converter model.
      enum class Vhvdc3Buses : size_t
      {
        bus1, ///< Bus-1 terminal ID
        bus2, ///< Bus-2 terminal ID
      };

      /// Signal inputs for the VHVDC3 converter model.
      enum class Vhvdc3SignalInputs : size_t
      {
        pref,   ///< Optional active power reference of converter 1 signal ID
        udcref, ///< Optional DC voltage reference of converter 2 signal ID
        vqref1, ///< Optional reactive control reference of bus 1 signal ID
        vqref2, ///< Optional reactive control reference of bus 2 signal ID
        qref1,  ///< Optional grid-forming reactive power reference signal ID
        vaux1,  ///< Optional auxiliary voltage signal of bus 1 signal ID
        vaux2,  ///< Optional auxiliary voltage signal of bus 2 signal ID
        freq1,  ///< Optional frequency of bus 1, absolute per unit signal ID
      };

      /// Signal outputs for the VHVDC3 converter model.
      enum class Vhvdc3SignalOutputs : size_t
      {
      };

      /// Variables available through the monitor interface.
      enum class Vhvdc3MonitorableVariables : size_t
      {
        p1,     ///< Active power into bus 1 (system base)
        q1,     ///< Reactive power into bus 1 (system base)
        p2,     ///< Active power into bus 2 (system base)
        q2,     ///< Reactive power into bus 2 (system base)
        udc1,   ///< DC voltage of converter 1
        udc2,   ///< DC voltage of converter 2
        idc,    ///< Current of the DC line
        ich,    ///< Chopper current
        ech,    ///< Chopper energy
        speed,  ///< Frequency deviation of the grid-forming control
        block1, ///< Blocking of converter 1
        block2, ///< Blocking of converter 2
        trip,   ///< Trip command
      };

      /// Initial values for the VHVDC3 converter model.
      enum class Vhvdc3InitialValues : size_t
      {
        ir1,        ///< Initial real current into bus 1 on system base
        ii1,        ///< Initial imaginary current into bus 1 on system base
        ir2,        ///< Initial real current into bus 2 on system base
        ii2,        ///< Initial imaginary current into bus 2 on system base
        in_service, ///< Initial service status
        pref,       ///< Active power reference of converter 1
        udcref,     ///< DC voltage reference of converter 2
        vqref1,     ///< Reactive control reference of bus 1
        vqref2,     ///< Reactive control reference of bus 2
        qref1,      ///< Grid-forming reactive power reference
        vaux1,      ///< Auxiliary voltage signal of bus 1
        vaux2,      ///< Auxiliary voltage signal of bus 2
        freq1,      ///< Frequency of bus 1, absolute per unit
      };

      /**
       * @brief Model data for VHVDC3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Vhvdc3
       */
      template <typename real_type, typename index_type>
      using Vhvdc3Data =
          ComponentData<real_type,
                        index_type,
                        Vhvdc3Parameters,
                        Vhvdc3Buses,
                        Vhvdc3SignalInputs,
                        Vhvdc3SignalOutputs,
                        Vhvdc3MonitorableVariables,
                        Vhvdc3InitialValues>;

      /// Type of the manifest of the VHVDC3 data
      using Vhvdc3Manifest = ComponentManifest<Vhvdc3Parameters,
                                               Vhvdc3Buses,
                                               Vhvdc3SignalInputs,
                                               Vhvdc3SignalOutputs,
                                               Vhvdc3MonitorableVariables,
                                               Vhvdc3InitialValues>;

      /// Units, symbols and descriptions of the VHVDC3 data
      inline constexpr Vhvdc3Manifest VHVDC3_MANIFEST{
          .class_name     = "Vhvdc3",
          .description    = "Generic VSC DC line with a voltage source interface and grid-forming control",
          .parameters     = {{
              {Vhvdc3Parameters::MWRate, "MW", "S^\\mathrm{base}", "Power rating of the line"},
              {Vhvdc3Parameters::GFMflag, "boolean", "s_G", "Control mode of converter 1"},
              {Vhvdc3Parameters::Vdcrated, "kV", "U_\\mathrm{rated}", "Rated DC voltage"},
              {Vhvdc3Parameters::Rdc, "Ohm", "R_\\mathrm{dc}", "Resistance of the DC line"},
              {Vhvdc3Parameters::Ldc, "mH", "L_\\mathrm{dc}", "Inductance of the DC line"},
              {Vhvdc3Parameters::Cdc, "uF", "C_\\mathrm{dc}", "Capacitance at each end of the DC line"},
              {Vhvdc3Parameters::Effrec, "-", "\\eta_R", "Efficiency of a converter as a rectifier"},
              {Vhvdc3Parameters::Effinv, "-", "\\eta_I", "Efficiency of a converter as an inverter"},
              {Vhvdc3Parameters::Rchop, "p.u.", "R_\\mathrm{ch}", "Chopper resistance"},
              {Vhvdc3Parameters::Vchopon, "p.u.", "U_\\mathrm{on}", "Chopper activation voltage"},
              {Vhvdc3Parameters::Vchopoff, "p.u.", "U_\\mathrm{off}", "Chopper deactivation voltage"},
              {Vhvdc3Parameters::Tdiss, "s", "T_\\mathrm{diss}", "Heat dissipation time constant of the chopper"},
              {Vhvdc3Parameters::ECHmax, "MJ", "E_\\mathrm{CH}^{\\max}", "Maximum chopper energy"},
              {Vhvdc3Parameters::Tr, "s", "T_r", "Voltage, frequency and active power filter time constant"},
              {Vhvdc3Parameters::Qdrp, "p.u.", "D_Q", "Grid-forming reactive power droop"},
              {Vhvdc3Parameters::K_pv, "p.u.", "K_\\mathrm{pg}", "Grid-forming voltage control proportional gain"},
              {Vhvdc3Parameters::K_iv, "p.u./s", "K_\\mathrm{ig}", "Grid-forming voltage control integral gain"},
              {Vhvdc3Parameters::Idmax, "p.u.", "I_d^{\\max}", "Maximum active current"},
              {Vhvdc3Parameters::Idmin, "p.u.", "I_d^{\\min}", "Minimum active current"},
              {Vhvdc3Parameters::Iqmax, "p.u.", "I_q^{\\max}", "Maximum grid-forming reactive current"},
              {Vhvdc3Parameters::Iqmin, "p.u.", "I_q^{\\min}", "Minimum grid-forming reactive current"},
              {Vhvdc3Parameters::Tg_r, "s", "T_\\mathrm{gr}", "Grid-forming inner control time constant"},
              {Vhvdc3Parameters::kpw, "p.u.", "K_\\mathrm{p\\omega}", "Secondary frequency control proportional gain"},
              {Vhvdc3Parameters::kiw, "p.u./s", "K_\\mathrm{i\\omega}", "Secondary frequency control integral gain"},
              {Vhvdc3Parameters::Drp, "p.u.", "D_P", "Active power and frequency droop gain"},
              {Vhvdc3Parameters::d, "p.u.", "d", "Damping"},
              {Vhvdc3Parameters::M, "s", "M", "Virtual inertia"},
              {Vhvdc3Parameters::kplim, "p.u.", "K_\\mathrm{pl}", "Active power limiter proportional gain"},
              {Vhvdc3Parameters::kilim, "p.u./s", "K_\\mathrm{il}", "Active power limiter integral gain"},
              {Vhvdc3Parameters::dbdup, "p.u.", "D_{f\\mathrm{up}}", "Deadband below nominal frequency"},
              {Vhvdc3Parameters::dbddn, "p.u.", "D_{f\\mathrm{dn}}", "Deadband above nominal frequency"},
              {Vhvdc3Parameters::Drpup, "p.u.", "D_\\mathrm{up}", "Droop gain below nominal frequency"},
              {Vhvdc3Parameters::Drpdn, "p.u.", "D_\\mathrm{dn}", "Droop gain above nominal frequency"},
              {Vhvdc3Parameters::dPmax, "p.u./s", "R_P^{\\max}", "Maximum ramp rate of the power reference"},
              {Vhvdc3Parameters::dPmin, "p.u./s", "R_P^{\\min}", "Minimum ramp rate of the power reference"},
              {Vhvdc3Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum active power of converter 1"},
              {Vhvdc3Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum active power of converter 1"},
              {Vhvdc3Parameters::P1, "p.u.", "P_{c1}", "Power 1 of the power limit curve"},
              {Vhvdc3Parameters::P2, "p.u.", "P_{c2}", "Power 2 of the power limit curve"},
              {Vhvdc3Parameters::P3, "p.u.", "P_{c3}", "Power 3 of the power limit curve"},
              {Vhvdc3Parameters::P4, "p.u.", "P_{c4}", "Power 4 of the power limit curve"},
              {Vhvdc3Parameters::V1, "p.u.", "V_{c1}", "Voltage 1 of the power limit curve"},
              {Vhvdc3Parameters::V2, "p.u.", "V_{c2}", "Voltage 2 of the power limit curve"},
              {Vhvdc3Parameters::V3, "p.u.", "V_{c3}", "Voltage 3 of the power limit curve"},
              {Vhvdc3Parameters::V4, "p.u.", "V_{c4}", "Voltage 4 of the power limit curve"},
              {Vhvdc3Parameters::V5, "p.u.", "V_{c5}", "Voltage 5 of the power limit curve"},
              {Vhvdc3Parameters::V6, "p.u.", "V_{c6}", "Voltage 6 of the power limit curve"},
              {Vhvdc3Parameters::kpp_ir, "p.u.", "K_\\mathrm{pp}", "Active power control proportional gain"},
              {Vhvdc3Parameters::kip_ir, "p.u./s", "K_\\mathrm{ip}", "Active power control integral gain"},
              {Vhvdc3Parameters::kpp_i, "p.u.", "K_\\mathrm{pi}", "DC voltage control proportional gain"},
              {Vhvdc3Parameters::kip_i, "p.u./s", "K_\\mathrm{ii}", "DC voltage control integral gain"},
              {Vhvdc3Parameters::Tg, "s", "T_g", "Active current command time constant"},
              {Vhvdc3Parameters::Tq, "s", "T_q", "Reactive power filter time constant"},
              {Vhvdc3Parameters::Tp, "s", "T_p", "Active power filter time constant"},
              {Vhvdc3Parameters::Kc, "p.u.", "K_c", "Reactive droop gain"},
              {Vhvdc3Parameters::dbd1, "p.u.", "D_1", "Voltage deadband"},
              {Vhvdc3Parameters::Kpv, "p.u.", "K_\\mathrm{pv}", "Voltage control proportional gain"},
              {Vhvdc3Parameters::Kiv, "p.u./s", "K_\\mathrm{iv}", "Voltage control integral gain"},
              {Vhvdc3Parameters::RefFlag, "integer", "n_\\mathrm{ref}", "Reactive control mode"},
              {Vhvdc3Parameters::dbd2, "p.u.", "D_2", "Reactive power deadband"},
              {Vhvdc3Parameters::Kpq, "p.u.", "K_\\mathrm{pq}", "Reactive power control proportional gain"},
              {Vhvdc3Parameters::Kiq, "p.u./s", "K_\\mathrm{iq}", "Reactive power control integral gain"},
              {Vhvdc3Parameters::dQmax, "p.u./s", "R_Q^{\\max}", "Maximum ramp rate of the reactive control"},
              {Vhvdc3Parameters::dQmin, "p.u./s", "R_Q^{\\min}", "Minimum ramp rate of the reactive control"},
              {Vhvdc3Parameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current"},
              {Vhvdc3Parameters::Ipmax1, "p.u.", "I_{p1}^{\\max}", "Active current 1 of the capability curve"},
              {Vhvdc3Parameters::Ipmax2, "p.u.", "I_{p2}^{\\max}", "Active current 2 of the capability curve"},
              {Vhvdc3Parameters::Ipmax3, "p.u.", "I_{p3}^{\\max}", "Active current 3 of the capability curve"},
              {Vhvdc3Parameters::Iqmax2, "p.u.", "I_{q2}^{\\max}", "Maximum reactive current 2 of the capability curve"},
              {Vhvdc3Parameters::Iqmax3, "p.u.", "I_{q3}^{\\max}", "Maximum reactive current 3 of the capability curve"},
              {Vhvdc3Parameters::Iqmin2, "p.u.", "I_{q2}^{\\min}", "Minimum reactive current 2 of the capability curve"},
              {Vhvdc3Parameters::Iqmin3, "p.u.", "I_{q3}^{\\min}", "Minimum reactive current 3 of the capability curve"},
              {Vhvdc3Parameters::Vblkf, "p.u.", "V_\\mathrm{blkf}", "Blocking voltage of converter 1"},
              {Vhvdc3Parameters::Vblkt, "p.u.", "V_\\mathrm{blkt}", "Blocking voltage of converter 2"},
              {Vhvdc3Parameters::Vunblk, "p.u.", "V_\\mathrm{unblk}", "Voltage above which a converter restarts"},
              {Vhvdc3Parameters::plldelay, "s", "T_\\mathrm{pll}", "Restart delay"},
              {Vhvdc3Parameters::Te, "s", "T_e", "Source voltage time constant"},
              {Vhvdc3Parameters::Rfilt, "p.u.", "R_f", "Filter resistance"},
              {Vhvdc3Parameters::Xfilt, "p.u.", "X_f", "Filter reactance"},
          }},
          .buses          = {{
              {Vhvdc3Buses::bus1, "Bus-1 terminal"},
              {Vhvdc3Buses::bus2, "Bus-2 terminal"},
          }},
          .inputs         = {{
              {Vhvdc3SignalInputs::pref, "Active power reference of converter 1, system base"},
              {Vhvdc3SignalInputs::udcref, "DC voltage reference of converter 2"},
              {Vhvdc3SignalInputs::vqref1, "Reactive control reference of bus 1"},
              {Vhvdc3SignalInputs::vqref2, "Reactive control reference of bus 2"},
              {Vhvdc3SignalInputs::qref1, "Grid-forming reactive power reference, system base"},
              {Vhvdc3SignalInputs::vaux1, "Auxiliary voltage signal of bus 1"},
              {Vhvdc3SignalInputs::vaux2, "Auxiliary voltage signal of bus 2"},
              {Vhvdc3SignalInputs::freq1, "Frequency of bus 1, absolute per unit"},
          }},
          .outputs        = {},
          .monitors       = {{
              {Vhvdc3MonitorableVariables::p1, "p.u.", "Active power into bus 1, system base"},
              {Vhvdc3MonitorableVariables::q1, "p.u.", "Reactive power into bus 1, system base"},
              {Vhvdc3MonitorableVariables::p2, "p.u.", "Active power into bus 2, system base"},
              {Vhvdc3MonitorableVariables::q2, "p.u.", "Reactive power into bus 2, system base"},
              {Vhvdc3MonitorableVariables::udc1, "kV", "DC voltage of converter 1"},
              {Vhvdc3MonitorableVariables::udc2, "kV", "DC voltage of converter 2"},
              {Vhvdc3MonitorableVariables::idc, "kA", "Current of the DC line"},
              {Vhvdc3MonitorableVariables::ich, "kA", "Chopper current"},
              {Vhvdc3MonitorableVariables::ech, "MJ", "Chopper energy"},
              {Vhvdc3MonitorableVariables::speed, "p.u.", "Frequency deviation of the grid-forming control"},
              {Vhvdc3MonitorableVariables::block1, "-", "Blocking of converter 1"},
              {Vhvdc3MonitorableVariables::block2, "-", "Blocking of converter 2"},
              {Vhvdc3MonitorableVariables::trip, "-", "Trip command"},
          }},
          .initial_values = {{
              {Vhvdc3InitialValues::ir1, "p.u.", "Initial real current into bus 1 on system base"},
              {Vhvdc3InitialValues::ii1, "p.u.", "Initial imaginary current into bus 1 on system base"},
              {Vhvdc3InitialValues::ir2, "p.u.", "Initial real current into bus 2 on system base"},
              {Vhvdc3InitialValues::ii2, "p.u.", "Initial imaginary current into bus 2 on system base"},
              {Vhvdc3InitialValues::in_service, "boolean", "Initial service status"},
              {Vhvdc3InitialValues::pref, "p.u.", "Active power reference of converter 1"},
              {Vhvdc3InitialValues::udcref, "kV", "DC voltage reference of converter 2"},
              {Vhvdc3InitialValues::vqref1, "p.u.", "Reactive control reference of bus 1"},
              {Vhvdc3InitialValues::vqref2, "p.u.", "Reactive control reference of bus 2"},
              {Vhvdc3InitialValues::qref1, "p.u.", "Grid-forming reactive power reference"},
              {Vhvdc3InitialValues::vaux1, "p.u.", "Auxiliary voltage signal of bus 1"},
              {Vhvdc3InitialValues::vaux2, "p.u.", "Auxiliary voltage signal of bus 2"},
              {Vhvdc3InitialValues::freq1, "p.u.", "Frequency of bus 1, absolute per unit"},
          }},
      };

      static_assert(VHVDC3_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
