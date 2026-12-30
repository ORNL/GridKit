/**
 * @file Svsmo4Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the SVSMO4 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the SVSMO4 converter model.
      enum class Svsmo4Parameters : size_t
      {
        MVASTAT, ///< \f$S^\mathrm{base}\f$ Component power base
        Flag1,   ///< \f$s_R\f$ Slow reset flag
        Flag2,   ///< \f$M_X\f$ Slope option
        Tc1,     ///< \f$T_\mathrm{C1}\f$ Voltage measurement lead time constant
        Tb1,     ///< \f$T_\mathrm{B1}\f$ Voltage measurement lag time constant
        Kp,      ///< \f$K_P\f$ Voltage regulator proportional gain
        Ki,      ///< \f$K_I\f$ Voltage regulator integral gain
        vemax,   ///< \f$V_e^{\max}\f$ Maximum voltage error
        vemin,   ///< \f$V_e^{\min}\f$ Minimum voltage error
        Imaxc,   ///< \f$I_c^{\max}\f$ Continuous current rating of the converter
        dbd,     ///< \f$D_1\f$ Voltage deadband
        Kdbd,    ///< \f$K_D\f$ Ratio of the voltage deadband to the inner deadband
        Tdbd,    ///< \f$T_D\f$ Time inside the inner deadband to return
        Kpr,     ///< \f$K_\mathrm{PR}\f$ Slow reset proportional gain
        Kir,     ///< \f$K_\mathrm{IR}\f$ Slow reset integral gain
        Idbd,    ///< \f$I_\mathrm{dbd}\f$ Current band of the slow reset
        Vrmax,   ///< \f$V_R^{\max}\f$ Maximum slow reset output
        Vrmin,   ///< \f$V_R^{\min}\f$ Minimum slow reset output
        UV,      ///< \f$V_\mathrm{UV}\f$ Voltage below which the undervoltage strategy acts
        OV,      ///< \f$V_\mathrm{OV}\f$ Voltage above which the overvoltage strategy acts
        Ttrip,   ///< \f$T_\mathrm{trip}\f$ Overvoltage trip time
        Tplld,   ///< \f$T_\mathrm{PLL}\f$ PLL recovery delay
        Icin,    ///< \f$I_\mathrm{cin}\f$ Converter current above which the capacitor is switched in
        Icout,   ///< \f$I_\mathrm{cout}\f$ Converter current below which the capacitor is switched out
        Ilin,    ///< \f$I_\mathrm{lin}\f$ Converter current below which the reactor is switched in
        Ilout,   ///< \f$I_\mathrm{lout}\f$ Converter current above which the reactor is switched out
        Xc1,     ///< \f$X_\mathrm{C1}\f$ Linear or capacitive slope, or slope above the upper voltage breakpoint
        Xc2,     ///< \f$X_\mathrm{C2}\f$ Inductive slope, or slope between the breakpoints
        Xc3,     ///< \f$X_\mathrm{C3}\f$ Slope below the lower voltage breakpoint
        Vc1,     ///< \f$V_1\f$ Upper voltage breakpoint of the slope
        Vc2,     ///< \f$V_2\f$ Lower voltage breakpoint of the slope
        Tc2,     ///< \f$T_\mathrm{C2}\f$ Transient gain reduction lead time constant
        Tb2,     ///< \f$T_\mathrm{B2}\f$ Transient gain reduction lag time constant
        To,      ///< \f$T_o\f$ Firing sequence control time constant
        Tfltr,   ///< \f$T_\mathrm{fltr}\f$ Voltage filter time constant of the voltage strategies
        Tcom,    ///< \f$T_\mathrm{com}\f$ Communication time constant of the plant command
        Qtsc,    ///< \f$Q_\mathrm{tsc}\f$ Reactive power of the capacitor at nominal voltage
        Qtsr,    ///< \f$Q_\mathrm{tsr}\f$ Reactive power of the reactor at nominal voltage
        Vrefmin, ///< \f$V_\mathrm{ref}^{\min}\f$ Minimum reference
        Vrefmax, ///< \f$V_\mathrm{ref}^{\max}\f$ Maximum reference
      };

      /// Buses for the SVSMO4 converter model.
      enum class Svsmo4Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the SVSMO4 converter model.
      enum class Svsmo4SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional auxiliary voltage signal signal ID
        iaux, ///< Optional reactive current of the controlled plant signal ID
      };

      /// Signal outputs for the SVSMO4 converter model.
      enum class Svsmo4SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
        iqcmd,   ///< Optional reactive current command of the controlled plant signal ID
      };

      /// Variables available through the monitor interface.
      enum class Svsmo4MonitorableVariables : size_t
      {
        ir,    ///< Terminal current, real component (system base)
        ii,    ///< Terminal current, imaginary component (system base)
        p,     ///< Active power into the bus (system base)
        q,     ///< Reactive power into the bus (system base)
        it,    ///< Total reactive current demand (component base)
        iconv, ///< Converter current demand (component base)
        icap,  ///< Capacitor current (component base)
        iind,  ///< Reactor current (component base)
        trip,  ///< Trip command
      };

      /// Initial values for the SVSMO4 converter model.
      enum class Svsmo4InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        iqcmd,      ///< Reactive current command of the controlled plant
        iaux,       ///< Reactive current of the controlled plant
        vs,         ///< Auxiliary voltage signal
        vref,       ///< Voltage-control reference
        tsc,        ///< Capacitor switched in, 0 or 1
        tsr,        ///< Reactor switched in, 0 or 1
      };

      /**
       * @brief Model data for SVSMO4: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Svsmo4
       */
      template <typename real_type, typename index_type>
      using Svsmo4Data =
          ComponentData<real_type,
                        index_type,
                        Svsmo4Parameters,
                        Svsmo4Buses,
                        Svsmo4SignalInputs,
                        Svsmo4SignalOutputs,
                        Svsmo4MonitorableVariables,
                        Svsmo4InitialValues>;

      /// Type of the manifest of the SVSMO4 data
      using Svsmo4Manifest = ComponentManifest<Svsmo4Parameters,
                                               Svsmo4Buses,
                                               Svsmo4SignalInputs,
                                               Svsmo4SignalOutputs,
                                               Svsmo4MonitorableVariables,
                                               Svsmo4InitialValues>;

      /// Units, symbols and descriptions of the SVSMO4 data
      inline constexpr Svsmo4Manifest SVSMO4_MANIFEST{
          .class_name     = "Svsmo4",
          .description    = "SVSMO4 is the WECC generic model of a hybrid STATCOM: a voltage-source converter with one thyristor switched capacitor and one thyristor switched reactor",
          .parameters     = {{
              {Svsmo4Parameters::MVASTAT, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Svsmo4Parameters::Flag1, "boolean", "s_R", "Slow reset flag"},
              {Svsmo4Parameters::Flag2, "integer", "M_X", "Slope option"},
              {Svsmo4Parameters::Tc1, "s", "T_\\mathrm{C1}", "Voltage measurement lead time constant"},
              {Svsmo4Parameters::Tb1, "s", "T_\\mathrm{B1}", "Voltage measurement lag time constant"},
              {Svsmo4Parameters::Kp, "p.u.", "K_P", "Voltage regulator proportional gain"},
              {Svsmo4Parameters::Ki, "p.u./s", "K_I", "Voltage regulator integral gain"},
              {Svsmo4Parameters::vemax, "p.u.", "V_e^{\\max}", "Maximum voltage error"},
              {Svsmo4Parameters::vemin, "p.u.", "V_e^{\\min}", "Minimum voltage error"},
              {Svsmo4Parameters::Imaxc, "p.u.", "I_c^{\\max}", "Continuous current rating of the converter"},
              {Svsmo4Parameters::dbd, "p.u.", "D_1", "Voltage deadband"},
              {Svsmo4Parameters::Kdbd, "-", "K_D", "Ratio of the voltage deadband to the inner deadband"},
              {Svsmo4Parameters::Tdbd, "s", "T_D", "Time inside the inner deadband to return"},
              {Svsmo4Parameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Slow reset proportional gain"},
              {Svsmo4Parameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Slow reset integral gain"},
              {Svsmo4Parameters::Idbd, "p.u.", "I_\\mathrm{dbd}", "Current band of the slow reset"},
              {Svsmo4Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum slow reset output"},
              {Svsmo4Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum slow reset output"},
              {Svsmo4Parameters::UV, "p.u.", "V_\\mathrm{UV}", "Voltage below which the undervoltage strategy acts"},
              {Svsmo4Parameters::OV, "p.u.", "V_\\mathrm{OV}", "Voltage above which the overvoltage strategy acts"},
              {Svsmo4Parameters::Ttrip, "s", "T_\\mathrm{trip}", "Overvoltage trip time"},
              {Svsmo4Parameters::Tplld, "s", "T_\\mathrm{PLL}", "PLL recovery delay"},
              {Svsmo4Parameters::Icin, "p.u.", "I_\\mathrm{cin}", "Converter current above which the capacitor is switched in"},
              {Svsmo4Parameters::Icout, "p.u.", "I_\\mathrm{cout}", "Converter current below which the capacitor is switched out"},
              {Svsmo4Parameters::Ilin, "p.u.", "I_\\mathrm{lin}", "Converter current below which the reactor is switched in"},
              {Svsmo4Parameters::Ilout, "p.u.", "I_\\mathrm{lout}", "Converter current above which the reactor is switched out"},
              {Svsmo4Parameters::Xc1, "p.u.", "X_\\mathrm{C1}", "Linear or capacitive slope, or slope above the upper voltage breakpoint"},
              {Svsmo4Parameters::Xc2, "p.u.", "X_\\mathrm{C2}", "Inductive slope, or slope between the breakpoints"},
              {Svsmo4Parameters::Xc3, "p.u.", "X_\\mathrm{C3}", "Slope below the lower voltage breakpoint"},
              {Svsmo4Parameters::Vc1, "p.u.", "V_1", "Upper voltage breakpoint of the slope"},
              {Svsmo4Parameters::Vc2, "p.u.", "V_2", "Lower voltage breakpoint of the slope"},
              {Svsmo4Parameters::Tc2, "s", "T_\\mathrm{C2}", "Transient gain reduction lead time constant"},
              {Svsmo4Parameters::Tb2, "s", "T_\\mathrm{B2}", "Transient gain reduction lag time constant"},
              {Svsmo4Parameters::To, "s", "T_o", "Firing sequence control time constant"},
              {Svsmo4Parameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage filter time constant of the voltage strategies"},
              {Svsmo4Parameters::Tcom, "s", "T_\\mathrm{com}", "Communication time constant of the plant command"},
              {Svsmo4Parameters::Qtsc, "Mvar", "Q_\\mathrm{tsc}", "Reactive power of the capacitor at nominal voltage"},
              {Svsmo4Parameters::Qtsr, "Mvar", "Q_\\mathrm{tsr}", "Reactive power of the reactor at nominal voltage"},
              {Svsmo4Parameters::Vrefmin, "p.u.", "V_\\mathrm{ref}^{\\min}", "Minimum reference"},
              {Svsmo4Parameters::Vrefmax, "p.u.", "V_\\mathrm{ref}^{\\max}", "Maximum reference"},
          }},
          .buses          = {{
              {Svsmo4Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Svsmo4SignalInputs::vref, "Voltage-control reference"},
              {Svsmo4SignalInputs::vs, "Auxiliary voltage signal"},
              {Svsmo4SignalInputs::iaux, "Reactive current of the controlled plant, system base"},
          }},
          .outputs        = {{
              {Svsmo4SignalOutputs::ir, "Terminal current, real component"},
              {Svsmo4SignalOutputs::ii, "Terminal current, imaginary component"},
              {Svsmo4SignalOutputs::qbranch, "Reactive power into the bus"},
              {Svsmo4SignalOutputs::iqcmd, "Reactive current command of the controlled plant"},
          }},
          .monitors       = {{
              {Svsmo4MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Svsmo4MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Svsmo4MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Svsmo4MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Svsmo4MonitorableVariables::it, "p.u.", "Total reactive current demand, component base"},
              {Svsmo4MonitorableVariables::iconv, "p.u.", "Converter current demand, component base"},
              {Svsmo4MonitorableVariables::icap, "p.u.", "Capacitor current, component base"},
              {Svsmo4MonitorableVariables::iind, "p.u.", "Reactor current, component base"},
              {Svsmo4MonitorableVariables::trip, "-", "Trip command"},
          }},
          .initial_values = {{
              {Svsmo4InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Svsmo4InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Svsmo4InitialValues::in_service, "boolean", "Initial service status"},
              {Svsmo4InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Svsmo4InitialValues::iqcmd, "p.u.", "Reactive current command of the controlled plant"},
              {Svsmo4InitialValues::iaux, "p.u.", "Reactive current of the controlled plant"},
              {Svsmo4InitialValues::vs, "p.u.", "Auxiliary voltage signal"},
              {Svsmo4InitialValues::vref, "p.u.", "Voltage-control reference"},
              {Svsmo4InitialValues::tsc, "-", "Capacitor switched in, 0 or 1"},
              {Svsmo4InitialValues::tsr, "-", "Reactor switched in, 0 or 1"},
          }},
      };

      static_assert(SVSMO4_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
