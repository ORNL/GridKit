/**
 * @file Svsmo3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the SVSMO3 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the SVSMO3 converter model.
      enum class Svsmo3Parameters : size_t
      {
        modbase, ///< \f$S^\mathrm{base}\f$ Component power base
        Xc0,     ///< \f$X_\mathrm{C0}\f$ Linear slope
        Tc1,     ///< \f$T_\mathrm{C1}\f$ Voltage measurement lead time constant
        Tb1,     ///< \f$T_\mathrm{B1}\f$ Voltage measurement lag time constant
        Kp,      ///< \f$K_P\f$ Voltage regulator proportional gain
        Ki,      ///< \f$K_I\f$ Voltage regulator integral gain
        vemax,   ///< \f$V_e^{\max}\f$ Maximum voltage error
        vemin,   ///< \f$V_e^{\min}\f$ Minimum voltage error
        To,      ///< \f$T_o\f$ Firing sequence control time constant
        Imax1,   ///< \f$I_1^{\max}\f$ Continuous current rating
        dbd,     ///< \f$D_V\f$ Voltage deadband
        Kpr,     ///< \f$K_\mathrm{PR}\f$ Slow reset proportional gain
        Kir,     ///< \f$K_\mathrm{IR}\f$ Slow reset integral gain
        Idbd,    ///< \f$I_\mathrm{dbd}\f$ Current band of the slow reset
        Vrmax,   ///< \f$V_R^{\max}\f$ Maximum slow reset output
        Vrmin,   ///< \f$V_R^{\min}\f$ Minimum slow reset output
        Ishrt,   ///< \f$k_\mathrm{shrt}\f$ Short-term current rating as a multiple of the continuous rating
        UV1,     ///< \f$V_\mathrm{UV1}\f$ Voltage below which the current limits decrease
        UV2,     ///< \f$V_\mathrm{UV2}\f$ Undervoltage at which the current limits reach 0
        OV1,     ///< \f$V_\mathrm{OV1}\f$ Voltage above which the current limits decrease
        OV2,     ///< \f$V_\mathrm{OV2}\f$ Overvoltage at which the current limits reach 0
        ecap,    ///< \f$s_\mathrm{MSS}\f$ Mechanically switched shunt flag
        sdelay,  ///< \f$T_\mathrm{s}\f$ Delay
        Flag1,   ///< \f$s_R\f$ Slow reset flag
        Flag2,   ///< \f$s_\mathrm{NL}\f$ Slope flag
        Xc1,     ///< \f$X_\mathrm{C1}\f$ Slope above the upper voltage breakpoint
        Xc2,     ///< \f$X_\mathrm{C2}\f$ Slope between the breakpoints
        Xc3,     ///< \f$X_\mathrm{C3}\f$ Slope below the lower voltage breakpoint
        V1,      ///< \f$V_1\f$ Upper voltage breakpoint of the slope
        V2,      ///< \f$V_2\f$ Lower voltage breakpoint of the slope
        Tc2,     ///< \f$T_\mathrm{C2}\f$ Transient gain reduction lead time constant
        Tb2,     ///< \f$T_\mathrm{B2}\f$ Transient gain reduction lag time constant
        Vrefmin, ///< \f$V_\mathrm{ref}^{\min}\f$ Minimum reference
        Vrefmax, ///< \f$V_\mathrm{ref}^{\max}\f$ Maximum reference
      };

      /// Buses for the SVSMO3 converter model.
      enum class Svsmo3Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the SVSMO3 converter model.
      enum class Svsmo3SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional auxiliary voltage signal signal ID
      };

      /// Signal outputs for the SVSMO3 converter model.
      enum class Svsmo3SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Svsmo3MonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
        it, ///< Reactive current (component base)
      };

      /// Initial values for the SVSMO3 converter model.
      enum class Svsmo3InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        vs,         ///< Auxiliary voltage signal
        vref,       ///< Voltage-control reference
      };

      /**
       * @brief Model data for SVSMO3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Svsmo3
       */
      template <typename real_type, typename index_type>
      using Svsmo3Data =
          ComponentData<real_type,
                        index_type,
                        Svsmo3Parameters,
                        Svsmo3Buses,
                        Svsmo3SignalInputs,
                        Svsmo3SignalOutputs,
                        Svsmo3MonitorableVariables,
                        Svsmo3InitialValues>;

      /// Type of the manifest of the SVSMO3 data
      using Svsmo3Manifest = ComponentManifest<Svsmo3Parameters,
                                               Svsmo3Buses,
                                               Svsmo3SignalInputs,
                                               Svsmo3SignalOutputs,
                                               Svsmo3MonitorableVariables,
                                               Svsmo3InitialValues>;

      /// Units, symbols and descriptions of the SVSMO3 data
      inline constexpr Svsmo3Manifest SVSMO3_MANIFEST{
          .class_name     = "Svsmo3",
          .description    = "WECC generic STATCOM based static var system model",
          .parameters     = {{
              {Svsmo3Parameters::modbase, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Svsmo3Parameters::Xc0, "p.u.", "X_\\mathrm{C0}", "Linear slope"},
              {Svsmo3Parameters::Tc1, "s", "T_\\mathrm{C1}", "Voltage measurement lead time constant"},
              {Svsmo3Parameters::Tb1, "s", "T_\\mathrm{B1}", "Voltage measurement lag time constant"},
              {Svsmo3Parameters::Kp, "p.u.", "K_P", "Voltage regulator proportional gain"},
              {Svsmo3Parameters::Ki, "p.u./s", "K_I", "Voltage regulator integral gain"},
              {Svsmo3Parameters::vemax, "p.u.", "V_e^{\\max}", "Maximum voltage error"},
              {Svsmo3Parameters::vemin, "p.u.", "V_e^{\\min}", "Minimum voltage error"},
              {Svsmo3Parameters::To, "s", "T_o", "Firing sequence control time constant"},
              {Svsmo3Parameters::Imax1, "p.u.", "I_1^{\\max}", "Continuous current rating"},
              {Svsmo3Parameters::dbd, "p.u.", "D_V", "Voltage deadband"},
              {Svsmo3Parameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Slow reset proportional gain"},
              {Svsmo3Parameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Slow reset integral gain"},
              {Svsmo3Parameters::Idbd, "p.u.", "I_\\mathrm{dbd}", "Current band of the slow reset"},
              {Svsmo3Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum slow reset output"},
              {Svsmo3Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum slow reset output"},
              {Svsmo3Parameters::Ishrt, "-", "k_\\mathrm{shrt}", "Short-term current rating as a multiple of the continuous rating"},
              {Svsmo3Parameters::UV1, "p.u.", "V_\\mathrm{UV1}", "Voltage below which the current limits decrease"},
              {Svsmo3Parameters::UV2, "p.u.", "V_\\mathrm{UV2}", "Undervoltage at which the current limits reach 0"},
              {Svsmo3Parameters::OV1, "p.u.", "V_\\mathrm{OV1}", "Voltage above which the current limits decrease"},
              {Svsmo3Parameters::OV2, "p.u.", "V_\\mathrm{OV2}", "Overvoltage at which the current limits reach 0"},
              {Svsmo3Parameters::ecap, "boolean", "s_\\mathrm{MSS}", "Mechanically switched shunt flag"},
              {Svsmo3Parameters::sdelay, "s", "T_\\mathrm{s}", "Delay"},
              {Svsmo3Parameters::Flag1, "boolean", "s_R", "Slow reset flag"},
              {Svsmo3Parameters::Flag2, "boolean", "s_\\mathrm{NL}", "Slope flag"},
              {Svsmo3Parameters::Xc1, "p.u.", "X_\\mathrm{C1}", "Slope above the upper voltage breakpoint"},
              {Svsmo3Parameters::Xc2, "p.u.", "X_\\mathrm{C2}", "Slope between the breakpoints"},
              {Svsmo3Parameters::Xc3, "p.u.", "X_\\mathrm{C3}", "Slope below the lower voltage breakpoint"},
              {Svsmo3Parameters::V1, "p.u.", "V_1", "Upper voltage breakpoint of the slope"},
              {Svsmo3Parameters::V2, "p.u.", "V_2", "Lower voltage breakpoint of the slope"},
              {Svsmo3Parameters::Tc2, "s", "T_\\mathrm{C2}", "Transient gain reduction lead time constant"},
              {Svsmo3Parameters::Tb2, "s", "T_\\mathrm{B2}", "Transient gain reduction lag time constant"},
              {Svsmo3Parameters::Vrefmin, "p.u.", "V_\\mathrm{ref}^{\\min}", "Minimum reference"},
              {Svsmo3Parameters::Vrefmax, "p.u.", "V_\\mathrm{ref}^{\\max}", "Maximum reference"},
          }},
          .buses          = {{
              {Svsmo3Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Svsmo3SignalInputs::vref, "Voltage-control reference"},
              {Svsmo3SignalInputs::vs, "Auxiliary voltage signal"},
          }},
          .outputs        = {{
              {Svsmo3SignalOutputs::ir, "Terminal current, real component"},
              {Svsmo3SignalOutputs::ii, "Terminal current, imaginary component"},
              {Svsmo3SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Svsmo3MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Svsmo3MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Svsmo3MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Svsmo3MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Svsmo3MonitorableVariables::it, "p.u.", "Reactive current, component base"},
          }},
          .initial_values = {{
              {Svsmo3InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Svsmo3InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Svsmo3InitialValues::in_service, "boolean", "Initial service status"},
              {Svsmo3InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Svsmo3InitialValues::vs, "p.u.", "Auxiliary voltage signal"},
              {Svsmo3InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(SVSMO3_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
