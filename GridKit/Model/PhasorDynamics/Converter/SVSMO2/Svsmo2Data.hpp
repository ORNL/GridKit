/**
 * @file Svsmo2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the SVSMO2 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the SVSMO2 converter model.
      enum class Svsmo2Parameters : size_t
      {
        mva,      ///< \f$S^\mathrm{base}\f$ Component power base
        UVSBmax,  ///< \f$B_\mathrm{UV}^{\max}\f$ Maximum susceptance during the undervoltage strategy
        UV1,      ///< \f$V_\mathrm{UV1}\f$ Undervoltage setpoint 1
        UV2,      ///< \f$V_\mathrm{UV2}\f$ Undervoltage setpoint 2
        UVT,      ///< \f$V_\mathrm{UVT}\f$ Undervoltage trip setpoint
        OV1,      ///< \f$V_\mathrm{OV1}\f$ Overvoltage setpoint 1
        OV2,      ///< \f$V_\mathrm{OV2}\f$ Overvoltage setpoint 2
        UVtm1,    ///< \f$T_\mathrm{UV1}\f$ Undervoltage time 1
        UVtm2,    ///< \f$T_\mathrm{UVT}\f$ Undervoltage trip time
        OVtm1,    ///< \f$T_\mathrm{OV1}\f$ Overvoltage trip time 1
        OVtm2,    ///< \f$T_\mathrm{OV2}\f$ Overvoltage trip time 2
        Flag1,    ///< \f$s_\mathrm{MSS}\f$ Mechanically switched shunt flag
        Flag2,    ///< \f$s_\mathrm{NL}\f$ Slope flag
        Xc1,      ///< \f$X_\mathrm{C1}\f$ Linear slope, or slope above the upper breakpoint
        Xc2,      ///< \f$X_\mathrm{C2}\f$ Slope between the breakpoints
        Xc3,      ///< \f$X_\mathrm{C3}\f$ Slope below the lower breakpoint
        Vup,      ///< \f$V_\mathrm{up}\f$ Upper voltage breakpoint of the slope
        Vlow,     ///< \f$V_\mathrm{low}\f$ Lower voltage breakpoint of the slope
        Tc1,      ///< \f$T_\mathrm{C1}\f$ Voltage measurement lead time constant
        Tb1,      ///< \f$T_\mathrm{B1}\f$ Voltage measurement lag time constant
        Tc2,      ///< \f$T_\mathrm{C2}\f$ Transient gain reduction lead time constant
        Tb2,      ///< \f$T_\mathrm{B2}\f$ Transient gain reduction lag time constant
        Kpv,      ///< \f$K_\mathrm{PV}\f$ Voltage regulator proportional gain
        Kiv,      ///< \f$K_\mathrm{IV}\f$ Voltage regulator integral gain
        Vemax,    ///< \f$V_e^{\max}\f$ Maximum voltage error
        Vemin,    ///< \f$V_e^{\min}\f$ Minimum voltage error
        T2,       ///< \f$T_2\f$ Firing delay time constant
        Tshrt,    ///< \f$T_\mathrm{shrt}\f$ Short-term rating time
        Kps,      ///< \f$K_\mathrm{PS}\f$ Slow regulator proportional gain
        Kis,      ///< \f$K_\mathrm{IS}\f$ Slow regulator integral gain
        Vrmax,    ///< \f$V_R^{\max}\f$ Maximum slow regulator output
        Vrmin,    ///< \f$V_R^{\min}\f$ Minimum slow regulator output
        Vdbd1,    ///< \f$D_1\f$ Voltage deadband
        Vdbd2,    ///< \f$D_2\f$ Inner voltage deadband
        Tdbd,     ///< \f$T_D\f$ Time inside the inner deadband to return
        PLLdelay, ///< \f$T_\mathrm{PLL}\f$ PLL recovery delay
        Eps,      ///< \f$\Delta Q\f$ Increase of the slow regulator band
        Bscs,     ///< \f$Q_\mathrm{cs}\f$ Capacitive end of the slow regulator band
        Bsis,     ///< \f$Q_\mathrm{is}\f$ Inductive end of the slow regulator band
        dbe,      ///< \f$D_e\f$ Voltage error deadband
        dbb,      ///< \f$D_B\f$ Susceptance deadband
        Qbr1,     ///< \f$Q_1\f$ Reactive power of branch 1 at nominal voltage
        Qbr2,     ///< \f$Q_2\f$ Reactive power of branch 2 at nominal voltage
        Qbr3,     ///< \f$Q_3\f$ Reactive power of branch 3 at nominal voltage
        Qbr4,     ///< \f$Q_4\f$ Reactive power of branch 4 at nominal voltage
        Vrefmin,  ///< \f$V_\mathrm{ref}^{\min}\f$ Minimum reference
        Vrefmax,  ///< \f$V_\mathrm{ref}^{\max}\f$ Maximum reference
      };

      /// Buses for the SVSMO2 converter model.
      enum class Svsmo2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the SVSMO2 converter model.
      enum class Svsmo2SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional auxiliary voltage signal signal ID
      };

      /// Signal outputs for the SVSMO2 converter model.
      enum class Svsmo2SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Svsmo2MonitorableVariables : size_t
      {
        ir,   ///< Terminal current, real component (system base)
        ii,   ///< Terminal current, imaginary component (system base)
        p,    ///< Active power into the bus (system base)
        q,    ///< Reactive power into the bus (system base)
        b,    ///< Susceptance (component base)
        bord, ///< Susceptance order (component base)
        trip, ///< Trip command
      };

      /// Initial values for the SVSMO2 converter model.
      enum class Svsmo2InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        vs,         ///< Auxiliary voltage signal
        vref,       ///< Voltage-control reference
        bcmd,       ///< Voltage regulator integrator
      };

      /**
       * @brief Model data for SVSMO2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Svsmo2
       */
      template <typename real_type, typename index_type>
      using Svsmo2Data =
          ComponentData<real_type,
                        index_type,
                        Svsmo2Parameters,
                        Svsmo2Buses,
                        Svsmo2SignalInputs,
                        Svsmo2SignalOutputs,
                        Svsmo2MonitorableVariables,
                        Svsmo2InitialValues>;

      /// Type of the manifest of the SVSMO2 data
      using Svsmo2Manifest = ComponentManifest<Svsmo2Parameters,
                                               Svsmo2Buses,
                                               Svsmo2SignalInputs,
                                               Svsmo2SignalOutputs,
                                               Svsmo2MonitorableVariables,
                                               Svsmo2InitialValues>;

      /// Units, symbols and descriptions of the SVSMO2 data
      inline constexpr Svsmo2Manifest SVSMO2_MANIFEST{
          .class_name     = "Svsmo2",
          .description    = "SVSMO2 is the WECC generic model of a static var system with thyristor switched capacitors and reactors",
          .parameters     = {{
              {Svsmo2Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Svsmo2Parameters::UVSBmax, "p.u.", "B_\\mathrm{UV}^{\\max}", "Maximum susceptance during the undervoltage strategy"},
              {Svsmo2Parameters::UV1, "p.u.", "V_\\mathrm{UV1}", "Undervoltage setpoint 1"},
              {Svsmo2Parameters::UV2, "p.u.", "V_\\mathrm{UV2}", "Undervoltage setpoint 2"},
              {Svsmo2Parameters::UVT, "p.u.", "V_\\mathrm{UVT}", "Undervoltage trip setpoint"},
              {Svsmo2Parameters::OV1, "p.u.", "V_\\mathrm{OV1}", "Overvoltage setpoint 1"},
              {Svsmo2Parameters::OV2, "p.u.", "V_\\mathrm{OV2}", "Overvoltage setpoint 2"},
              {Svsmo2Parameters::UVtm1, "s", "T_\\mathrm{UV1}", "Undervoltage time 1"},
              {Svsmo2Parameters::UVtm2, "s", "T_\\mathrm{UVT}", "Undervoltage trip time"},
              {Svsmo2Parameters::OVtm1, "s", "T_\\mathrm{OV1}", "Overvoltage trip time 1"},
              {Svsmo2Parameters::OVtm2, "s", "T_\\mathrm{OV2}", "Overvoltage trip time 2"},
              {Svsmo2Parameters::Flag1, "boolean", "s_\\mathrm{MSS}", "Mechanically switched shunt flag"},
              {Svsmo2Parameters::Flag2, "boolean", "s_\\mathrm{NL}", "Slope flag"},
              {Svsmo2Parameters::Xc1, "p.u.", "X_\\mathrm{C1}", "Linear slope, or slope above the upper breakpoint"},
              {Svsmo2Parameters::Xc2, "p.u.", "X_\\mathrm{C2}", "Slope between the breakpoints"},
              {Svsmo2Parameters::Xc3, "p.u.", "X_\\mathrm{C3}", "Slope below the lower breakpoint"},
              {Svsmo2Parameters::Vup, "p.u.", "V_\\mathrm{up}", "Upper voltage breakpoint of the slope"},
              {Svsmo2Parameters::Vlow, "p.u.", "V_\\mathrm{low}", "Lower voltage breakpoint of the slope"},
              {Svsmo2Parameters::Tc1, "s", "T_\\mathrm{C1}", "Voltage measurement lead time constant"},
              {Svsmo2Parameters::Tb1, "s", "T_\\mathrm{B1}", "Voltage measurement lag time constant"},
              {Svsmo2Parameters::Tc2, "s", "T_\\mathrm{C2}", "Transient gain reduction lead time constant"},
              {Svsmo2Parameters::Tb2, "s", "T_\\mathrm{B2}", "Transient gain reduction lag time constant"},
              {Svsmo2Parameters::Kpv, "p.u.", "K_\\mathrm{PV}", "Voltage regulator proportional gain"},
              {Svsmo2Parameters::Kiv, "p.u./s", "K_\\mathrm{IV}", "Voltage regulator integral gain"},
              {Svsmo2Parameters::Vemax, "p.u.", "V_e^{\\max}", "Maximum voltage error"},
              {Svsmo2Parameters::Vemin, "p.u.", "V_e^{\\min}", "Minimum voltage error"},
              {Svsmo2Parameters::T2, "s", "T_2", "Firing delay time constant"},
              {Svsmo2Parameters::Tshrt, "s", "T_\\mathrm{shrt}", "Short-term rating time"},
              {Svsmo2Parameters::Kps, "p.u.", "K_\\mathrm{PS}", "Slow regulator proportional gain"},
              {Svsmo2Parameters::Kis, "p.u./s", "K_\\mathrm{IS}", "Slow regulator integral gain"},
              {Svsmo2Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum slow regulator output"},
              {Svsmo2Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum slow regulator output"},
              {Svsmo2Parameters::Vdbd1, "p.u.", "D_1", "Voltage deadband"},
              {Svsmo2Parameters::Vdbd2, "p.u.", "D_2", "Inner voltage deadband"},
              {Svsmo2Parameters::Tdbd, "s", "T_D", "Time inside the inner deadband to return"},
              {Svsmo2Parameters::PLLdelay, "s", "T_\\mathrm{PLL}", "PLL recovery delay"},
              {Svsmo2Parameters::Eps, "Mvar", "\\Delta Q", "Increase of the slow regulator band"},
              {Svsmo2Parameters::Bscs, "Mvar", "Q_\\mathrm{cs}", "Capacitive end of the slow regulator band"},
              {Svsmo2Parameters::Bsis, "Mvar", "Q_\\mathrm{is}", "Inductive end of the slow regulator band"},
              {Svsmo2Parameters::dbe, "p.u.", "D_e", "Voltage error deadband"},
              {Svsmo2Parameters::dbb, "p.u.", "D_B", "Susceptance deadband"},
              {Svsmo2Parameters::Qbr1, "Mvar", "Q_1", "Reactive power of branch 1 at nominal voltage"},
              {Svsmo2Parameters::Qbr2, "Mvar", "Q_2", "Reactive power of branch 2 at nominal voltage"},
              {Svsmo2Parameters::Qbr3, "Mvar", "Q_3", "Reactive power of branch 3 at nominal voltage"},
              {Svsmo2Parameters::Qbr4, "Mvar", "Q_4", "Reactive power of branch 4 at nominal voltage"},
              {Svsmo2Parameters::Vrefmin, "p.u.", "V_\\mathrm{ref}^{\\min}", "Minimum reference"},
              {Svsmo2Parameters::Vrefmax, "p.u.", "V_\\mathrm{ref}^{\\max}", "Maximum reference"},
          }},
          .buses          = {{
              {Svsmo2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Svsmo2SignalInputs::vref, "Voltage-control reference"},
              {Svsmo2SignalInputs::vs, "Auxiliary voltage signal"},
          }},
          .outputs        = {{
              {Svsmo2SignalOutputs::ir, "Terminal current, real component"},
              {Svsmo2SignalOutputs::ii, "Terminal current, imaginary component"},
              {Svsmo2SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Svsmo2MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Svsmo2MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Svsmo2MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Svsmo2MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Svsmo2MonitorableVariables::b, "p.u.", "Susceptance, component base"},
              {Svsmo2MonitorableVariables::bord, "p.u.", "Susceptance order, component base"},
              {Svsmo2MonitorableVariables::trip, "-", "Trip command"},
          }},
          .initial_values = {{
              {Svsmo2InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Svsmo2InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Svsmo2InitialValues::in_service, "boolean", "Initial service status"},
              {Svsmo2InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Svsmo2InitialValues::vs, "p.u.", "Auxiliary voltage signal"},
              {Svsmo2InitialValues::vref, "p.u.", "Voltage-control reference"},
              {Svsmo2InitialValues::bcmd, "p.u.", "Voltage regulator integrator"},
          }},
      };

      static_assert(SVSMO2_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
