/**
 * @file Svsmo1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the SVSMO1 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the SVSMO1 converter model.
      enum class Svsmo1Parameters : size_t
      {
        mva,      ///< \f$S^\mathrm{base}\f$ Component power base
        UVSBmax,  ///< \f$B_\mathrm{UV}^{\max}\f$ Maximum susceptance during the undervoltage strategy
        UV1,      ///< \f$V_\mathrm{UV1}\f$ Undervoltage setpoint 1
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
        Bmax,     ///< \f$B^{\max}\f$ Continuous maximum capacitive susceptance
        Bmin,     ///< \f$B^{\min}\f$ Continuous minimum inductive susceptance
        Tshrt,    ///< \f$T_\mathrm{shrt}\f$ Short-term rating time
        Kps,      ///< \f$K_\mathrm{PS}\f$ Slow regulator proportional gain
        Kis,      ///< \f$K_\mathrm{IS}\f$ Slow regulator integral gain
        Vrmax,    ///< \f$V_R^{\max}\f$ Maximum slow regulator output
        Vrmin,    ///< \f$V_R^{\min}\f$ Minimum slow regulator output
        Vdbd1,    ///< \f$D_1\f$ Voltage deadband
        PLLdelay, ///< \f$T_\mathrm{PLL}\f$ PLL recovery delay
        Eps,      ///< \f$\Delta Q\f$ Increase of the slow regulator band
        Bscs,     ///< \f$Q_\mathrm{cs}\f$ Capacitive end of the slow regulator band
        Bsis,     ///< \f$Q_\mathrm{is}\f$ Inductive end of the slow regulator band
        Vrefmin,  ///< \f$V_\mathrm{ref}^{\min}\f$ Minimum reference
        Vrefmax,  ///< \f$V_\mathrm{ref}^{\max}\f$ Maximum reference
      };

      /// Buses for the SVSMO1 converter model.
      enum class Svsmo1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the SVSMO1 converter model.
      enum class Svsmo1SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional auxiliary voltage signal signal ID
      };

      /// Signal outputs for the SVSMO1 converter model.
      enum class Svsmo1SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Svsmo1MonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
        b,  ///< Susceptance (component base)
      };

      /// Initial values for the SVSMO1 converter model.
      enum class Svsmo1InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        vs,         ///< Auxiliary voltage signal
        vref,       ///< Voltage-control reference
      };

      /**
       * @brief Model data for SVSMO1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Svsmo1
       */
      template <typename real_type, typename index_type>
      using Svsmo1Data =
          ComponentData<real_type,
                        index_type,
                        Svsmo1Parameters,
                        Svsmo1Buses,
                        Svsmo1SignalInputs,
                        Svsmo1SignalOutputs,
                        Svsmo1MonitorableVariables,
                        Svsmo1InitialValues>;

      /// Type of the manifest of the SVSMO1 data
      using Svsmo1Manifest = ComponentManifest<Svsmo1Parameters,
                                               Svsmo1Buses,
                                               Svsmo1SignalInputs,
                                               Svsmo1SignalOutputs,
                                               Svsmo1MonitorableVariables,
                                               Svsmo1InitialValues>;

      /// Units, symbols and descriptions of the SVSMO1 data
      inline constexpr Svsmo1Manifest SVSMO1_MANIFEST{
          .class_name     = "Svsmo1",
          .description    = "WECC generic static var system model with a thyristor-controlled reactor",
          .parameters     = {{
              {Svsmo1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Svsmo1Parameters::UVSBmax, "p.u.", "B_\\mathrm{UV}^{\\max}", "Maximum susceptance during the undervoltage strategy"},
              {Svsmo1Parameters::UV1, "p.u.", "V_\\mathrm{UV1}", "Undervoltage setpoint 1"},
              {Svsmo1Parameters::Flag1, "boolean", "s_\\mathrm{MSS}", "Mechanically switched shunt flag"},
              {Svsmo1Parameters::Flag2, "boolean", "s_\\mathrm{NL}", "Slope flag"},
              {Svsmo1Parameters::Xc1, "p.u.", "X_\\mathrm{C1}", "Linear slope, or slope above the upper breakpoint"},
              {Svsmo1Parameters::Xc2, "p.u.", "X_\\mathrm{C2}", "Slope between the breakpoints"},
              {Svsmo1Parameters::Xc3, "p.u.", "X_\\mathrm{C3}", "Slope below the lower breakpoint"},
              {Svsmo1Parameters::Vup, "p.u.", "V_\\mathrm{up}", "Upper voltage breakpoint of the slope"},
              {Svsmo1Parameters::Vlow, "p.u.", "V_\\mathrm{low}", "Lower voltage breakpoint of the slope"},
              {Svsmo1Parameters::Tc1, "s", "T_\\mathrm{C1}", "Voltage measurement lead time constant"},
              {Svsmo1Parameters::Tb1, "s", "T_\\mathrm{B1}", "Voltage measurement lag time constant"},
              {Svsmo1Parameters::Tc2, "s", "T_\\mathrm{C2}", "Transient gain reduction lead time constant"},
              {Svsmo1Parameters::Tb2, "s", "T_\\mathrm{B2}", "Transient gain reduction lag time constant"},
              {Svsmo1Parameters::Kpv, "p.u.", "K_\\mathrm{PV}", "Voltage regulator proportional gain"},
              {Svsmo1Parameters::Kiv, "p.u./s", "K_\\mathrm{IV}", "Voltage regulator integral gain"},
              {Svsmo1Parameters::Vemax, "p.u.", "V_e^{\\max}", "Maximum voltage error"},
              {Svsmo1Parameters::Vemin, "p.u.", "V_e^{\\min}", "Minimum voltage error"},
              {Svsmo1Parameters::T2, "s", "T_2", "Firing delay time constant"},
              {Svsmo1Parameters::Bmax, "p.u.", "B^{\\max}", "Continuous maximum capacitive susceptance"},
              {Svsmo1Parameters::Bmin, "p.u.", "B^{\\min}", "Continuous minimum inductive susceptance"},
              {Svsmo1Parameters::Tshrt, "s", "T_\\mathrm{shrt}", "Short-term rating time"},
              {Svsmo1Parameters::Kps, "p.u.", "K_\\mathrm{PS}", "Slow regulator proportional gain"},
              {Svsmo1Parameters::Kis, "p.u./s", "K_\\mathrm{IS}", "Slow regulator integral gain"},
              {Svsmo1Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum slow regulator output"},
              {Svsmo1Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum slow regulator output"},
              {Svsmo1Parameters::Vdbd1, "p.u.", "D_1", "Voltage deadband"},
              {Svsmo1Parameters::PLLdelay, "s", "T_\\mathrm{PLL}", "PLL recovery delay"},
              {Svsmo1Parameters::Eps, "Mvar", "\\Delta Q", "Increase of the slow regulator band"},
              {Svsmo1Parameters::Bscs, "Mvar", "Q_\\mathrm{cs}", "Capacitive end of the slow regulator band"},
              {Svsmo1Parameters::Bsis, "Mvar", "Q_\\mathrm{is}", "Inductive end of the slow regulator band"},
              {Svsmo1Parameters::Vrefmin, "p.u.", "V_\\mathrm{ref}^{\\min}", "Minimum reference"},
              {Svsmo1Parameters::Vrefmax, "p.u.", "V_\\mathrm{ref}^{\\max}", "Maximum reference"},
          }},
          .buses          = {{
              {Svsmo1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Svsmo1SignalInputs::vref, "Voltage-control reference"},
              {Svsmo1SignalInputs::vs, "Auxiliary voltage signal"},
          }},
          .outputs        = {{
              {Svsmo1SignalOutputs::ir, "Terminal current, real component"},
              {Svsmo1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Svsmo1SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Svsmo1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Svsmo1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Svsmo1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Svsmo1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Svsmo1MonitorableVariables::b, "p.u.", "Susceptance, component base"},
          }},
          .initial_values = {{
              {Svsmo1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Svsmo1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Svsmo1InitialValues::in_service, "boolean", "Initial service status"},
              {Svsmo1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Svsmo1InitialValues::vs, "p.u.", "Auxiliary voltage signal"},
              {Svsmo1InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(SVSMO1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
