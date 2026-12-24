/**
 * @file VwsccData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the VWSCC converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the VWSCC converter model.
      enum class VwsccParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Ts1,    ///< \f$T_{s1}\f$ Voltage transducer lag time constant
        Vemax,  ///< \f$V_e^{\max}\f$ Maximum error signal
        Ts2,    ///< \f$T_{s2}\f$ First regulator lead time constant
        Ts3,    ///< \f$T_{s3}\f$ First regulator lag time constant
        a,      ///< \f$a\f$ First regulator lead gain
        b,      ///< \f$b\f$ First regulator lag gain
        Ts4,    ///< \f$T_{s4}\f$ Second regulator lead time constant
        Ts5,    ///< \f$T_{s5}\f$ Second regulator lag time constant
        Ksvs,   ///< \f$K_\mathrm{SVS}\f$ Regulator gain
        Ksd,    ///< \f$K_\mathrm{SD}\f$ Discontinuous control gain
        Bmax,   ///< \f$B^{\max}\f$ Maximum susceptance
        Bpmax,  ///< \f$B_p^{\max}\f$ Maximum controlled susceptance
        Bpmin,  ///< \f$B_p^{\min}\f$ Minimum controlled susceptance
        Bmin,   ///< \f$B^{\min}\f$ Minimum susceptance
        Ts6,    ///< \f$T_{s6}\f$ Firing control time constant
        Dv,     ///< \f$D_V\f$ Fast override threshold
        Xc,     ///< \f$X_C\f$ Line drop compensating reactance
        Tc,     ///< \f$T_C\f$ Voltage transducer lead time constant
        Tdelay, ///< \f$T_\mathrm{d}\f$ Controller delay
      };

      /// Buses for the VWSCC converter model.
      enum class VwsccBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the VWSCC converter model.
      enum class VwsccSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional auxiliary voltage signal signal ID
      };

      /// Signal outputs for the VWSCC converter model.
      enum class VwsccSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class VwsccMonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
        b,  ///< Controlled susceptance (component base)
      };

      /// Initial values for the VWSCC converter model.
      enum class VwsccInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        vs,         ///< Auxiliary voltage signal
        vref,       ///< Voltage-control reference
      };

      /**
       * @brief Model data for VWSCC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Vwscc
       */
      template <typename real_type, typename index_type>
      using VwsccData =
          ComponentData<real_type,
                        index_type,
                        VwsccParameters,
                        VwsccBuses,
                        VwsccSignalInputs,
                        VwsccSignalOutputs,
                        VwsccMonitorableVariables,
                        VwsccInitialValues>;

      /// Type of the manifest of the VWSCC data
      using VwsccManifest = ComponentManifest<VwsccParameters,
                                              VwsccBuses,
                                              VwsccSignalInputs,
                                              VwsccSignalOutputs,
                                              VwsccMonitorableVariables,
                                              VwsccInitialValues>;

      /// Units, symbols and descriptions of the VWSCC data
      inline constexpr VwsccManifest VWSCC_MANIFEST{
          .class_name     = "Vwscc",
          .description    = "WSCC static var device model",
          .parameters     = {{
              {VwsccParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {VwsccParameters::Ts1, "s", "T_{s1}", "Voltage transducer lag time constant"},
              {VwsccParameters::Vemax, "p.u.", "V_e^{\\max}", "Maximum error signal"},
              {VwsccParameters::Ts2, "s", "T_{s2}", "First regulator lead time constant"},
              {VwsccParameters::Ts3, "s", "T_{s3}", "First regulator lag time constant"},
              {VwsccParameters::a, "-", "a", "First regulator lead gain"},
              {VwsccParameters::b, "-", "b", "First regulator lag gain"},
              {VwsccParameters::Ts4, "s", "T_{s4}", "Second regulator lead time constant"},
              {VwsccParameters::Ts5, "s", "T_{s5}", "Second regulator lag time constant"},
              {VwsccParameters::Ksvs, "p.u.", "K_\\mathrm{SVS}", "Regulator gain"},
              {VwsccParameters::Ksd, "p.u.", "K_\\mathrm{SD}", "Discontinuous control gain"},
              {VwsccParameters::Bmax, "p.u.", "B^{\\max}", "Maximum susceptance"},
              {VwsccParameters::Bpmax, "p.u.", "B_p^{\\max}", "Maximum controlled susceptance"},
              {VwsccParameters::Bpmin, "p.u.", "B_p^{\\min}", "Minimum controlled susceptance"},
              {VwsccParameters::Bmin, "p.u.", "B^{\\min}", "Minimum susceptance"},
              {VwsccParameters::Ts6, "s", "T_{s6}", "Firing control time constant"},
              {VwsccParameters::Dv, "p.u.", "D_V", "Fast override threshold"},
              {VwsccParameters::Xc, "p.u.", "X_C", "Line drop compensating reactance"},
              {VwsccParameters::Tc, "s", "T_C", "Voltage transducer lead time constant"},
              {VwsccParameters::Tdelay, "s", "T_\\mathrm{d}", "Controller delay"},
          }},
          .buses          = {{
              {VwsccBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {VwsccSignalInputs::vref, "Voltage-control reference"},
              {VwsccSignalInputs::vs, "Auxiliary voltage signal"},
          }},
          .outputs        = {{
              {VwsccSignalOutputs::ir, "Terminal current, real component"},
              {VwsccSignalOutputs::ii, "Terminal current, imaginary component"},
              {VwsccSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {VwsccMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {VwsccMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {VwsccMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {VwsccMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {VwsccMonitorableVariables::b, "p.u.", "Controlled susceptance, component base"},
          }},
          .initial_values = {{
              {VwsccInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {VwsccInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {VwsccInitialValues::in_service, "boolean", "Initial service status"},
              {VwsccInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {VwsccInitialValues::vs, "p.u.", "Auxiliary voltage signal"},
              {VwsccInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(VWSCC_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
