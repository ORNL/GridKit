/**
 * @file SvcwscData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the SVCWSC converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the SVCWSC converter model.
      enum class SvcwscParameters : size_t
      {
        mva,     ///< \f$S^\mathrm{base}\f$ Component power base
        Ts1,     ///< \f$T_{s1}\f$ Voltage transducer lag time constant
        Vemax,   ///< \f$V_e^{\max}\f$ Maximum error signal
        Vemin,   ///< \f$V_e^{\min}\f$ Minimum error signal
        Ts2,     ///< \f$T_{s2}\f$ First regulator lead time constant
        Ts3,     ///< \f$T_{s3}\f$ First regulator lag time constant
        Ts4,     ///< \f$T_{s4}\f$ Second regulator lead time constant
        Ts5,     ///< \f$T_{s5}\f$ Second regulator lag time constant
        Ksvs,    ///< \f$K_\mathrm{SVS}\f$ Regulator gain
        Ksd,     ///< \f$K_\mathrm{SD}\f$ Discontinuous control gain
        Bmax,    ///< \f$B^{\max}\f$ Maximum susceptance
        Bpmax,   ///< \f$B_p^{\max}\f$ Maximum controlled susceptance
        Bpmin,   ///< \f$B_p^{\min}\f$ Minimum controlled susceptance
        Bmin,    ///< \f$B^{\min}\f$ Minimum susceptance
        Ts6,     ///< \f$T_{s6}\f$ Firing control time constant
        Dv,      ///< \f$D_V\f$ Fast override threshold
        V1max,   ///< \f$V_1^{\max}\f$ Maximum first regulator output
        V1min,   ///< \f$V_1^{\min}\f$ Minimum first regulator output
        V2max,   ///< \f$V_2^{\max}\f$ Maximum second regulator output
        V2min,   ///< \f$V_2^{\min}\f$ Minimum second regulator output
        Xc,      ///< \f$X_C\f$ Line drop compensating reactance
        Tc,      ///< \f$T_C\f$ Voltage transducer lead time constant
        Bshunt,  ///< \f$B_\mathrm{sh}\f$ Switched shunt susceptance
        Bias,    ///< \f$B_\mathrm{bias}\f$ Constant shunt susceptance
        Ks1,     ///< \f$K_{s1}\f$ First stabilizer input gain
        Ts7,     ///< \f$T_{s7}\f$ First stabilizer input lag time constant
        Ts8,     ///< \f$T_{s8}\f$ First stabilizer lead time constant
        Ts9,     ///< \f$T_{s9}\f$ First stabilizer lag time constant
        Ts13,    ///< \f$T_{s13}\f$ Washout numerator time constant
        Ts14,    ///< \f$T_{s14}\f$ Washout denominator time constant
        Ks3,     ///< \f$K_{s3}\f$ Stabilizer output gain
        Vscsmax, ///< \f$V_\mathrm{scs}^{\max}\f$ Maximum stabilizer output
        Ks2,     ///< \f$K_{s2}\f$ Second stabilizer input gain
        Ts10,    ///< \f$T_{s10}\f$ Second stabilizer input lag time constant
        Ts11,    ///< \f$T_{s11}\f$ Second stabilizer lead time constant
        Ts12,    ///< \f$T_{s12}\f$ Second stabilizer lag time constant
        b,       ///< \f$b\f$ Regulator selector
        V1vcl,   ///< \f$V_{1\mathrm{vcl}}\f$ Voltage clamp initiation voltage
        V2vcl,   ///< \f$V_{2\mathrm{vcl}}\f$ Voltage clamp release voltage
        Tdvcl,   ///< \f$T_\mathrm{dvcl}\f$ Voltage clamp release time
      };

      /// Buses for the SVCWSC converter model.
      enum class SvcwscBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the SVCWSC converter model.
      enum class SvcwscSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional external stabilizer signal signal ID
        vsi1, ///< Optional first stabilizer input signal ID
        vsi2, ///< Optional second stabilizer input signal ID
      };

      /// Signal outputs for the SVCWSC converter model.
      enum class SvcwscSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class SvcwscMonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
        b,  ///< Controlled susceptance (component base)
      };

      /// Initial values for the SVCWSC converter model.
      enum class SvcwscInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        vs,         ///< External stabilizer signal
        vsi1,       ///< First stabilizer input
        vsi2,       ///< Second stabilizer input
        vref,       ///< Voltage-control reference
      };

      /**
       * @brief Model data for SVCWSC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Svcwsc
       */
      template <typename real_type, typename index_type>
      using SvcwscData =
          ComponentData<real_type,
                        index_type,
                        SvcwscParameters,
                        SvcwscBuses,
                        SvcwscSignalInputs,
                        SvcwscSignalOutputs,
                        SvcwscMonitorableVariables,
                        SvcwscInitialValues>;

      /// Type of the manifest of the SVCWSC data
      using SvcwscManifest = ComponentManifest<SvcwscParameters,
                                               SvcwscBuses,
                                               SvcwscSignalInputs,
                                               SvcwscSignalOutputs,
                                               SvcwscMonitorableVariables,
                                               SvcwscInitialValues>;

      /// Units, symbols and descriptions of the SVCWSC data
      inline constexpr SvcwscManifest SVCWSC_MANIFEST{
          .class_name     = "Svcwsc",
          .description    = "WSCC static var compensator model",
          .parameters     = {{
              {SvcwscParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {SvcwscParameters::Ts1, "s", "T_{s1}", "Voltage transducer lag time constant"},
              {SvcwscParameters::Vemax, "p.u.", "V_e^{\\max}", "Maximum error signal"},
              {SvcwscParameters::Vemin, "p.u.", "V_e^{\\min}", "Minimum error signal"},
              {SvcwscParameters::Ts2, "s", "T_{s2}", "First regulator lead time constant"},
              {SvcwscParameters::Ts3, "s", "T_{s3}", "First regulator lag time constant"},
              {SvcwscParameters::Ts4, "s", "T_{s4}", "Second regulator lead time constant"},
              {SvcwscParameters::Ts5, "s", "T_{s5}", "Second regulator lag time constant"},
              {SvcwscParameters::Ksvs, "p.u.", "K_\\mathrm{SVS}", "Regulator gain"},
              {SvcwscParameters::Ksd, "p.u.", "K_\\mathrm{SD}", "Discontinuous control gain"},
              {SvcwscParameters::Bmax, "p.u.", "B^{\\max}", "Maximum susceptance"},
              {SvcwscParameters::Bpmax, "p.u.", "B_p^{\\max}", "Maximum controlled susceptance"},
              {SvcwscParameters::Bpmin, "p.u.", "B_p^{\\min}", "Minimum controlled susceptance"},
              {SvcwscParameters::Bmin, "p.u.", "B^{\\min}", "Minimum susceptance"},
              {SvcwscParameters::Ts6, "s", "T_{s6}", "Firing control time constant"},
              {SvcwscParameters::Dv, "p.u.", "D_V", "Fast override threshold"},
              {SvcwscParameters::V1max, "p.u.", "V_1^{\\max}", "Maximum first regulator output"},
              {SvcwscParameters::V1min, "p.u.", "V_1^{\\min}", "Minimum first regulator output"},
              {SvcwscParameters::V2max, "p.u.", "V_2^{\\max}", "Maximum second regulator output"},
              {SvcwscParameters::V2min, "p.u.", "V_2^{\\min}", "Minimum second regulator output"},
              {SvcwscParameters::Xc, "p.u.", "X_C", "Line drop compensating reactance"},
              {SvcwscParameters::Tc, "s", "T_C", "Voltage transducer lead time constant"},
              {SvcwscParameters::Bshunt, "p.u.", "B_\\mathrm{sh}", "Switched shunt susceptance"},
              {SvcwscParameters::Bias, "p.u.", "B_\\mathrm{bias}", "Constant shunt susceptance"},
              {SvcwscParameters::Ks1, "p.u.", "K_{s1}", "First stabilizer input gain"},
              {SvcwscParameters::Ts7, "s", "T_{s7}", "First stabilizer input lag time constant"},
              {SvcwscParameters::Ts8, "s", "T_{s8}", "First stabilizer lead time constant"},
              {SvcwscParameters::Ts9, "s", "T_{s9}", "First stabilizer lag time constant"},
              {SvcwscParameters::Ts13, "s", "T_{s13}", "Washout numerator time constant"},
              {SvcwscParameters::Ts14, "s", "T_{s14}", "Washout denominator time constant"},
              {SvcwscParameters::Ks3, "p.u.", "K_{s3}", "Stabilizer output gain"},
              {SvcwscParameters::Vscsmax, "p.u.", "V_\\mathrm{scs}^{\\max}", "Maximum stabilizer output"},
              {SvcwscParameters::Ks2, "p.u.", "K_{s2}", "Second stabilizer input gain"},
              {SvcwscParameters::Ts10, "s", "T_{s10}", "Second stabilizer input lag time constant"},
              {SvcwscParameters::Ts11, "s", "T_{s11}", "Second stabilizer lead time constant"},
              {SvcwscParameters::Ts12, "s", "T_{s12}", "Second stabilizer lag time constant"},
              {SvcwscParameters::b, "integer", "b", "Regulator selector"},
              {SvcwscParameters::V1vcl, "p.u.", "V_{1\\mathrm{vcl}}", "Voltage clamp initiation voltage"},
              {SvcwscParameters::V2vcl, "p.u.", "V_{2\\mathrm{vcl}}", "Voltage clamp release voltage"},
              {SvcwscParameters::Tdvcl, "s", "T_\\mathrm{dvcl}", "Voltage clamp release time"},
          }},
          .buses          = {{
              {SvcwscBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {SvcwscSignalInputs::vref, "Voltage-control reference"},
              {SvcwscSignalInputs::vs, "External stabilizer signal"},
              {SvcwscSignalInputs::vsi1, "First stabilizer input"},
              {SvcwscSignalInputs::vsi2, "Second stabilizer input"},
          }},
          .outputs        = {{
              {SvcwscSignalOutputs::ir, "Terminal current, real component"},
              {SvcwscSignalOutputs::ii, "Terminal current, imaginary component"},
              {SvcwscSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {SvcwscMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {SvcwscMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {SvcwscMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {SvcwscMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {SvcwscMonitorableVariables::b, "p.u.", "Controlled susceptance, component base"},
          }},
          .initial_values = {{
              {SvcwscInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {SvcwscInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {SvcwscInitialValues::in_service, "boolean", "Initial service status"},
              {SvcwscInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {SvcwscInitialValues::vs, "p.u.", "External stabilizer signal"},
              {SvcwscInitialValues::vsi1, "p.u.", "First stabilizer input"},
              {SvcwscInitialValues::vsi2, "p.u.", "Second stabilizer input"},
              {SvcwscInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(SVCWSC_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
