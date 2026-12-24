/**
 * @file StconData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the STCON converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the STCON converter model.
      enum class StconParameters : size_t
      {
        mva,     ///< \f$S^\mathrm{base}\f$ Component power base
        R,       ///< \f$R\f$ Current droop
        Tf,      ///< \f$T_f\f$ Voltage and current transducer time constant
        Kp,      ///< \f$K_P\f$ Proportional gain
        Ki,      ///< \f$K_I\f$ Integral gain
        Xt,      ///< \f$X_t\f$ Internal (transformer) reactance
        Vmin,    ///< \f$V^{\min}\f$ Minimum inverter voltage
        Vmax,    ///< \f$V^{\max}\f$ Maximum inverter voltage
        Kil,     ///< \f$K_\mathrm{IL}\f$ Current limiter gain
        Imax,    ///< \f$I^{\max}\f$ Current limit
        Kqi,     ///< \f$K_\mathrm{QI}\f$ Reactive-power control gain
        Imxeps,  ///< \f$\Delta I\f$ Current margin for the release of the limiter
        vthresh, ///< \f$V_\mathrm{th}\f$ Voltage above which the inverter limits return to their settings
      };

      /// Buses for the STCON converter model.
      enum class StconBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the STCON converter model.
      enum class StconSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional auxiliary voltage signal signal ID
        qref, ///< Optional reactive-power reference signal ID
      };

      /// Signal outputs for the STCON converter model.
      enum class StconSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class StconMonitorableVariables : size_t
      {
        ir,   ///< Terminal current, real component (system base)
        ii,   ///< Terminal current, imaginary component (system base)
        p,    ///< Active power into the bus (system base)
        q,    ///< Reactive power into the bus (system base)
        vint, ///< Inverter voltage
        iq,   ///< Reactive current (component base)
      };

      /// Initial values for the STCON converter model.
      enum class StconInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        vs,         ///< Auxiliary voltage signal
        vref,       ///< Voltage-control reference
        qref,       ///< Reactive-power reference
      };

      /**
       * @brief Model data for STCON: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Stcon
       */
      template <typename real_type, typename index_type>
      using StconData =
          ComponentData<real_type,
                        index_type,
                        StconParameters,
                        StconBuses,
                        StconSignalInputs,
                        StconSignalOutputs,
                        StconMonitorableVariables,
                        StconInitialValues>;

      /// Type of the manifest of the STCON data
      using StconManifest = ComponentManifest<StconParameters,
                                              StconBuses,
                                              StconSignalInputs,
                                              StconSignalOutputs,
                                              StconMonitorableVariables,
                                              StconInitialValues>;

      /// Units, symbols and descriptions of the STCON data
      inline constexpr StconManifest STCON_MANIFEST{
          .class_name     = "Stcon",
          .description    = "Static synchronous condenser (STATCOM) model",
          .parameters     = {{
              {StconParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {StconParameters::R, "p.u.", "R", "Current droop"},
              {StconParameters::Tf, "s", "T_f", "Voltage and current transducer time constant"},
              {StconParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {StconParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {StconParameters::Xt, "p.u.", "X_t", "Internal (transformer) reactance"},
              {StconParameters::Vmin, "p.u.", "V^{\\min}", "Minimum inverter voltage"},
              {StconParameters::Vmax, "p.u.", "V^{\\max}", "Maximum inverter voltage"},
              {StconParameters::Kil, "1/s", "K_\\mathrm{IL}", "Current limiter gain"},
              {StconParameters::Imax, "p.u.", "I^{\\max}", "Current limit"},
              {StconParameters::Kqi, "p.u./s", "K_\\mathrm{QI}", "Reactive-power control gain"},
              {StconParameters::Imxeps, "p.u.", "\\Delta I", "Current margin for the release of the limiter"},
              {StconParameters::vthresh, "p.u.", "V_\\mathrm{th}", "Voltage above which the inverter limits return to their settings"},
          }},
          .buses          = {{
              {StconBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {StconSignalInputs::vref, "Voltage-control reference"},
              {StconSignalInputs::vs, "Auxiliary voltage signal"},
              {StconSignalInputs::qref, "Reactive-power reference, system base"},
          }},
          .outputs        = {{
              {StconSignalOutputs::ir, "Terminal current, real component"},
              {StconSignalOutputs::ii, "Terminal current, imaginary component"},
              {StconSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {StconMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {StconMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {StconMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {StconMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {StconMonitorableVariables::vint, "p.u.", "Inverter voltage"},
              {StconMonitorableVariables::iq, "p.u.", "Reactive current, component base"},
          }},
          .initial_values = {{
              {StconInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {StconInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {StconInitialValues::in_service, "boolean", "Initial service status"},
              {StconInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {StconInitialValues::vs, "p.u.", "Auxiliary voltage signal"},
              {StconInitialValues::vref, "p.u.", "Voltage-control reference"},
              {StconInitialValues::qref, "p.u.", "Reactive-power reference"},
          }},
      };

      static_assert(STCON_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
