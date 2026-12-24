/**
 * @file DgpvData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the DGPV converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the DGPV converter model.
      enum class DgpvParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Imax,   ///< \f$I^{\max}\f$ Apparent current limit
        Vt0,    ///< \f$V_{t0}\f$ Voltage below which all generation is cut out
        Vt1,    ///< \f$V_{t1}\f$ Voltage below which cut-out starts
        Vt2,    ///< \f$V_{t2}\f$ Voltage above which cut-out starts
        Vt3,    ///< \f$V_{t3}\f$ Voltage above which all generation is cut out
        Vrflag, ///< \f$r_V\f$ Fraction that reconnects after a voltage cut-out
        Ft0,    ///< \f$f_{t0}\f$ Frequency below which all generation is cut out
        Ft1,    ///< \f$f_{t1}\f$ Frequency below which cut-out starts
        Ft2,    ///< \f$f_{t2}\f$ Frequency above which cut-out starts
        Ft3,    ///< \f$f_{t3}\f$ Frequency above which all generation is cut out
        Frflag, ///< \f$r_f\f$ Fraction that reconnects after a frequency cut-out
      };

      /// Buses for the DGPV converter model.
      enum class DgpvBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the DGPV converter model.
      enum class DgpvSignalInputs : size_t
      {
        freq, ///< Optional bus frequency, absolute per unit signal ID
        pref, ///< Optional active-power reference signal ID
        qref, ///< Optional reactive-power reference signal ID
      };

      /// Signal outputs for the DGPV converter model.
      enum class DgpvSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class DgpvMonitorableVariables : size_t
      {
        ir,  ///< Terminal current, real component (system base)
        ii,  ///< Terminal current, imaginary component (system base)
        p,   ///< Active power into the bus (system base)
        q,   ///< Reactive power into the bus (system base)
        cut, ///< Connected fraction
      };

      /// Initial values for the DGPV converter model.
      enum class DgpvInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        freq,       ///< Bus frequency, absolute per unit
        pref,       ///< Active-power reference
        qref,       ///< Reactive-power reference
      };

      /**
       * @brief Model data for DGPV: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Dgpv
       */
      template <typename real_type, typename index_type>
      using DgpvData =
          ComponentData<real_type,
                        index_type,
                        DgpvParameters,
                        DgpvBuses,
                        DgpvSignalInputs,
                        DgpvSignalOutputs,
                        DgpvMonitorableVariables,
                        DgpvInitialValues>;

      /// Type of the manifest of the DGPV data
      using DgpvManifest = ComponentManifest<DgpvParameters,
                                             DgpvBuses,
                                             DgpvSignalInputs,
                                             DgpvSignalOutputs,
                                             DgpvMonitorableVariables,
                                             DgpvInitialValues>;

      /// Units, symbols and descriptions of the DGPV data
      inline constexpr DgpvManifest DGPV_MANIFEST{
          .class_name     = "Dgpv",
          .description    = "Distributed photovoltaic generation model without control states",
          .parameters     = {{
              {DgpvParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {DgpvParameters::Imax, "p.u.", "I^{\\max}", "Apparent current limit"},
              {DgpvParameters::Vt0, "p.u.", "V_{t0}", "Voltage below which all generation is cut out"},
              {DgpvParameters::Vt1, "p.u.", "V_{t1}", "Voltage below which cut-out starts"},
              {DgpvParameters::Vt2, "p.u.", "V_{t2}", "Voltage above which cut-out starts"},
              {DgpvParameters::Vt3, "p.u.", "V_{t3}", "Voltage above which all generation is cut out"},
              {DgpvParameters::Vrflag, "-", "r_V", "Fraction that reconnects after a voltage cut-out"},
              {DgpvParameters::Ft0, "p.u.", "f_{t0}", "Frequency below which all generation is cut out"},
              {DgpvParameters::Ft1, "p.u.", "f_{t1}", "Frequency below which cut-out starts"},
              {DgpvParameters::Ft2, "p.u.", "f_{t2}", "Frequency above which cut-out starts"},
              {DgpvParameters::Ft3, "p.u.", "f_{t3}", "Frequency above which all generation is cut out"},
              {DgpvParameters::Frflag, "-", "r_f", "Fraction that reconnects after a frequency cut-out"},
          }},
          .buses          = {{
              {DgpvBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {DgpvSignalInputs::freq, "Bus frequency, absolute per unit"},
              {DgpvSignalInputs::pref, "Active-power reference, system base"},
              {DgpvSignalInputs::qref, "Reactive-power reference, system base"},
          }},
          .outputs        = {{
              {DgpvSignalOutputs::ir, "Terminal current, real component"},
              {DgpvSignalOutputs::ii, "Terminal current, imaginary component"},
              {DgpvSignalOutputs::pbranch, "Active power into the bus"},
              {DgpvSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {DgpvMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {DgpvMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {DgpvMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {DgpvMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {DgpvMonitorableVariables::cut, "-", "Connected fraction"},
          }},
          .initial_values = {{
              {DgpvInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {DgpvInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {DgpvInitialValues::in_service, "boolean", "Initial service status"},
              {DgpvInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {DgpvInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {DgpvInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
              {DgpvInitialValues::pref, "p.u.", "Active-power reference"},
              {DgpvInitialValues::qref, "p.u.", "Reactive-power reference"},
          }},
      };

      static_assert(DGPV_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
