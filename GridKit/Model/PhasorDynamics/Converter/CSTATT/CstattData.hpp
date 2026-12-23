/**
 * @file CstattData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CSTATT converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the CSTATT converter model.
      enum class CstattParameters : size_t
      {
        mva,     ///< \f$S^\mathrm{base}\f$ Component power base
        T1,      ///< \f$T_1\f$ First lead time constant
        T2,      ///< \f$T_2\f$ Second lead time constant
        T3,      ///< \f$T_3\f$ First lag time constant
        T4,      ///< \f$T_4\f$ Second lag time constant
        K,       ///< \f$K\f$ Integrator gain
        DROOP,   ///< \f$D\f$ Current droop
        Vmax,    ///< \f$V^{\max}\f$ Maximum lead-lag output
        Vmin,    ///< \f$V^{\min}\f$ Minimum lead-lag output
        ICMAX,   ///< \f$I_C^{\max}\f$ Maximum capacitive current
        ILMAX,   ///< \f$I_L^{\max}\f$ Maximum inductive current
        VCutOff, ///< \f$V_\mathrm{cut}\f$ Voltage below which the current limits decrease
        Elimit,  ///< \f$E^{\lim}\f$ Maximum internal voltage
        Xt,      ///< \f$X_t\f$ Internal (transformer) reactance
      };

      /// Buses for the CSTATT converter model.
      enum class CstattBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the CSTATT converter model.
      enum class CstattSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional auxiliary voltage signal signal ID
      };

      /// Signal outputs for the CSTATT converter model.
      enum class CstattSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class CstattMonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
        e,  ///< Internal voltage
      };

      /// Initial values for the CSTATT converter model.
      enum class CstattInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        vs,         ///< Auxiliary voltage signal
        vref,       ///< Voltage-control reference
      };

      /**
       * @brief Model data for CSTATT: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Cstatt
       */
      template <typename real_type, typename index_type>
      using CstattData =
          ComponentData<real_type,
                        index_type,
                        CstattParameters,
                        CstattBuses,
                        CstattSignalInputs,
                        CstattSignalOutputs,
                        CstattMonitorableVariables,
                        CstattInitialValues>;

      /// Type of the manifest of the CSTATT data
      using CstattManifest = ComponentManifest<CstattParameters,
                                               CstattBuses,
                                               CstattSignalInputs,
                                               CstattSignalOutputs,
                                               CstattMonitorableVariables,
                                               CstattInitialValues>;

      /// Units, symbols and descriptions of the CSTATT data
      inline constexpr CstattManifest CSTATT_MANIFEST{
          .class_name     = "Cstatt",
          .description    = "Static condenser (STATCOM) model",
          .parameters     = {{
              {CstattParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {CstattParameters::T1, "s", "T_1", "First lead time constant"},
              {CstattParameters::T2, "s", "T_2", "Second lead time constant"},
              {CstattParameters::T3, "s", "T_3", "First lag time constant"},
              {CstattParameters::T4, "s", "T_4", "Second lag time constant"},
              {CstattParameters::K, "p.u./s", "K", "Integrator gain"},
              {CstattParameters::DROOP, "p.u.", "D", "Current droop"},
              {CstattParameters::Vmax, "p.u.", "V^{\\max}", "Maximum lead-lag output"},
              {CstattParameters::Vmin, "p.u.", "V^{\\min}", "Minimum lead-lag output"},
              {CstattParameters::ICMAX, "p.u.", "I_C^{\\max}", "Maximum capacitive current"},
              {CstattParameters::ILMAX, "p.u.", "I_L^{\\max}", "Maximum inductive current"},
              {CstattParameters::VCutOff, "p.u.", "V_\\mathrm{cut}", "Voltage below which the current limits decrease"},
              {CstattParameters::Elimit, "p.u.", "E^{\\lim}", "Maximum internal voltage"},
              {CstattParameters::Xt, "p.u.", "X_t", "Internal (transformer) reactance"},
          }},
          .buses          = {{
              {CstattBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {CstattSignalInputs::vref, "Voltage-control reference"},
              {CstattSignalInputs::vs, "Auxiliary voltage signal"},
          }},
          .outputs        = {{
              {CstattSignalOutputs::ir, "Terminal current, real component"},
              {CstattSignalOutputs::ii, "Terminal current, imaginary component"},
              {CstattSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {CstattMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {CstattMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {CstattMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {CstattMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {CstattMonitorableVariables::e, "p.u.", "Internal voltage"},
          }},
          .initial_values = {{
              {CstattInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {CstattInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {CstattInitialValues::in_service, "boolean", "Initial service status"},
              {CstattInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {CstattInitialValues::vs, "p.u.", "Auxiliary voltage signal"},
              {CstattInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(CSTATT_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
