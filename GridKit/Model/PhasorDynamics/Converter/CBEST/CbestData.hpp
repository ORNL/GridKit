/**
 * @file CbestData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CBEST converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the CBEST converter model.
      enum class CbestParameters : size_t
      {
        mva,      ///< \f$S^\mathrm{base}\f$ Component power base
        Pmax,     ///< \f$P^{\max}\f$ Maximum active power
        OutEff,   ///< \f$\eta_\mathrm{out}\f$ Output efficiency
        InEff,    ///< \f$\eta_\mathrm{in}\f$ Input efficiency
        Iacmaxpu, ///< \f$I_\mathrm{ac}^{\max}\f$ Maximum current
        Kavr,     ///< \f$K_\mathrm{AVR}\f$ Regulator gain
        T1,       ///< \f$T_1\f$ First lead time constant
        T2,       ///< \f$T_2\f$ Second lead time constant
        T3,       ///< \f$T_3\f$ First lag time constant
        T4,       ///< \f$T_4\f$ Second lag time constant
        Vmax,     ///< \f$V^{\max}\f$ Maximum lead-lag output
        Vmin,     ///< \f$V^{\min}\f$ Minimum lead-lag output
        Droop,    ///< \f$D\f$ Current droop
      };

      /// Buses for the CBEST converter model.
      enum class CbestBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the CBEST converter model.
      enum class CbestSignalInputs : size_t
      {
        pref, ///< Optional active-power reference signal ID
        paux, ///< Optional auxiliary power input signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional auxiliary voltage signal signal ID
      };

      /// Signal outputs for the CBEST converter model.
      enum class CbestSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class CbestMonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
        e,  ///< Net energy taken from the battery (system base)
      };

      /// Initial values for the CBEST converter model.
      enum class CbestInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        paux,       ///< Auxiliary power input
        vs,         ///< Auxiliary voltage signal
        pref,       ///< Active-power reference
        vref,       ///< Voltage-control reference
      };

      /**
       * @brief Model data for CBEST: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Cbest
       */
      template <typename real_type, typename index_type>
      using CbestData =
          ComponentData<real_type,
                        index_type,
                        CbestParameters,
                        CbestBuses,
                        CbestSignalInputs,
                        CbestSignalOutputs,
                        CbestMonitorableVariables,
                        CbestInitialValues>;

      /// Type of the manifest of the CBEST data
      using CbestManifest = ComponentManifest<CbestParameters,
                                              CbestBuses,
                                              CbestSignalInputs,
                                              CbestSignalOutputs,
                                              CbestMonitorableVariables,
                                              CbestInitialValues>;

      /// Units, symbols and descriptions of the CBEST data
      inline constexpr CbestManifest CBEST_MANIFEST{
          .class_name     = "Cbest",
          .description    = "EPRI battery energy storage model",
          .parameters     = {{
              {CbestParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {CbestParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active power"},
              {CbestParameters::OutEff, "-", "\\eta_\\mathrm{out}", "Output efficiency"},
              {CbestParameters::InEff, "-", "\\eta_\\mathrm{in}", "Input efficiency"},
              {CbestParameters::Iacmaxpu, "p.u.", "I_\\mathrm{ac}^{\\max}", "Maximum current"},
              {CbestParameters::Kavr, "p.u./s", "K_\\mathrm{AVR}", "Regulator gain"},
              {CbestParameters::T1, "s", "T_1", "First lead time constant"},
              {CbestParameters::T2, "s", "T_2", "Second lead time constant"},
              {CbestParameters::T3, "s", "T_3", "First lag time constant"},
              {CbestParameters::T4, "s", "T_4", "Second lag time constant"},
              {CbestParameters::Vmax, "p.u.", "V^{\\max}", "Maximum lead-lag output"},
              {CbestParameters::Vmin, "p.u.", "V^{\\min}", "Minimum lead-lag output"},
              {CbestParameters::Droop, "p.u.", "D", "Current droop"},
          }},
          .buses          = {{
              {CbestBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {CbestSignalInputs::pref, "Active-power reference, system base"},
              {CbestSignalInputs::paux, "Auxiliary power input, system base"},
              {CbestSignalInputs::vref, "Voltage-control reference"},
              {CbestSignalInputs::vs, "Auxiliary voltage signal"},
          }},
          .outputs        = {{
              {CbestSignalOutputs::ir, "Terminal current, real component"},
              {CbestSignalOutputs::ii, "Terminal current, imaginary component"},
              {CbestSignalOutputs::pbranch, "Active power into the bus"},
              {CbestSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {CbestMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {CbestMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {CbestMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {CbestMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {CbestMonitorableVariables::e, "p.u. s", "Net energy taken from the battery, system base"},
          }},
          .initial_values = {{
              {CbestInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {CbestInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {CbestInitialValues::in_service, "boolean", "Initial service status"},
              {CbestInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {CbestInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {CbestInitialValues::paux, "p.u.", "Auxiliary power input"},
              {CbestInitialValues::vs, "p.u.", "Auxiliary voltage signal"},
              {CbestInitialValues::pref, "p.u.", "Active-power reference"},
              {CbestInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(CBEST_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
