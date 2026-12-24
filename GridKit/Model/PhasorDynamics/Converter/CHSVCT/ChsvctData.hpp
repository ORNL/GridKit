/**
 * @file ChsvctData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CHSVCT converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the CHSVCT converter model.
      enum class ChsvctParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Switch, ///< \f$s_M\f$ Supplemental modulation flag
        Xc,     ///< \f$X_C\f$ Slope
        V1,     ///< \f$V_1\f$ Voltage clamp initiation voltage
        V2,     ///< \f$V_2\f$ Voltage clamp release voltage
        Td2,    ///< \f$T_\mathrm{d2}\f$ Voltage clamp release delay
        T1,     ///< \f$T_1\f$ First voltage stabilization lead time constant
        T2,     ///< \f$T_2\f$ First voltage stabilization lag time constant
        T3,     ///< \f$T_3\f$ Second voltage stabilization lead time constant
        T4,     ///< \f$T_4\f$ Second voltage stabilization lag time constant
        K,      ///< \f$K\f$ Voltage regulator integral gain
        Bfmax,  ///< \f$B_f^{\max}\f$ Maximum regulator output
        Bfmin,  ///< \f$B_f^{\min}\f$ Minimum regulator output
        Td1,    ///< \f$T_\mathrm{d1}\f$ Firing delay
        Bmax,   ///< \f$B^{\max}\f$ Maximum susceptance
        Bmin,   ///< \f$B^{\min}\f$ Minimum susceptance
        Km,     ///< \f$K_M\f$ Supplemental modulation derivative gain
        Tw,     ///< \f$T_w\f$ Supplemental modulation derivative time constant
        Td3,    ///< \f$T_\mathrm{d3}\f$ Supplemental modulation measurement delay
        Tm1,    ///< \f$T_\mathrm{m1}\f$ First supplemental modulation lead time constant
        Tm2,    ///< \f$T_\mathrm{m2}\f$ First supplemental modulation lag time constant
        Tm3,    ///< \f$T_\mathrm{m3}\f$ Second supplemental modulation lead time constant
        Tm4,    ///< \f$T_\mathrm{m4}\f$ Second supplemental modulation lag time constant
        Vsmax,  ///< \f$V_s^{\max}\f$ Maximum supplemental modulation output
        Vsmin,  ///< \f$V_s^{\min}\f$ Minimum supplemental modulation output
      };

      /// Buses for the CHSVCT converter model.
      enum class ChsvctBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the CHSVCT converter model.
      enum class ChsvctSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        ismf, ///< Optional current of the monitored branch, not converted from system base signal ID
      };

      /// Signal outputs for the CHSVCT converter model.
      enum class ChsvctSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class ChsvctMonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
        b,  ///< Susceptance (component base)
      };

      /// Initial values for the CHSVCT converter model.
      enum class ChsvctInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        ismf,       ///< Current of the monitored branch, not converted from system base
        vref,       ///< Voltage-control reference
      };

      /**
       * @brief Model data for CHSVCT: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Chsvct
       */
      template <typename real_type, typename index_type>
      using ChsvctData =
          ComponentData<real_type,
                        index_type,
                        ChsvctParameters,
                        ChsvctBuses,
                        ChsvctSignalInputs,
                        ChsvctSignalOutputs,
                        ChsvctMonitorableVariables,
                        ChsvctInitialValues>;

      /// Type of the manifest of the CHSVCT data
      using ChsvctManifest = ComponentManifest<ChsvctParameters,
                                               ChsvctBuses,
                                               ChsvctSignalInputs,
                                               ChsvctSignalOutputs,
                                               ChsvctMonitorableVariables,
                                               ChsvctInitialValues>;

      /// Units, symbols and descriptions of the CHSVCT data
      inline constexpr ChsvctManifest CHSVCT_MANIFEST{
          .class_name     = "Chsvct",
          .description    = "Static var system model with integral voltage control and supplemental modulation",
          .parameters     = {{
              {ChsvctParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {ChsvctParameters::Switch, "boolean", "s_M", "Supplemental modulation flag"},
              {ChsvctParameters::Xc, "p.u.", "X_C", "Slope"},
              {ChsvctParameters::V1, "p.u.", "V_1", "Voltage clamp initiation voltage"},
              {ChsvctParameters::V2, "p.u.", "V_2", "Voltage clamp release voltage"},
              {ChsvctParameters::Td2, "s", "T_\\mathrm{d2}", "Voltage clamp release delay"},
              {ChsvctParameters::T1, "s", "T_1", "First voltage stabilization lead time constant"},
              {ChsvctParameters::T2, "s", "T_2", "First voltage stabilization lag time constant"},
              {ChsvctParameters::T3, "s", "T_3", "Second voltage stabilization lead time constant"},
              {ChsvctParameters::T4, "s", "T_4", "Second voltage stabilization lag time constant"},
              {ChsvctParameters::K, "p.u./s", "K", "Voltage regulator integral gain"},
              {ChsvctParameters::Bfmax, "p.u.", "B_f^{\\max}", "Maximum regulator output"},
              {ChsvctParameters::Bfmin, "p.u.", "B_f^{\\min}", "Minimum regulator output"},
              {ChsvctParameters::Td1, "s", "T_\\mathrm{d1}", "Firing delay"},
              {ChsvctParameters::Bmax, "p.u.", "B^{\\max}", "Maximum susceptance"},
              {ChsvctParameters::Bmin, "p.u.", "B^{\\min}", "Minimum susceptance"},
              {ChsvctParameters::Km, "s", "K_M", "Supplemental modulation derivative gain"},
              {ChsvctParameters::Tw, "s", "T_w", "Supplemental modulation derivative time constant"},
              {ChsvctParameters::Td3, "s", "T_\\mathrm{d3}", "Supplemental modulation measurement delay"},
              {ChsvctParameters::Tm1, "s", "T_\\mathrm{m1}", "First supplemental modulation lead time constant"},
              {ChsvctParameters::Tm2, "s", "T_\\mathrm{m2}", "First supplemental modulation lag time constant"},
              {ChsvctParameters::Tm3, "s", "T_\\mathrm{m3}", "Second supplemental modulation lead time constant"},
              {ChsvctParameters::Tm4, "s", "T_\\mathrm{m4}", "Second supplemental modulation lag time constant"},
              {ChsvctParameters::Vsmax, "p.u.", "V_s^{\\max}", "Maximum supplemental modulation output"},
              {ChsvctParameters::Vsmin, "p.u.", "V_s^{\\min}", "Minimum supplemental modulation output"},
          }},
          .buses          = {{
              {ChsvctBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {ChsvctSignalInputs::vref, "Voltage-control reference"},
              {ChsvctSignalInputs::ismf, "Current of the monitored branch, not converted from system base"},
          }},
          .outputs        = {{
              {ChsvctSignalOutputs::ir, "Terminal current, real component"},
              {ChsvctSignalOutputs::ii, "Terminal current, imaginary component"},
              {ChsvctSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {ChsvctMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {ChsvctMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {ChsvctMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {ChsvctMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {ChsvctMonitorableVariables::b, "p.u.", "Susceptance, component base"},
          }},
          .initial_values = {{
              {ChsvctInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {ChsvctInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {ChsvctInitialValues::in_service, "boolean", "Initial service status"},
              {ChsvctInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {ChsvctInitialValues::ismf, "p.u.", "Current of the monitored branch, not converted from system base"},
              {ChsvctInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(CHSVCT_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
