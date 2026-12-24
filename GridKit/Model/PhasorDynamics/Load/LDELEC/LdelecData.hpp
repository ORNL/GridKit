/**
 * @file LdelecData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LDELEC load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the LDELEC load model.
    enum class LdelecParameters : size_t
    {
      Vd1,   ///< \f$V_{d1}\f$ Voltage below which the load decreases
      Vd2,   ///< \f$V_{d2}\f$ Voltage below which the load is zero
      Frcel, ///< \f$F_\mathrm{rcel}\f$ Fraction of the load that restarts when the voltage recovers
      pfel,  ///< \f$p_\mathrm{fel}\f$ Power factor
    };

    /// Buses for the LDELEC load model.
    enum class LdelecBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the LDELEC load model.
    enum class LdelecSignalInputs : size_t
    {
    };

    /// Signal outputs for the LDELEC load model.
    enum class LdelecSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class LdelecMonitorableVariables : size_t
    {
      ir, ///< Terminal current, real component (system base)
      ii, ///< Terminal current, imaginary component (system base)
      p,  ///< Active power into the bus (system base)
      q,  ///< Reactive power into the bus (system base)
    };

    /// Initial values for the LDELEC load model.
    enum class LdelecInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
    };

    /**
     * @brief Model data for LDELEC: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Ldelec
     */
    template <typename real_type, typename index_type>
    using LdelecData =
        ComponentData<real_type,
                      index_type,
                      LdelecParameters,
                      LdelecBuses,
                      LdelecSignalInputs,
                      LdelecSignalOutputs,
                      LdelecMonitorableVariables,
                      LdelecInitialValues>;

    /// Type of the manifest of the LDELEC data
    using LdelecManifest = ComponentManifest<LdelecParameters,
                                             LdelecBuses,
                                             LdelecSignalInputs,
                                             LdelecSignalOutputs,
                                             LdelecMonitorableVariables,
                                             LdelecInitialValues>;

    /// Units, symbols and descriptions of the LDELEC data
    inline constexpr LdelecManifest LDELEC_MANIFEST{
        .class_name     = "Ldelec",
        .description    = "Constant-power electronic load model with low-voltage cut-out",
        .parameters     = {{
            {LdelecParameters::Vd1, "p.u.", "V_{d1}", "Voltage below which the load decreases"},
            {LdelecParameters::Vd2, "p.u.", "V_{d2}", "Voltage below which the load is zero"},
            {LdelecParameters::Frcel, "-", "F_\\mathrm{rcel}", "Fraction of the load that restarts when the voltage recovers"},
            {LdelecParameters::pfel, "-", "p_\\mathrm{fel}", "Power factor"},
        }},
        .buses          = {{
            {LdelecBuses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {LdelecMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {LdelecMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {LdelecMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {LdelecMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
        }},
        .initial_values = {{
            {LdelecInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {LdelecInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {LdelecInitialValues::in_service, "boolean", "Initial service status"},
        }},
    };

    static_assert(LDELEC_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
