/**
 * @file DlightData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the DLIGHT load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the DLIGHT load model.
    enum class DlightParameters : size_t
    {
      Pcoeff, ///< \f$n_P\f$ Active-power voltage exponent
      Qcoeff, ///< \f$n_Q\f$ Reactive-power voltage exponent
      Vbreak, ///< \f$V_\mathrm{brk}\f$ Breakpoint voltage
      Vext,   ///< \f$V_\mathrm{ext}\f$ Extinction voltage
    };

    /// Buses for the DLIGHT load model.
    enum class DlightBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the DLIGHT load model.
    enum class DlightSignalInputs : size_t
    {
    };

    /// Signal outputs for the DLIGHT load model.
    enum class DlightSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class DlightMonitorableVariables : size_t
    {
      ir, ///< Terminal current, real component (system base)
      ii, ///< Terminal current, imaginary component (system base)
      p,  ///< Active power into the bus (system base)
      q,  ///< Reactive power into the bus (system base)
    };

    /// Initial values for the DLIGHT load model.
    enum class DlightInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
    };

    /**
     * @brief Model data for DLIGHT: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Dlight
     */
    template <typename real_type, typename index_type>
    using DlightData =
        ComponentData<real_type,
                      index_type,
                      DlightParameters,
                      DlightBuses,
                      DlightSignalInputs,
                      DlightSignalOutputs,
                      DlightMonitorableVariables,
                      DlightInitialValues>;

    /// Type of the manifest of the DLIGHT data
    using DlightManifest = ComponentManifest<DlightParameters,
                                             DlightBuses,
                                             DlightSignalInputs,
                                             DlightSignalOutputs,
                                             DlightMonitorableVariables,
                                             DlightInitialValues>;

    /// Units, symbols and descriptions of the DLIGHT data
    inline constexpr DlightManifest DLIGHT_MANIFEST{
        .class_name     = "Dlight",
        .description    = "Discharge lighting load model with low-voltage extinction",
        .parameters     = {{
            {DlightParameters::Pcoeff, "-", "n_P", "Active-power voltage exponent"},
            {DlightParameters::Qcoeff, "-", "n_Q", "Reactive-power voltage exponent"},
            {DlightParameters::Vbreak, "p.u.", "V_\\mathrm{brk}", "Breakpoint voltage"},
            {DlightParameters::Vext, "p.u.", "V_\\mathrm{ext}", "Extinction voltage"},
        }},
        .buses          = {{
            {DlightBuses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {DlightMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {DlightMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {DlightMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {DlightMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
        }},
        .initial_values = {{
            {DlightInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {DlightInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {DlightInitialValues::in_service, "boolean", "Initial service status"},
        }},
    };

    static_assert(DLIGHT_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
