/**
 * @file BpatypelbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPATYPELB load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the BPATYPELB load model.
    enum class BpatypelbParameters : size_t
    {
      P1,  ///< \f$P_1\f$ Constant-impedance active-power fraction
      P2,  ///< \f$P_2\f$ Constant-current active-power fraction
      P3,  ///< \f$P_3\f$ Constant-power active-power fraction
      Q1,  ///< \f$Q_1\f$ Constant-impedance reactive-power fraction
      Q2,  ///< \f$Q_2\f$ Constant-current reactive-power fraction
      Q3,  ///< \f$Q_3\f$ Constant-power reactive-power fraction
      LDP, ///< \f$L_\mathrm{DP}\f$ Active-power frequency factor
      LDQ, ///< \f$L_\mathrm{DQ}\f$ Reactive-power frequency factor
    };

    /// Buses for the BPATYPELB load model.
    enum class BpatypelbBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the BPATYPELB load model.
    enum class BpatypelbSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the BPATYPELB load model.
    enum class BpatypelbSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class BpatypelbMonitorableVariables : size_t
    {
      ir, ///< Terminal current, real component (system base)
      ii, ///< Terminal current, imaginary component (system base)
      p,  ///< Active power into the bus (system base)
      q,  ///< Reactive power into the bus (system base)
    };

    /// Initial values for the BPATYPELB load model.
    enum class BpatypelbInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
    };

    /**
     * @brief Model data for BPATYPELB: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Bpatypelb
     */
    template <typename real_type, typename index_type>
    using BpatypelbData =
        ComponentData<real_type,
                      index_type,
                      BpatypelbParameters,
                      BpatypelbBuses,
                      BpatypelbSignalInputs,
                      BpatypelbSignalOutputs,
                      BpatypelbMonitorableVariables,
                      BpatypelbInitialValues>;

    /// Type of the manifest of the BPATYPELB data
    using BpatypelbManifest = ComponentManifest<BpatypelbParameters,
                                                BpatypelbBuses,
                                                BpatypelbSignalInputs,
                                                BpatypelbSignalOutputs,
                                                BpatypelbMonitorableVariables,
                                                BpatypelbInitialValues>;

    /// Units, symbols and descriptions of the BPATYPELB data
    inline constexpr BpatypelbManifest BPATYPELB_MANIFEST{
        .class_name     = "Bpatypelb",
        .description    = "Polynomial load model with a linear frequency factor",
        .parameters     = {{
            {BpatypelbParameters::P1, "p.u.", "P_1", "Constant-impedance active-power fraction"},
            {BpatypelbParameters::P2, "p.u.", "P_2", "Constant-current active-power fraction"},
            {BpatypelbParameters::P3, "p.u.", "P_3", "Constant-power active-power fraction"},
            {BpatypelbParameters::Q1, "p.u.", "Q_1", "Constant-impedance reactive-power fraction"},
            {BpatypelbParameters::Q2, "p.u.", "Q_2", "Constant-current reactive-power fraction"},
            {BpatypelbParameters::Q3, "p.u.", "Q_3", "Constant-power reactive-power fraction"},
            {BpatypelbParameters::LDP, "p.u.", "L_\\mathrm{DP}", "Active-power frequency factor"},
            {BpatypelbParameters::LDQ, "p.u.", "L_\\mathrm{DQ}", "Reactive-power frequency factor"},
        }},
        .buses          = {{
            {BpatypelbBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {BpatypelbSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {BpatypelbMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {BpatypelbMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {BpatypelbMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {BpatypelbMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
        }},
        .initial_values = {{
            {BpatypelbInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {BpatypelbInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {BpatypelbInitialValues::in_service, "boolean", "Initial service status"},
            {BpatypelbInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
        }},
    };

    static_assert(BPATYPELB_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
