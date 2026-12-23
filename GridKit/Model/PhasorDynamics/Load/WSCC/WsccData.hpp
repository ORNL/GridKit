/**
 * @file WsccData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WSCC load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the WSCC load model.
    enum class WsccParameters : size_t
    {
      p1,  ///< \f$p_1\f$ Constant-impedance active-power fraction
      q1,  ///< \f$q_1\f$ Constant-impedance reactive-power fraction
      p2,  ///< \f$p_2\f$ Constant-current active-power fraction
      q2,  ///< \f$q_2\f$ Constant-current reactive-power fraction
      p3,  ///< \f$p_3\f$ Constant-power active-power fraction
      q3,  ///< \f$q_3\f$ Constant-power reactive-power fraction
      p4,  ///< \f$p_4\f$ Frequency-dependent active-power fraction
      q4,  ///< \f$q_4\f$ Frequency-dependent reactive-power fraction
      lpd, ///< \f$\lambda_P\f$ Active-power frequency index
      lqd, ///< \f$\lambda_Q\f$ Reactive-power frequency index
    };

    /// Buses for the WSCC load model.
    enum class WsccBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the WSCC load model.
    enum class WsccSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the WSCC load model.
    enum class WsccSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class WsccMonitorableVariables : size_t
    {
      ir, ///< Terminal current, real component (system base)
      ii, ///< Terminal current, imaginary component (system base)
      p,  ///< Active power into the bus (system base)
      q,  ///< Reactive power into the bus (system base)
    };

    /// Initial values for the WSCC load model.
    enum class WsccInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
    };

    /**
     * @brief Model data for WSCC: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Wscc
     */
    template <typename real_type, typename index_type>
    using WsccData =
        ComponentData<real_type,
                      index_type,
                      WsccParameters,
                      WsccBuses,
                      WsccSignalInputs,
                      WsccSignalOutputs,
                      WsccMonitorableVariables,
                      WsccInitialValues>;

    /// Type of the manifest of the WSCC data
    using WsccManifest = ComponentManifest<WsccParameters,
                                           WsccBuses,
                                           WsccSignalInputs,
                                           WsccSignalOutputs,
                                           WsccMonitorableVariables,
                                           WsccInitialValues>;

    /// Units, symbols and descriptions of the WSCC data
    inline constexpr WsccManifest WSCC_MANIFEST{
        .class_name     = "Wscc",
        .description    = "Polynomial voltage-dependent load model with a linear frequency term",
        .parameters     = {{
            {WsccParameters::p1, "p.u.", "p_1", "Constant-impedance active-power fraction"},
            {WsccParameters::q1, "p.u.", "q_1", "Constant-impedance reactive-power fraction"},
            {WsccParameters::p2, "p.u.", "p_2", "Constant-current active-power fraction"},
            {WsccParameters::q2, "p.u.", "q_2", "Constant-current reactive-power fraction"},
            {WsccParameters::p3, "p.u.", "p_3", "Constant-power active-power fraction"},
            {WsccParameters::q3, "p.u.", "q_3", "Constant-power reactive-power fraction"},
            {WsccParameters::p4, "p.u.", "p_4", "Frequency-dependent active-power fraction"},
            {WsccParameters::q4, "p.u.", "q_4", "Frequency-dependent reactive-power fraction"},
            {WsccParameters::lpd, "p.u.", "\\lambda_P", "Active-power frequency index"},
            {WsccParameters::lqd, "p.u.", "\\lambda_Q", "Reactive-power frequency index"},
        }},
        .buses          = {{
            {WsccBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {WsccSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {WsccMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {WsccMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {WsccMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {WsccMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
        }},
        .initial_values = {{
            {WsccInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {WsccInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {WsccInitialValues::in_service, "boolean", "Initial service status"},
            {WsccInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
        }},
    };

    static_assert(WSCC_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
