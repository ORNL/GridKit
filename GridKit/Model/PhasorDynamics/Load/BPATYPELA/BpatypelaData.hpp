/**
 * @file BpatypelaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPATYPELA load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the BPATYPELA load model.
    enum class BpatypelaParameters : size_t
    {
      P1,  ///< \f$P_1\f$ Constant-impedance active-power fraction
      P2,  ///< \f$P_2\f$ Constant-current active-power fraction
      P3,  ///< \f$P_3\f$ Constant-power active-power fraction
      P4,  ///< \f$P_4\f$ Frequency-dependent constant-power active-power fraction
      Q1,  ///< \f$Q_1\f$ Constant-impedance reactive-power fraction
      Q2,  ///< \f$Q_2\f$ Constant-current reactive-power fraction
      Q3,  ///< \f$Q_3\f$ Constant-power reactive-power fraction
      Q4,  ///< \f$Q_4\f$ Frequency-dependent constant-power reactive-power fraction
      LDP, ///< \f$L_\mathrm{DP}\f$ Active-power frequency factor
      LDQ, ///< \f$L_\mathrm{DQ}\f$ Reactive-power frequency factor
    };

    /// Buses for the BPATYPELA load model.
    enum class BpatypelaBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the BPATYPELA load model.
    enum class BpatypelaSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the BPATYPELA load model.
    enum class BpatypelaSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class BpatypelaMonitorableVariables : size_t
    {
      ir, ///< Terminal current, real component (system base)
      ii, ///< Terminal current, imaginary component (system base)
      p,  ///< Active power into the bus (system base)
      q,  ///< Reactive power into the bus (system base)
    };

    /// Initial values for the BPATYPELA load model.
    enum class BpatypelaInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
    };

    /**
     * @brief Model data for BPATYPELA: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Bpatypela
     */
    template <typename real_type, typename index_type>
    using BpatypelaData =
        ComponentData<real_type,
                      index_type,
                      BpatypelaParameters,
                      BpatypelaBuses,
                      BpatypelaSignalInputs,
                      BpatypelaSignalOutputs,
                      BpatypelaMonitorableVariables,
                      BpatypelaInitialValues>;

    /// Type of the manifest of the BPATYPELA data
    using BpatypelaManifest = ComponentManifest<BpatypelaParameters,
                                                BpatypelaBuses,
                                                BpatypelaSignalInputs,
                                                BpatypelaSignalOutputs,
                                                BpatypelaMonitorableVariables,
                                                BpatypelaInitialValues>;

    /// Units, symbols and descriptions of the BPATYPELA data
    inline constexpr BpatypelaManifest BPATYPELA_MANIFEST{
        .class_name     = "Bpatypela",
        .description    = "Polynomial load model with a frequency-dependent constant-power part",
        .parameters     = {{
            {BpatypelaParameters::P1, "p.u.", "P_1", "Constant-impedance active-power fraction"},
            {BpatypelaParameters::P2, "p.u.", "P_2", "Constant-current active-power fraction"},
            {BpatypelaParameters::P3, "p.u.", "P_3", "Constant-power active-power fraction"},
            {BpatypelaParameters::P4, "p.u.", "P_4", "Frequency-dependent constant-power active-power fraction"},
            {BpatypelaParameters::Q1, "p.u.", "Q_1", "Constant-impedance reactive-power fraction"},
            {BpatypelaParameters::Q2, "p.u.", "Q_2", "Constant-current reactive-power fraction"},
            {BpatypelaParameters::Q3, "p.u.", "Q_3", "Constant-power reactive-power fraction"},
            {BpatypelaParameters::Q4, "p.u.", "Q_4", "Frequency-dependent constant-power reactive-power fraction"},
            {BpatypelaParameters::LDP, "p.u.", "L_\\mathrm{DP}", "Active-power frequency factor"},
            {BpatypelaParameters::LDQ, "p.u.", "L_\\mathrm{DQ}", "Reactive-power frequency factor"},
        }},
        .buses          = {{
            {BpatypelaBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {BpatypelaSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {BpatypelaMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {BpatypelaMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {BpatypelaMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {BpatypelaMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
        }},
        .initial_values = {{
            {BpatypelaInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {BpatypelaInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {BpatypelaInitialValues::in_service, "boolean", "Initial service status"},
            {BpatypelaInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
        }},
    };

    static_assert(BPATYPELA_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
