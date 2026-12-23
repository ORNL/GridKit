/**
 * @file ExtlData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXTL load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the EXTL load model.
    enum class ExtlParameters : size_t
    {
      Kp,     ///< \f$K_P\f$ Active-power restoration gain
      Pmltmx, ///< \f$m_P^{\max}\f$ Maximum active-power multiplier
      Pmltmn, ///< \f$m_P^{\min}\f$ Minimum active-power multiplier
      Kq,     ///< \f$K_Q\f$ Reactive-power restoration gain
      Qmltmx, ///< \f$m_Q^{\max}\f$ Maximum reactive-power multiplier
      Qmltmn, ///< \f$m_Q^{\min}\f$ Minimum reactive-power multiplier
    };

    /// Buses for the EXTL load model.
    enum class ExtlBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the EXTL load model.
    enum class ExtlSignalInputs : size_t
    {
    };

    /// Signal outputs for the EXTL load model.
    enum class ExtlSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class ExtlMonitorableVariables : size_t
    {
      pmult, ///< Active-power multiplier
      qmult, ///< Reactive-power multiplier
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
    };

    /// Initial values for the EXTL load model.
    enum class ExtlInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
    };

    /**
     * @brief Model data for EXTL: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Extl
     */
    template <typename real_type, typename index_type>
    using ExtlData =
        ComponentData<real_type,
                      index_type,
                      ExtlParameters,
                      ExtlBuses,
                      ExtlSignalInputs,
                      ExtlSignalOutputs,
                      ExtlMonitorableVariables,
                      ExtlInitialValues>;

    /// Type of the manifest of the EXTL data
    using ExtlManifest = ComponentManifest<ExtlParameters,
                                           ExtlBuses,
                                           ExtlSignalInputs,
                                           ExtlSignalOutputs,
                                           ExtlMonitorableVariables,
                                           ExtlInitialValues>;

    /// Units, symbols and descriptions of the EXTL data
    inline constexpr ExtlManifest EXTL_MANIFEST{
        .class_name     = "Extl",
        .description    = "Load restoration model with integral power recovery",
        .parameters     = {{
            {ExtlParameters::Kp, "1/s", "K_P", "Active-power restoration gain"},
            {ExtlParameters::Pmltmx, "p.u.", "m_P^{\\max}", "Maximum active-power multiplier"},
            {ExtlParameters::Pmltmn, "p.u.", "m_P^{\\min}", "Minimum active-power multiplier"},
            {ExtlParameters::Kq, "1/s", "K_Q", "Reactive-power restoration gain"},
            {ExtlParameters::Qmltmx, "p.u.", "m_Q^{\\max}", "Maximum reactive-power multiplier"},
            {ExtlParameters::Qmltmn, "p.u.", "m_Q^{\\min}", "Minimum reactive-power multiplier"},
        }},
        .buses          = {{
            {ExtlBuses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {ExtlMonitorableVariables::pmult, "p.u.", "Active-power multiplier"},
            {ExtlMonitorableVariables::qmult, "p.u.", "Reactive-power multiplier"},
            {ExtlMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {ExtlMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {ExtlMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {ExtlMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
        }},
        .initial_values = {{
            {ExtlInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {ExtlInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {ExtlInitialValues::in_service, "boolean", "Initial service status"},
        }},
    };

    static_assert(EXTL_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
