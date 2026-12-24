/**
 * @file LdvfdaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LDVFDA load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the LDVFDA load model.
    enum class LdvfdaParameters : size_t
    {
      K1,     ///< \f$K_1\f$ Active-power washout gain
      T1,     ///< \f$T_1\f$ Active-power washout time constant
      K2,     ///< \f$K_2\f$ Reactive-power washout gain
      T2,     ///< \f$T_2\f$ Reactive-power washout time constant
      Pmax,   ///< \f$P^{\max}\f$ Maximum active power, multiple of the initial value
      Qmax,   ///< \f$Q^{\max}\f$ Maximum reactive power, multiple of the initial value
      V0,     ///< \f$V_0\f$ Voltage below which the load is zero
      V1,     ///< \f$V_1\f$ Voltage below which the load decreases
      Vrfrac, ///< \f$V_\mathrm{rfrac}\f$ Fraction of the load that recovers after a voltage dip
      Tv,     ///< \f$T_v\f$ Cut-out lag time constant
      Pfinit, ///< \f$p_\mathrm{f}\f$ Initial power factor
    };

    /// Buses for the LDVFDA load model.
    enum class LdvfdaBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the LDVFDA load model.
    enum class LdvfdaSignalInputs : size_t
    {
    };

    /// Signal outputs for the LDVFDA load model.
    enum class LdvfdaSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class LdvfdaMonitorableVariables : size_t
    {
      ir,   ///< Terminal current, real component (system base)
      ii,   ///< Terminal current, imaginary component (system base)
      p,    ///< Active power into the bus (system base)
      q,    ///< Reactive power into the bus (system base)
      mult, ///< Cut-out multiplier
    };

    /// Initial values for the LDVFDA load model.
    enum class LdvfdaInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
    };

    /**
     * @brief Model data for LDVFDA: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Ldvfda
     */
    template <typename real_type, typename index_type>
    using LdvfdaData =
        ComponentData<real_type,
                      index_type,
                      LdvfdaParameters,
                      LdvfdaBuses,
                      LdvfdaSignalInputs,
                      LdvfdaSignalOutputs,
                      LdvfdaMonitorableVariables,
                      LdvfdaInitialValues>;

    /// Type of the manifest of the LDVFDA data
    using LdvfdaManifest = ComponentManifest<LdvfdaParameters,
                                             LdvfdaBuses,
                                             LdvfdaSignalInputs,
                                             LdvfdaSignalOutputs,
                                             LdvfdaMonitorableVariables,
                                             LdvfdaInitialValues>;

    /// Units, symbols and descriptions of the LDVFDA data
    inline constexpr LdvfdaManifest LDVFDA_MANIFEST{
        .class_name     = "Ldvfda",
        .description    = "Variable-frequency drive load model with voltage washouts and low-voltage cut-out",
        .parameters     = {{
            {LdvfdaParameters::K1, "s", "K_1", "Active-power washout gain"},
            {LdvfdaParameters::T1, "s", "T_1", "Active-power washout time constant"},
            {LdvfdaParameters::K2, "s", "K_2", "Reactive-power washout gain"},
            {LdvfdaParameters::T2, "s", "T_2", "Reactive-power washout time constant"},
            {LdvfdaParameters::Pmax, "-", "P^{\\max}", "Maximum active power, multiple of the initial value"},
            {LdvfdaParameters::Qmax, "-", "Q^{\\max}", "Maximum reactive power, multiple of the initial value"},
            {LdvfdaParameters::V0, "p.u.", "V_0", "Voltage below which the load is zero"},
            {LdvfdaParameters::V1, "p.u.", "V_1", "Voltage below which the load decreases"},
            {LdvfdaParameters::Vrfrac, "-", "V_\\mathrm{rfrac}", "Fraction of the load that recovers after a voltage dip"},
            {LdvfdaParameters::Tv, "s", "T_v", "Cut-out lag time constant"},
            {LdvfdaParameters::Pfinit, "-", "p_\\mathrm{f}", "Initial power factor"},
        }},
        .buses          = {{
            {LdvfdaBuses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {LdvfdaMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {LdvfdaMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {LdvfdaMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {LdvfdaMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {LdvfdaMonitorableVariables::mult, "-", "Cut-out multiplier"},
        }},
        .initial_values = {{
            {LdvfdaInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {LdvfdaInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {LdvfdaInitialValues::in_service, "boolean", "Initial service status"},
        }},
    };

    static_assert(LDVFDA_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
