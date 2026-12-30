/**
 * @file GenccData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GENCC machine model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the GENCC machine model.
    enum class GenccParameters : size_t
    {
      H,     ///< \f$H\f$ Rotor inertia constant
      D,     ///< \f$D\f$ Damping coefficient
      Ra,    ///< \f$R_\mathrm{a}\f$ Stator resistance
      Tdop,  ///< \f$T'_{d0}\f$ Open circuit direct axis transient time constant
      Tdopp, ///< \f$T''_{d0}\f$ Open circuit direct axis sub-transient time constant
      Tqop,  ///< \f$T'_{q0}\f$ Open circuit quadrature axis transient time constant
      Tqopp, ///< \f$T''_{q0}\f$ Open circuit quadrature axis sub-transient time constant
      Xd,    ///< \f$X_d\f$ Direct axis synchronous reactance
      Xdp,   ///< \f$X'_{d}\f$ Direct axis transient reactance
      Xdpp,  ///< \f$X''_{d}\f$ Direct axis sub-transient reactance
      Xq,    ///< \f$X_q\f$ Quadrature axis synchronous reactance
      Xqp,   ///< \f$X'_{q}\f$ Quadrature axis transient reactance
      Xqpp,  ///< \f$X''_{q}\f$ Quadrature axis sub-transient reactance
      Xl,    ///< \f$X_{\ell}\f$ Stator leakage reactance
      S10,   ///< \f$S_{10}\f$ Saturation factor at 1.0 pu flux
      S12,   ///< \f$S_{12}\f$ Saturation factor at 1.2 pu flux
      mva,   ///< \f$S^\mathrm{base}\f$ Component power base
    };

    /// Buses for the GENCC machine model.
    enum class GenccBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the GENCC machine model.
    enum class GenccSignalInputs : size_t
    {
      pmech, ///< Optional mechanical power input signal ID
      efd,   ///< Optional field-voltage input signal ID
    };

    /// Signal outputs for the GENCC machine model.
    enum class GenccSignalOutputs : size_t
    {
      speed, ///< Optional machine speed deviation signal ID
      ifd,   ///< Optional machine field current signal ID
      pelec, ///< Optional electrical power output signal ID
      ir,    ///< Optional terminal-current real component signal ID
      ii,    ///< Optional terminal-current imaginary component signal ID
    };

    /// Variables available through the monitor interface.
    enum class GenccMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      delta, ///< Rotor angle
      omega, ///< Speed deviation
      ifd,   ///< Field current
    };

    /// Initial values for the GENCC machine model.
    enum class GenccInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      speed,      ///< Machine speed deviation
      ifd,        ///< Machine field current
      pelec,      ///< Electrical power output
      pmech,      ///< Mechanical power input
      efd,        ///< Field-voltage input
    };

    /**
     * @brief Model data for GENCC: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Gencc
     */
    template <typename real_type, typename index_type>
    using GenccData =
        ComponentData<real_type,
                      index_type,
                      GenccParameters,
                      GenccBuses,
                      GenccSignalInputs,
                      GenccSignalOutputs,
                      GenccMonitorableVariables,
                      GenccInitialValues>;

    /// Type of the manifest of the GENCC data
    using GenccManifest = ComponentManifest<GenccParameters,
                                            GenccBuses,
                                            GenccSignalInputs,
                                            GenccSignalOutputs,
                                            GenccMonitorableVariables,
                                            GenccInitialValues>;

    /// Units, symbols and descriptions of the GENCC data
    inline constexpr GenccManifest GENCC_MANIFEST{
        .class_name     = "Gencc",
        .description    = "GENCC is a sixth-order synchronous machine model for one shaft of a cross-compound unit, in which saturation scales the inductances",
        .parameters     = {{
            {GenccParameters::H, "s", "H", "Rotor inertia constant"},
            {GenccParameters::D, "p.u.", "D", "Damping coefficient"},
            {GenccParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {GenccParameters::Tdop, "s", "T'_{d0}", "Open circuit direct axis transient time constant"},
            {GenccParameters::Tdopp, "s", "T''_{d0}", "Open circuit direct axis sub-transient time constant"},
            {GenccParameters::Tqop, "s", "T'_{q0}", "Open circuit quadrature axis transient time constant"},
            {GenccParameters::Tqopp, "s", "T''_{q0}", "Open circuit quadrature axis sub-transient time constant"},
            {GenccParameters::Xd, "p.u.", "X_d", "Direct axis synchronous reactance"},
            {GenccParameters::Xdp, "p.u.", "X'_{d}", "Direct axis transient reactance"},
            {GenccParameters::Xdpp, "p.u.", "X''_{d}", "Direct axis sub-transient reactance"},
            {GenccParameters::Xq, "p.u.", "X_q", "Quadrature axis synchronous reactance"},
            {GenccParameters::Xqp, "p.u.", "X'_{q}", "Quadrature axis transient reactance"},
            {GenccParameters::Xqpp, "p.u.", "X''_{q}", "Quadrature axis sub-transient reactance"},
            {GenccParameters::Xl, "p.u.", "X_{\\ell}", "Stator leakage reactance"},
            {GenccParameters::S10, "p.u.", "S_{10}", "Saturation factor at 1.0 pu flux"},
            {GenccParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
            {GenccParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
        }},
        .buses          = {{
            {GenccBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {GenccSignalInputs::pmech, "Mechanical power input, system base"},
            {GenccSignalInputs::efd, "Field-voltage input"},
        }},
        .outputs        = {{
            {GenccSignalOutputs::speed, "Machine speed deviation"},
            {GenccSignalOutputs::ifd, "Machine field current"},
            {GenccSignalOutputs::pelec, "Electrical power output"},
            {GenccSignalOutputs::ir, "Terminal-current real component"},
            {GenccSignalOutputs::ii, "Terminal-current imaginary component"},
        }},
        .monitors       = {{
            {GenccMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GenccMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GenccMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {GenccMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {GenccMonitorableVariables::delta, "rad", "Rotor angle"},
            {GenccMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {GenccMonitorableVariables::ifd, "p.u.", "Field current"},
        }},
        .initial_values = {{
            {GenccInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {GenccInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {GenccInitialValues::in_service, "boolean", "Initial service status"},
            {GenccInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GenccInitialValues::ifd, "p.u.", "Machine field current"},
            {GenccInitialValues::pelec, "p.u.", "Electrical power output"},
            {GenccInitialValues::pmech, "p.u.", "Mechanical power input"},
            {GenccInitialValues::efd, "p.u.", "Field-voltage input"},
        }},
    };

    static_assert(GENCC_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
