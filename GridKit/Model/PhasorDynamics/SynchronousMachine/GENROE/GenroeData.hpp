/**
 * @file GenroeData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GENROE machine model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the GENROE machine model.
    enum class GenroeParameters : size_t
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
      Xl,    ///< \f$X_{\ell}\f$ Stator leakage reactance
      S10,   ///< \f$S_{10}\f$ Saturation factor at 1.0 pu flux
      S12,   ///< \f$S_{12}\f$ Saturation factor at 1.2 pu flux
      mva,   ///< \f$S^\mathrm{base}\f$ Machine power base
    };

    /// Buses for the GENROE machine model.
    enum class GenroeBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the GENROE machine model.
    enum class GenroeSignalInputs : size_t
    {
      pmech, ///< Optional mechanical power input signal ID
      efd,   ///< Optional field-voltage input signal ID
    };

    /// Signal outputs for the GENROE machine model.
    enum class GenroeSignalOutputs : size_t
    {
      speed, ///< Optional machine speed deviation signal ID
      ifd,   ///< Optional machine field current signal ID
      pelec, ///< Optional electrical power output signal ID
      ir,    ///< Optional terminal-current real component signal ID
      ii,    ///< Optional terminal-current imaginary component signal ID
    };

    /// Variables available through the monitor interface.
    enum class GenroeMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      delta, ///< Rotor angle
      omega, ///< Speed deviation
      ifd,   ///< Field current
    };

    /// Initial values for the GENROE machine model.
    enum class GenroeInitialValues : size_t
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
     * @brief Model data for GENROE: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Genroe
     */
    template <typename real_type, typename index_type>
    using GenroeData =
        ComponentData<real_type,
                      index_type,
                      GenroeParameters,
                      GenroeBuses,
                      GenroeSignalInputs,
                      GenroeSignalOutputs,
                      GenroeMonitorableVariables,
                      GenroeInitialValues>;

    /// Type of the manifest of the GENROE data
    using GenroeManifest = ComponentManifest<GenroeParameters,
                                             GenroeBuses,
                                             GenroeSignalInputs,
                                             GenroeSignalOutputs,
                                             GenroeMonitorableVariables,
                                             GenroeInitialValues>;

    /// Units, symbols and descriptions of the GENROE data
    inline constexpr GenroeManifest GENROE_MANIFEST{
        .class_name     = "Genroe",
        .description    = "Round-rotor synchronous machine model with exponential saturation",
        .parameters     = {{
            {GenroeParameters::H, "s", "H", "Rotor inertia constant"},
            {GenroeParameters::D, "p.u.", "D", "Damping coefficient"},
            {GenroeParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {GenroeParameters::Tdop, "s", "T'_{d0}", "Open circuit direct axis transient time constant"},
            {GenroeParameters::Tdopp, "s", "T''_{d0}", "Open circuit direct axis sub-transient time constant"},
            {GenroeParameters::Tqop, "s", "T'_{q0}", "Open circuit quadrature axis transient time constant"},
            {GenroeParameters::Tqopp, "s", "T''_{q0}", "Open circuit quadrature axis sub-transient time constant"},
            {GenroeParameters::Xd, "p.u.", "X_d", "Direct axis synchronous reactance"},
            {GenroeParameters::Xdp, "p.u.", "X'_{d}", "Direct axis transient reactance"},
            {GenroeParameters::Xdpp, "p.u.", "X''_{d}", "Direct axis sub-transient reactance"},
            {GenroeParameters::Xq, "p.u.", "X_q", "Quadrature axis synchronous reactance"},
            {GenroeParameters::Xqp, "p.u.", "X'_{q}", "Quadrature axis transient reactance"},
            {GenroeParameters::Xl, "p.u.", "X_{\\ell}", "Stator leakage reactance"},
            {GenroeParameters::S10, "p.u.", "S_{10}", "Saturation factor at 1.0 pu flux"},
            {GenroeParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
            {GenroeParameters::mva, "MVA", "S^\\mathrm{base}", "Machine power base"},
        }},
        .buses          = {{
            {GenroeBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {GenroeSignalInputs::pmech, "Mechanical power input, system base"},
            {GenroeSignalInputs::efd, "Field-voltage input"},
        }},
        .outputs        = {{
            {GenroeSignalOutputs::speed, "Machine speed deviation"},
            {GenroeSignalOutputs::ifd, "Machine field current"},
            {GenroeSignalOutputs::pelec, "Electrical power output"},
            {GenroeSignalOutputs::ir, "Terminal-current real component"},
            {GenroeSignalOutputs::ii, "Terminal-current imaginary component"},
        }},
        .monitors       = {{
            {GenroeMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GenroeMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GenroeMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {GenroeMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {GenroeMonitorableVariables::delta, "rad", "Rotor angle"},
            {GenroeMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {GenroeMonitorableVariables::ifd, "p.u.", "Field current"},
        }},
        .initial_values = {{
            {GenroeInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {GenroeInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {GenroeInitialValues::in_service, "boolean", "Initial service status"},
            {GenroeInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GenroeInitialValues::ifd, "p.u.", "Machine field current"},
            {GenroeInitialValues::pelec, "p.u.", "Electrical power output"},
            {GenroeInitialValues::pmech, "p.u.", "Mechanical power input"},
            {GenroeInitialValues::efd, "p.u.", "Field-voltage input"},
        }},
    };

    static_assert(GENROE_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
