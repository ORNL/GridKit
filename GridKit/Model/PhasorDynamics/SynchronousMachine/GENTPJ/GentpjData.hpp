/**
 * @file GentpjData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GENTPJ machine model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the GENTPJ machine model.
    enum class GentpjParameters : size_t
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
      Kis,   ///< \f$K_\mathrm{is}\f$ Current multiplier of the saturation flux
      mva,   ///< \f$S^\mathrm{base}\f$ Machine power base
    };

    /// Buses for the GENTPJ machine model.
    enum class GentpjBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the GENTPJ machine model.
    enum class GentpjSignalInputs : size_t
    {
      pmech, ///< Optional mechanical power input signal ID
      efd,   ///< Optional field-voltage input signal ID
    };

    /// Signal outputs for the GENTPJ machine model.
    enum class GentpjSignalOutputs : size_t
    {
      speed, ///< Optional machine speed deviation signal ID
      ifd,   ///< Optional machine field current signal ID
      pelec, ///< Optional electrical power output signal ID
      ir,    ///< Optional terminal-current real component signal ID
      ii,    ///< Optional terminal-current imaginary component signal ID
    };

    /// Variables available through the monitor interface.
    enum class GentpjMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      delta, ///< Rotor angle
      omega, ///< Speed deviation
      ifd,   ///< Field current
    };

    /// Initial values for the GENTPJ machine model.
    enum class GentpjInitialValues : size_t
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
     * @brief Model data for GENTPJ: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Gentpj
     */
    template <typename real_type, typename index_type>
    using GentpjData =
        ComponentData<real_type,
                      index_type,
                      GentpjParameters,
                      GentpjBuses,
                      GentpjSignalInputs,
                      GentpjSignalOutputs,
                      GentpjMonitorableVariables,
                      GentpjInitialValues>;

    /// Type of the manifest of the GENTPJ data
    using GentpjManifest = ComponentManifest<GentpjParameters,
                                             GentpjBuses,
                                             GentpjSignalInputs,
                                             GentpjSignalOutputs,
                                             GentpjMonitorableVariables,
                                             GentpjInitialValues>;

    /// Units, symbols and descriptions of the GENTPJ data
    inline constexpr GentpjManifest GENTPJ_MANIFEST{
        .class_name     = "Gentpj",
        .description    = "Type J synchronous machine model with saturated inductances and current-dependent saturation",
        .parameters     = {{
            {GentpjParameters::H, "s", "H", "Rotor inertia constant"},
            {GentpjParameters::D, "p.u.", "D", "Damping coefficient"},
            {GentpjParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {GentpjParameters::Tdop, "s", "T'_{d0}", "Open circuit direct axis transient time constant"},
            {GentpjParameters::Tdopp, "s", "T''_{d0}", "Open circuit direct axis sub-transient time constant"},
            {GentpjParameters::Tqop, "s", "T'_{q0}", "Open circuit quadrature axis transient time constant"},
            {GentpjParameters::Tqopp, "s", "T''_{q0}", "Open circuit quadrature axis sub-transient time constant"},
            {GentpjParameters::Xd, "p.u.", "X_d", "Direct axis synchronous reactance"},
            {GentpjParameters::Xdp, "p.u.", "X'_{d}", "Direct axis transient reactance"},
            {GentpjParameters::Xdpp, "p.u.", "X''_{d}", "Direct axis sub-transient reactance"},
            {GentpjParameters::Xq, "p.u.", "X_q", "Quadrature axis synchronous reactance"},
            {GentpjParameters::Xqp, "p.u.", "X'_{q}", "Quadrature axis transient reactance"},
            {GentpjParameters::Xqpp, "p.u.", "X''_{q}", "Quadrature axis sub-transient reactance"},
            {GentpjParameters::Xl, "p.u.", "X_{\\ell}", "Stator leakage reactance"},
            {GentpjParameters::S10, "p.u.", "S_{10}", "Saturation factor at 1.0 pu flux"},
            {GentpjParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
            {GentpjParameters::Kis, "p.u.", "K_\\mathrm{is}", "Current multiplier of the saturation flux"},
            {GentpjParameters::mva, "MVA", "S^\\mathrm{base}", "Machine power base"},
        }},
        .buses          = {{
            {GentpjBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {GentpjSignalInputs::pmech, "Mechanical power input, system base"},
            {GentpjSignalInputs::efd, "Field-voltage input"},
        }},
        .outputs        = {{
            {GentpjSignalOutputs::speed, "Machine speed deviation"},
            {GentpjSignalOutputs::ifd, "Machine field current"},
            {GentpjSignalOutputs::pelec, "Electrical power output"},
            {GentpjSignalOutputs::ir, "Terminal-current real component"},
            {GentpjSignalOutputs::ii, "Terminal-current imaginary component"},
        }},
        .monitors       = {{
            {GentpjMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GentpjMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GentpjMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {GentpjMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {GentpjMonitorableVariables::delta, "rad", "Rotor angle"},
            {GentpjMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {GentpjMonitorableVariables::ifd, "p.u.", "Field current"},
        }},
        .initial_values = {{
            {GentpjInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {GentpjInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {GentpjInitialValues::in_service, "boolean", "Initial service status"},
            {GentpjInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GentpjInitialValues::ifd, "p.u.", "Machine field current"},
            {GentpjInitialValues::pelec, "p.u.", "Electrical power output"},
            {GentpjInitialValues::pmech, "p.u.", "Mechanical power input"},
            {GentpjInitialValues::efd, "p.u.", "Field-voltage input"},
        }},
    };

    static_assert(GENTPJ_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
