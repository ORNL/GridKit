/**
 * @file GenqejData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GENQEJ machine model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the GENQEJ machine model.
    enum class GenqejParameters : size_t
    {
      H,       ///< \f$H\f$ Rotor inertia constant
      D,       ///< \f$D\f$ Damping coefficient
      Ra,      ///< \f$R_\mathrm{a}\f$ Stator resistance
      Tdop,    ///< \f$T'_{d0}\f$ Open circuit direct axis transient time constant
      Tdopp,   ///< \f$T''_{d0}\f$ Open circuit direct axis sub-transient time constant
      Tqop,    ///< \f$T'_{q0}\f$ Open circuit quadrature axis transient time constant
      Tqopp,   ///< \f$T''_{q0}\f$ Open circuit quadrature axis sub-transient time constant
      Xd,      ///< \f$X_d\f$ Direct axis synchronous reactance
      Xdp,     ///< \f$X'_{d}\f$ Direct axis transient reactance
      Xdpp,    ///< \f$X''_{d}\f$ Direct axis sub-transient reactance
      Xq,      ///< \f$X_q\f$ Quadrature axis synchronous reactance
      Xqp,     ///< \f$X'_{q}\f$ Quadrature axis transient reactance
      Xqpp,    ///< \f$X''_{q}\f$ Quadrature axis sub-transient reactance
      Xl,      ///< \f$X_{\ell}\f$ Stator leakage reactance
      S10,     ///< \f$S_{10}\f$ Saturation factor at 1.0 pu flux
      S12,     ///< \f$S_{12}\f$ Saturation factor at 1.2 pu flux
      Kis,     ///< \f$K_\mathrm{is}\f$ Current multiplier of the saturation flux
      SatFunc, ///< \f$s_\mathrm{sat}\f$ Saturation curve
      mva,     ///< \f$S^\mathrm{base}\f$ Machine power base
    };

    /// Buses for the GENQEJ machine model.
    enum class GenqejBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the GENQEJ machine model.
    enum class GenqejSignalInputs : size_t
    {
      pmech, ///< Optional mechanical power input signal ID
      efd,   ///< Optional field-voltage input signal ID
    };

    /// Signal outputs for the GENQEJ machine model.
    enum class GenqejSignalOutputs : size_t
    {
      speed, ///< Optional machine speed deviation signal ID
      ifd,   ///< Optional machine field current signal ID
      pelec, ///< Optional electrical power output signal ID
      ir,    ///< Optional terminal-current real component signal ID
      ii,    ///< Optional terminal-current imaginary component signal ID
    };

    /// Variables available through the monitor interface.
    enum class GenqejMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      delta, ///< Rotor angle
      omega, ///< Speed deviation
      ifd,   ///< Field current
    };

    /// Initial values for the GENQEJ machine model.
    enum class GenqejInitialValues : size_t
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
     * @brief Model data for GENQEJ: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Genqej
     */
    template <typename real_type, typename index_type>
    using GenqejData =
        ComponentData<real_type,
                      index_type,
                      GenqejParameters,
                      GenqejBuses,
                      GenqejSignalInputs,
                      GenqejSignalOutputs,
                      GenqejMonitorableVariables,
                      GenqejInitialValues>;

    /// Type of the manifest of the GENQEJ data
    using GenqejManifest = ComponentManifest<GenqejParameters,
                                             GenqejBuses,
                                             GenqejSignalInputs,
                                             GenqejSignalOutputs,
                                             GenqejMonitorableVariables,
                                             GenqejInitialValues>;

    /// Units, symbols and descriptions of the GENQEJ data
    inline constexpr GenqejManifest GENQEJ_MANIFEST{
        .class_name     = "Genqej",
        .description    = "Synchronous machine model with saturated inductances and current-dependent saturation",
        .parameters     = {{
            {GenqejParameters::H, "s", "H", "Rotor inertia constant"},
            {GenqejParameters::D, "p.u.", "D", "Damping coefficient"},
            {GenqejParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {GenqejParameters::Tdop, "s", "T'_{d0}", "Open circuit direct axis transient time constant"},
            {GenqejParameters::Tdopp, "s", "T''_{d0}", "Open circuit direct axis sub-transient time constant"},
            {GenqejParameters::Tqop, "s", "T'_{q0}", "Open circuit quadrature axis transient time constant"},
            {GenqejParameters::Tqopp, "s", "T''_{q0}", "Open circuit quadrature axis sub-transient time constant"},
            {GenqejParameters::Xd, "p.u.", "X_d", "Direct axis synchronous reactance"},
            {GenqejParameters::Xdp, "p.u.", "X'_{d}", "Direct axis transient reactance"},
            {GenqejParameters::Xdpp, "p.u.", "X''_{d}", "Direct axis sub-transient reactance"},
            {GenqejParameters::Xq, "p.u.", "X_q", "Quadrature axis synchronous reactance"},
            {GenqejParameters::Xqp, "p.u.", "X'_{q}", "Quadrature axis transient reactance"},
            {GenqejParameters::Xqpp, "p.u.", "X''_{q}", "Quadrature axis sub-transient reactance"},
            {GenqejParameters::Xl, "p.u.", "X_{\\ell}", "Stator leakage reactance"},
            {GenqejParameters::S10, "p.u.", "S_{10}", "Saturation factor at 1.0 pu flux"},
            {GenqejParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
            {GenqejParameters::Kis, "p.u.", "K_\\mathrm{is}", "Current multiplier of the saturation flux"},
            {GenqejParameters::SatFunc, "integer", "s_\\mathrm{sat}", "Saturation curve"},
            {GenqejParameters::mva, "MVA", "S^\\mathrm{base}", "Machine power base"},
        }},
        .buses          = {{
            {GenqejBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {GenqejSignalInputs::pmech, "Mechanical power input, system base"},
            {GenqejSignalInputs::efd, "Field-voltage input"},
        }},
        .outputs        = {{
            {GenqejSignalOutputs::speed, "Machine speed deviation"},
            {GenqejSignalOutputs::ifd, "Machine field current"},
            {GenqejSignalOutputs::pelec, "Electrical power output"},
            {GenqejSignalOutputs::ir, "Terminal-current real component"},
            {GenqejSignalOutputs::ii, "Terminal-current imaginary component"},
        }},
        .monitors       = {{
            {GenqejMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GenqejMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GenqejMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {GenqejMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {GenqejMonitorableVariables::delta, "rad", "Rotor angle"},
            {GenqejMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {GenqejMonitorableVariables::ifd, "p.u.", "Field current"},
        }},
        .initial_values = {{
            {GenqejInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {GenqejInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {GenqejInitialValues::in_service, "boolean", "Initial service status"},
            {GenqejInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GenqejInitialValues::ifd, "p.u.", "Machine field current"},
            {GenqejInitialValues::pelec, "p.u.", "Electrical power output"},
            {GenqejInitialValues::pmech, "p.u.", "Mechanical power input"},
            {GenqejInitialValues::efd, "p.u.", "Field-voltage input"},
        }},
    };

    static_assert(GENQEJ_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
