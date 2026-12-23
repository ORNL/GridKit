/**
 * @file GenqecData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GENQEC machine model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the GENQEC machine model.
    enum class GenqecParameters : size_t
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
      Kw,      ///< \f$K_w\f$ Direct axis current multiplier of the field current
      SatFunc, ///< \f$s_\mathrm{sat}\f$ Saturation curve
      mva,     ///< \f$S^\mathrm{base}\f$ Machine power base
    };

    /// Buses for the GENQEC machine model.
    enum class GenqecBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the GENQEC machine model.
    enum class GenqecSignalInputs : size_t
    {
      pmech, ///< Optional mechanical power input signal ID
      efd,   ///< Optional field-voltage input signal ID
    };

    /// Signal outputs for the GENQEC machine model.
    enum class GenqecSignalOutputs : size_t
    {
      speed, ///< Optional machine speed deviation signal ID
      ifd,   ///< Optional machine field current signal ID
      pelec, ///< Optional electrical power output signal ID
      ir,    ///< Optional terminal-current real component signal ID
      ii,    ///< Optional terminal-current imaginary component signal ID
    };

    /// Variables available through the monitor interface.
    enum class GenqecMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      delta, ///< Rotor angle
      omega, ///< Speed deviation
      ifd,   ///< Field current
    };

    /// Initial values for the GENQEC machine model.
    enum class GenqecInitialValues : size_t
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
     * @brief Model data for GENQEC: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Genqec
     */
    template <typename real_type, typename index_type>
    using GenqecData =
        ComponentData<real_type,
                      index_type,
                      GenqecParameters,
                      GenqecBuses,
                      GenqecSignalInputs,
                      GenqecSignalOutputs,
                      GenqecMonitorableVariables,
                      GenqecInitialValues>;

    /// Type of the manifest of the GENQEC data
    using GenqecManifest = ComponentManifest<GenqecParameters,
                                             GenqecBuses,
                                             GenqecSignalInputs,
                                             GenqecSignalOutputs,
                                             GenqecMonitorableVariables,
                                             GenqecInitialValues>;

    /// Units, symbols and descriptions of the GENQEC data
    inline constexpr GenqecManifest GENQEC_MANIFEST{
        .class_name     = "Genqec",
        .description    = "Synchronous machine model with saturated inductances and field-current compensation",
        .parameters     = {{
            {GenqecParameters::H, "s", "H", "Rotor inertia constant"},
            {GenqecParameters::D, "p.u.", "D", "Damping coefficient"},
            {GenqecParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {GenqecParameters::Tdop, "s", "T'_{d0}", "Open circuit direct axis transient time constant"},
            {GenqecParameters::Tdopp, "s", "T''_{d0}", "Open circuit direct axis sub-transient time constant"},
            {GenqecParameters::Tqop, "s", "T'_{q0}", "Open circuit quadrature axis transient time constant"},
            {GenqecParameters::Tqopp, "s", "T''_{q0}", "Open circuit quadrature axis sub-transient time constant"},
            {GenqecParameters::Xd, "p.u.", "X_d", "Direct axis synchronous reactance"},
            {GenqecParameters::Xdp, "p.u.", "X'_{d}", "Direct axis transient reactance"},
            {GenqecParameters::Xdpp, "p.u.", "X''_{d}", "Direct axis sub-transient reactance"},
            {GenqecParameters::Xq, "p.u.", "X_q", "Quadrature axis synchronous reactance"},
            {GenqecParameters::Xqp, "p.u.", "X'_{q}", "Quadrature axis transient reactance"},
            {GenqecParameters::Xqpp, "p.u.", "X''_{q}", "Quadrature axis sub-transient reactance"},
            {GenqecParameters::Xl, "p.u.", "X_{\\ell}", "Stator leakage reactance"},
            {GenqecParameters::S10, "p.u.", "S_{10}", "Saturation factor at 1.0 pu flux"},
            {GenqecParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
            {GenqecParameters::Kw, "p.u.", "K_w", "Direct axis current multiplier of the field current"},
            {GenqecParameters::SatFunc, "integer", "s_\\mathrm{sat}", "Saturation curve"},
            {GenqecParameters::mva, "MVA", "S^\\mathrm{base}", "Machine power base"},
        }},
        .buses          = {{
            {GenqecBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {GenqecSignalInputs::pmech, "Mechanical power input, system base"},
            {GenqecSignalInputs::efd, "Field-voltage input"},
        }},
        .outputs        = {{
            {GenqecSignalOutputs::speed, "Machine speed deviation"},
            {GenqecSignalOutputs::ifd, "Machine field current"},
            {GenqecSignalOutputs::pelec, "Electrical power output"},
            {GenqecSignalOutputs::ir, "Terminal-current real component"},
            {GenqecSignalOutputs::ii, "Terminal-current imaginary component"},
        }},
        .monitors       = {{
            {GenqecMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GenqecMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GenqecMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {GenqecMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {GenqecMonitorableVariables::delta, "rad", "Rotor angle"},
            {GenqecMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {GenqecMonitorableVariables::ifd, "p.u.", "Field current"},
        }},
        .initial_values = {{
            {GenqecInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {GenqecInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {GenqecInitialValues::in_service, "boolean", "Initial service status"},
            {GenqecInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GenqecInitialValues::ifd, "p.u.", "Machine field current"},
            {GenqecInitialValues::pelec, "p.u.", "Electrical power output"},
            {GenqecInitialValues::pmech, "p.u.", "Mechanical power input"},
            {GenqecInitialValues::efd, "p.u.", "Field-voltage input"},
        }},
    };

    static_assert(GENQEC_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
