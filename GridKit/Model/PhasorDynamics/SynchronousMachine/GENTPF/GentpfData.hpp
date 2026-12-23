/**
 * @file GentpfData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GENTPF machine model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the GENTPF machine model.
    enum class GentpfParameters : size_t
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
      mva,   ///< \f$S^\mathrm{base}\f$ Machine power base
    };

    /// Buses for the GENTPF machine model.
    enum class GentpfBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the GENTPF machine model.
    enum class GentpfSignalInputs : size_t
    {
      pmech, ///< Optional mechanical power input signal ID
      efd,   ///< Optional field-voltage input signal ID
    };

    /// Signal outputs for the GENTPF machine model.
    enum class GentpfSignalOutputs : size_t
    {
      speed, ///< Optional machine speed deviation signal ID
      ifd,   ///< Optional machine field current signal ID
      pelec, ///< Optional electrical power output signal ID
      ir,    ///< Optional terminal-current real component signal ID
      ii,    ///< Optional terminal-current imaginary component signal ID
    };

    /// Variables available through the monitor interface.
    enum class GentpfMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      delta, ///< Rotor angle
      omega, ///< Speed deviation
      ifd,   ///< Field current
    };

    /// Initial values for the GENTPF machine model.
    enum class GentpfInitialValues : size_t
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
     * @brief Model data for GENTPF: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Gentpf
     */
    template <typename real_type, typename index_type>
    using GentpfData =
        ComponentData<real_type,
                      index_type,
                      GentpfParameters,
                      GentpfBuses,
                      GentpfSignalInputs,
                      GentpfSignalOutputs,
                      GentpfMonitorableVariables,
                      GentpfInitialValues>;

    /// Type of the manifest of the GENTPF data
    using GentpfManifest = ComponentManifest<GentpfParameters,
                                             GentpfBuses,
                                             GentpfSignalInputs,
                                             GentpfSignalOutputs,
                                             GentpfMonitorableVariables,
                                             GentpfInitialValues>;

    /// Units, symbols and descriptions of the GENTPF data
    inline constexpr GentpfManifest GENTPF_MANIFEST{
        .class_name     = "Gentpf",
        .description    = "Type F synchronous machine model with saturated inductances",
        .parameters     = {{
            {GentpfParameters::H, "s", "H", "Rotor inertia constant"},
            {GentpfParameters::D, "p.u.", "D", "Damping coefficient"},
            {GentpfParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {GentpfParameters::Tdop, "s", "T'_{d0}", "Open circuit direct axis transient time constant"},
            {GentpfParameters::Tdopp, "s", "T''_{d0}", "Open circuit direct axis sub-transient time constant"},
            {GentpfParameters::Tqop, "s", "T'_{q0}", "Open circuit quadrature axis transient time constant"},
            {GentpfParameters::Tqopp, "s", "T''_{q0}", "Open circuit quadrature axis sub-transient time constant"},
            {GentpfParameters::Xd, "p.u.", "X_d", "Direct axis synchronous reactance"},
            {GentpfParameters::Xdp, "p.u.", "X'_{d}", "Direct axis transient reactance"},
            {GentpfParameters::Xdpp, "p.u.", "X''_{d}", "Direct axis sub-transient reactance"},
            {GentpfParameters::Xq, "p.u.", "X_q", "Quadrature axis synchronous reactance"},
            {GentpfParameters::Xqp, "p.u.", "X'_{q}", "Quadrature axis transient reactance"},
            {GentpfParameters::Xqpp, "p.u.", "X''_{q}", "Quadrature axis sub-transient reactance"},
            {GentpfParameters::Xl, "p.u.", "X_{\\ell}", "Stator leakage reactance"},
            {GentpfParameters::S10, "p.u.", "S_{10}", "Saturation factor at 1.0 pu flux"},
            {GentpfParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
            {GentpfParameters::mva, "MVA", "S^\\mathrm{base}", "Machine power base"},
        }},
        .buses          = {{
            {GentpfBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {GentpfSignalInputs::pmech, "Mechanical power input, system base"},
            {GentpfSignalInputs::efd, "Field-voltage input"},
        }},
        .outputs        = {{
            {GentpfSignalOutputs::speed, "Machine speed deviation"},
            {GentpfSignalOutputs::ifd, "Machine field current"},
            {GentpfSignalOutputs::pelec, "Electrical power output"},
            {GentpfSignalOutputs::ir, "Terminal-current real component"},
            {GentpfSignalOutputs::ii, "Terminal-current imaginary component"},
        }},
        .monitors       = {{
            {GentpfMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GentpfMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GentpfMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {GentpfMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {GentpfMonitorableVariables::delta, "rad", "Rotor angle"},
            {GentpfMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {GentpfMonitorableVariables::ifd, "p.u.", "Field current"},
        }},
        .initial_values = {{
            {GentpfInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {GentpfInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {GentpfInitialValues::in_service, "boolean", "Initial service status"},
            {GentpfInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GentpfInitialValues::ifd, "p.u.", "Machine field current"},
            {GentpfInitialValues::pelec, "p.u.", "Electrical power output"},
            {GentpfInitialValues::pmech, "p.u.", "Mechanical power input"},
            {GentpfInitialValues::efd, "p.u.", "Field-voltage input"},
        }},
    };

    static_assert(GENTPF_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
