/**
 * @file GensaeData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GENSAE machine model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the GENSAE machine model.
    enum class GensaeParameters : size_t
    {
      H,     ///< \f$H\f$ Rotor inertia constant
      D,     ///< \f$D\f$ Damping coefficient
      Ra,    ///< \f$R_\mathrm{a}\f$ Stator resistance
      Tdop,  ///< \f$T'_{d0}\f$ Open circuit direct axis transient time constant
      Tdopp, ///< \f$T''_{d0}\f$ Open circuit direct axis sub-transient time constant
      Tqopp, ///< \f$T''_{q0}\f$ Open circuit quadrature axis sub-transient time constant
      Xd,    ///< \f$X_d\f$ Direct axis synchronous reactance
      Xdp,   ///< \f$X'_{d}\f$ Direct axis transient reactance
      Xdpp,  ///< \f$X''_{d}\f$ Direct axis sub-transient reactance
      Xq,    ///< \f$X_q\f$ Quadrature axis synchronous reactance
      Xl,    ///< \f$X_{\ell}\f$ Stator leakage reactance
      S10,   ///< \f$S_{10}\f$ Saturation factor at 1.0 pu flux
      S12,   ///< \f$S_{12}\f$ Saturation factor at 1.2 pu flux
      mva,   ///< \f$S^\mathrm{base}\f$ Machine power base
    };

    /// Buses for the GENSAE machine model.
    enum class GensaeBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the GENSAE machine model.
    enum class GensaeSignalInputs : size_t
    {
      pmech, ///< Optional mechanical power input signal ID
      efd,   ///< Optional field-voltage input signal ID
    };

    /// Signal outputs for the GENSAE machine model.
    enum class GensaeSignalOutputs : size_t
    {
      speed, ///< Optional machine speed deviation signal ID
      ifd,   ///< Optional machine field current signal ID
      pelec, ///< Optional electrical power output signal ID
      ir,    ///< Optional terminal-current real component signal ID
      ii,    ///< Optional terminal-current imaginary component signal ID
    };

    /// Variables available through the monitor interface.
    enum class GensaeMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      delta, ///< Rotor angle
      omega, ///< Speed deviation
      ifd,   ///< Field current
    };

    /// Initial values for the GENSAE machine model.
    enum class GensaeInitialValues : size_t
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
     * @brief Model data for GENSAE: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Gensae
     */
    template <typename real_type, typename index_type>
    using GensaeData =
        ComponentData<real_type,
                      index_type,
                      GensaeParameters,
                      GensaeBuses,
                      GensaeSignalInputs,
                      GensaeSignalOutputs,
                      GensaeMonitorableVariables,
                      GensaeInitialValues>;

    /// Type of the manifest of the GENSAE data
    using GensaeManifest = ComponentManifest<GensaeParameters,
                                             GensaeBuses,
                                             GensaeSignalInputs,
                                             GensaeSignalOutputs,
                                             GensaeMonitorableVariables,
                                             GensaeInitialValues>;

    /// Units, symbols and descriptions of the GENSAE data
    inline constexpr GensaeManifest GENSAE_MANIFEST{
        .class_name     = "Gensae",
        .description    = "Salient-pole synchronous machine model with exponential saturation",
        .parameters     = {{
            {GensaeParameters::H, "s", "H", "Rotor inertia constant"},
            {GensaeParameters::D, "p.u.", "D", "Damping coefficient"},
            {GensaeParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {GensaeParameters::Tdop, "s", "T'_{d0}", "Open circuit direct axis transient time constant"},
            {GensaeParameters::Tdopp, "s", "T''_{d0}", "Open circuit direct axis sub-transient time constant"},
            {GensaeParameters::Tqopp, "s", "T''_{q0}", "Open circuit quadrature axis sub-transient time constant"},
            {GensaeParameters::Xd, "p.u.", "X_d", "Direct axis synchronous reactance"},
            {GensaeParameters::Xdp, "p.u.", "X'_{d}", "Direct axis transient reactance"},
            {GensaeParameters::Xdpp, "p.u.", "X''_{d}", "Direct axis sub-transient reactance"},
            {GensaeParameters::Xq, "p.u.", "X_q", "Quadrature axis synchronous reactance"},
            {GensaeParameters::Xl, "p.u.", "X_{\\ell}", "Stator leakage reactance"},
            {GensaeParameters::S10, "p.u.", "S_{10}", "Saturation factor at 1.0 pu flux"},
            {GensaeParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
            {GensaeParameters::mva, "MVA", "S^\\mathrm{base}", "Machine power base"},
        }},
        .buses          = {{
            {GensaeBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {GensaeSignalInputs::pmech, "Mechanical power input, system base"},
            {GensaeSignalInputs::efd, "Field-voltage input"},
        }},
        .outputs        = {{
            {GensaeSignalOutputs::speed, "Machine speed deviation"},
            {GensaeSignalOutputs::ifd, "Machine field current"},
            {GensaeSignalOutputs::pelec, "Electrical power output"},
            {GensaeSignalOutputs::ir, "Terminal-current real component"},
            {GensaeSignalOutputs::ii, "Terminal-current imaginary component"},
        }},
        .monitors       = {{
            {GensaeMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GensaeMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GensaeMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {GensaeMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {GensaeMonitorableVariables::delta, "rad", "Rotor angle"},
            {GensaeMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {GensaeMonitorableVariables::ifd, "p.u.", "Field current"},
        }},
        .initial_values = {{
            {GensaeInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {GensaeInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {GensaeInitialValues::in_service, "boolean", "Initial service status"},
            {GensaeInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GensaeInitialValues::ifd, "p.u.", "Machine field current"},
            {GensaeInitialValues::pelec, "p.u.", "Electrical power output"},
            {GensaeInitialValues::pmech, "p.u.", "Mechanical power input"},
            {GensaeInitialValues::efd, "p.u.", "Field-voltage input"},
        }},
    };

    static_assert(GENSAE_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
