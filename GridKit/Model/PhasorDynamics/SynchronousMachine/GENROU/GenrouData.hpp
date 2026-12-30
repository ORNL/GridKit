/**
 * @file GenrouData.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Modeling data and manifest for the GENROU synchronous machine
 *
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Initial parameters for a Genrou generator model
    enum class GenrouParameters : size_t
    {
      H,     ///< Rotor inertia
      D,     ///< Damping coefficient
      Ra,    ///< Winding resistance
      Tdop,  ///< Open circuit direct axis transient time
      Tdopp, ///< Open circuit direct axis sub-transient time
      Tqop,  ///< Open circuit quadrature axis transient
      Tqopp, ///< Open circuit quadrature axis sub-transient time
      Xd,    ///< Direct axis synchronous reactance
      Xdp,   ///< Direct axis transient reactance
      Xdpp,  ///< Direct axis sub-transient reactance
      Xq,    ///< Quadrature axis synchronous reactance
      Xqp,   ///< Quadrature axis transient reactance
      Xqpp,  ///< Quadrature axis sub-transient reactance
      Xl,    ///< Stator leakage reactance
      S10,   ///< Saturation factor at 1.0 pu flux
      S12,   ///< Saturation factor at 1.2 pu flux
      mva,   ///< MVA base of the genrou model
    };

    /// Buses for a Genrou generator model
    enum class GenrouBuses : size_t
    {
      bus, ///< Unique ID of the connecting bus
    };

    /// Signal inputs for a Genrou generator model
    enum class GenrouSignalInputs : size_t
    {
      pmech, ///< Unique ID of the signal providing mechanical power
      efd,   ///< Unique ID of the signal providing exciter field signal
    };

    /// Signal outputs for a Genrou generator model
    enum class GenrouSignalOutputs : size_t
    {
      speed, ///< Unique ID of the signal receiving speed deviation
      ifd,   ///< Unique ID of the signal receiving field current
      pelec, ///< Unique ID of the signal receiving electrical power
      ir,    ///< Unique ID of the signal receiving the real terminal current
      ii,    ///< Unique ID of the signal receiving the imaginary terminal current
    };

    /// Variables able to be monitored for a Genrou generator model
    enum class GenrouMonitorableVariables : size_t
    {
      ir,
      ii,
      p,
      q,
      delta,
      omega,
      speed,
    };

    /// Initial values for a Genrou generator model
    enum class GenrouInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base; defaults to zero
      ii,         ///< Initial imaginary terminal current into the bus on system base; defaults to zero
      in_service, ///< Initial service status; defaults to true
      pmech,      ///< Mechanical power on system base
      efd,        ///< Field voltage
      speed,      ///< Machine speed deviation
      ifd,        ///< Machine field current
      pelec,      ///< Electrical power output
    };

    /**
     * @brief Contains modeling data for a Genrou generator model.
     *
     * @tparam real_type  Real parameter data type
     * @tparam index_type Integer parameter data type
     *
     * Integer parameters are of the same type as matrix and vector indices.
     */
    template <typename real_type, typename index_type>
    using GenrouData =
        ComponentData<real_type,
                      index_type,
                      GenrouParameters,
                      GenrouBuses,
                      GenrouSignalInputs,
                      GenrouSignalOutputs,
                      GenrouMonitorableVariables,
                      GenrouInitialValues>;

    /// Type of the manifest of the GENROU data
    using GenrouManifest = ComponentManifest<GenrouParameters,
                                             GenrouBuses,
                                             GenrouSignalInputs,
                                             GenrouSignalOutputs,
                                             GenrouMonitorableVariables,
                                             GenrouInitialValues>;

    /// Units, symbols and descriptions of the GENROU data
    inline constexpr GenrouManifest GENROU_MANIFEST{
        .class_name     = "Genrou",
        .description    = "Round-rotor synchronous machine model",
        .parameters     = {{
            {GenrouParameters::H, "s", "H", "Rotor inertia"},
            {GenrouParameters::D, "p.u.", "D", "Damping coefficient"},
            {GenrouParameters::Ra, "p.u.", "R_\\mathrm{a}", "Winding resistance"},
            {GenrouParameters::Tdop, "s", "T'_{d0}", "Open circuit direct axis transient time constant"},
            {GenrouParameters::Tdopp, "s", "T''_{d0}", "Open circuit direct axis sub-transient time constant"},
            {GenrouParameters::Tqop, "s", "T'_{q0}", "Open circuit quadrature axis transient time constant"},
            {GenrouParameters::Tqopp, "s", "T''_{q0}", "Open circuit quadrature axis sub-transient time constant"},
            {GenrouParameters::Xd, "p.u.", "X_d", "Direct axis synchronous reactance"},
            {GenrouParameters::Xdp, "p.u.", "X'_{d}", "Direct axis transient reactance"},
            {GenrouParameters::Xdpp, "p.u.", "X''_{d}", "Direct axis sub-transient reactance"},
            {GenrouParameters::Xq, "p.u.", "X_q", "Quadrature axis synchronous reactance"},
            {GenrouParameters::Xqp, "p.u.", "X'_{q}", "Quadrature axis transient reactance"},
            {GenrouParameters::Xqpp, "p.u.", "X''_{q}", "Quadrature axis sub-transient reactance"},
            {GenrouParameters::Xl, "p.u.", "X_{\\ell}", "Stator leakage reactance"},
            {GenrouParameters::S10, "p.u.", "S_{10}", "Saturation factor at 1.0 pu flux"},
            {GenrouParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
            {GenrouParameters::mva, "MVA", "S^\\mathrm{base}", "Machine power base"},
        }},
        .buses          = {{
            {GenrouBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {GenrouSignalInputs::pmech, "Mechanical-power input"},
            {GenrouSignalInputs::efd, "Field-voltage input"},
        }},
        .outputs        = {{
            {GenrouSignalOutputs::speed, "Machine speed-deviation output"},
            {GenrouSignalOutputs::ifd, "Machine field current"},
            {GenrouSignalOutputs::pelec, "Electrical power output, system base"},
            {GenrouSignalOutputs::ir, "Terminal-current real component, system base"},
            {GenrouSignalOutputs::ii, "Terminal-current imaginary component, system base"},
        }},
        .monitors       = {{
            {GenrouMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GenrouMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GenrouMonitorableVariables::p, "p.u.", "Active power, system base"},
            {GenrouMonitorableVariables::q, "p.u.", "Reactive power, system base"},
            {GenrouMonitorableVariables::delta, "rad", "Machine internal rotor angle"},
            {GenrouMonitorableVariables::omega, "p.u.", "Machine speed deviation"},
            {GenrouMonitorableVariables::speed, "p.u.", "Per-unit machine speed"},
        }},
        .initial_values = {{
            {GenrouInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base, defaults to zero"},
            {GenrouInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base, defaults to zero"},
            {GenrouInitialValues::in_service, "binary", "Initial service status, defaults to true"},
            {GenrouInitialValues::pmech, "p.u.", "Mechanical power on system base"},
            {GenrouInitialValues::efd, "p.u.", "Field voltage"},
            {GenrouInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GenrouInitialValues::ifd, "p.u.", "Machine field current"},
            {GenrouInitialValues::pelec, "p.u.", "Electrical power output, system base"},
        }},
    };

    static_assert(GENROU_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
