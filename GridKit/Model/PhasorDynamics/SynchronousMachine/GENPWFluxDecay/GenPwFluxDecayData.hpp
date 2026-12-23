/**
 * @file GenPwFluxDecayData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GENPWFluxDecay machine model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the GENPWFluxDecay machine model.
    enum class GenPwFluxDecayParameters : size_t
    {
      H,                        ///< \f$H\f$ Rotor inertia constant
      D,                        ///< \f$D\f$ Damping coefficient
      Ra,                       ///< \f$R_\mathrm{a}\f$ Stator resistance
      Tdop,                     ///< \f$T'_{d0}\f$ Open circuit direct axis transient time constant
      Xd,                       ///< \f$X_d\f$ Direct axis synchronous reactance
      Xdp,                      ///< \f$X'_{d}\f$ Direct axis transient reactance
      Xq,                       ///< \f$X_q\f$ Quadrature axis synchronous reactance
      S10,                      ///< \f$S_{10}\f$ Saturation factor at 1.0 pu flux
      S12,                      ///< \f$S_{12}\f$ Saturation factor at 1.2 pu flux
      IgnoreStatorVoltageSpeed, ///< \f$s_\mathrm{ign}\f$ Speed-effect flag
      mva,                      ///< \f$S^\mathrm{base}\f$ Machine power base
    };

    /// Buses for the GENPWFluxDecay machine model.
    enum class GenPwFluxDecayBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the GENPWFluxDecay machine model.
    enum class GenPwFluxDecaySignalInputs : size_t
    {
      pmech, ///< Optional mechanical power input signal ID
      efd,   ///< Optional field-voltage input signal ID
    };

    /// Signal outputs for the GENPWFluxDecay machine model.
    enum class GenPwFluxDecaySignalOutputs : size_t
    {
      speed, ///< Optional machine speed deviation signal ID
      ifd,   ///< Optional machine field current signal ID
      pelec, ///< Optional electrical power output signal ID
      ir,    ///< Optional terminal-current real component signal ID
      ii,    ///< Optional terminal-current imaginary component signal ID
    };

    /// Variables available through the monitor interface.
    enum class GenPwFluxDecayMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      delta, ///< Rotor angle
      omega, ///< Speed deviation
      ifd,   ///< Field current
    };

    /// Initial values for the GENPWFluxDecay machine model.
    enum class GenPwFluxDecayInitialValues : size_t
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
     * @brief Model data for GENPWFluxDecay: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see GenPwFluxDecay
     */
    template <typename real_type, typename index_type>
    using GenPwFluxDecayData =
        ComponentData<real_type,
                      index_type,
                      GenPwFluxDecayParameters,
                      GenPwFluxDecayBuses,
                      GenPwFluxDecaySignalInputs,
                      GenPwFluxDecaySignalOutputs,
                      GenPwFluxDecayMonitorableVariables,
                      GenPwFluxDecayInitialValues>;

    /// Type of the manifest of the GENPWFluxDecay data
    using GenPwFluxDecayManifest = ComponentManifest<GenPwFluxDecayParameters,
                                                     GenPwFluxDecayBuses,
                                                     GenPwFluxDecaySignalInputs,
                                                     GenPwFluxDecaySignalOutputs,
                                                     GenPwFluxDecayMonitorableVariables,
                                                     GenPwFluxDecayInitialValues>;

    /// Units, symbols and descriptions of the GENPWFluxDecay data
    inline constexpr GenPwFluxDecayManifest GENPWFLUXDECAY_MANIFEST{
        .class_name     = "GenPwFluxDecay",
        .description    = "One-axis flux-decay synchronous machine model",
        .parameters     = {{
            {GenPwFluxDecayParameters::H, "s", "H", "Rotor inertia constant"},
            {GenPwFluxDecayParameters::D, "p.u.", "D", "Damping coefficient"},
            {GenPwFluxDecayParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {GenPwFluxDecayParameters::Tdop, "s", "T'_{d0}", "Open circuit direct axis transient time constant"},
            {GenPwFluxDecayParameters::Xd, "p.u.", "X_d", "Direct axis synchronous reactance"},
            {GenPwFluxDecayParameters::Xdp, "p.u.", "X'_{d}", "Direct axis transient reactance"},
            {GenPwFluxDecayParameters::Xq, "p.u.", "X_q", "Quadrature axis synchronous reactance"},
            {GenPwFluxDecayParameters::S10, "p.u.", "S_{10}", "Saturation factor at 1.0 pu flux"},
            {GenPwFluxDecayParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
            {GenPwFluxDecayParameters::IgnoreStatorVoltageSpeed, "boolean", "s_\\mathrm{ign}", "Speed-effect flag"},
            {GenPwFluxDecayParameters::mva, "MVA", "S^\\mathrm{base}", "Machine power base"},
        }},
        .buses          = {{
            {GenPwFluxDecayBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {GenPwFluxDecaySignalInputs::pmech, "Mechanical power input, system base"},
            {GenPwFluxDecaySignalInputs::efd, "Field-voltage input"},
        }},
        .outputs        = {{
            {GenPwFluxDecaySignalOutputs::speed, "Machine speed deviation"},
            {GenPwFluxDecaySignalOutputs::ifd, "Machine field current"},
            {GenPwFluxDecaySignalOutputs::pelec, "Electrical power output"},
            {GenPwFluxDecaySignalOutputs::ir, "Terminal-current real component"},
            {GenPwFluxDecaySignalOutputs::ii, "Terminal-current imaginary component"},
        }},
        .monitors       = {{
            {GenPwFluxDecayMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GenPwFluxDecayMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GenPwFluxDecayMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {GenPwFluxDecayMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {GenPwFluxDecayMonitorableVariables::delta, "rad", "Rotor angle"},
            {GenPwFluxDecayMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {GenPwFluxDecayMonitorableVariables::ifd, "p.u.", "Field current"},
        }},
        .initial_values = {{
            {GenPwFluxDecayInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {GenPwFluxDecayInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {GenPwFluxDecayInitialValues::in_service, "boolean", "Initial service status"},
            {GenPwFluxDecayInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GenPwFluxDecayInitialValues::ifd, "p.u.", "Machine field current"},
            {GenPwFluxDecayInitialValues::pelec, "p.u.", "Electrical power output"},
            {GenPwFluxDecayInitialValues::pmech, "p.u.", "Mechanical power input"},
            {GenPwFluxDecayInitialValues::efd, "p.u.", "Field-voltage input"},
        }},
    };

    static_assert(GENPWFLUXDECAY_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
