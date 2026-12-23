/**
 * @file GenPwTwoAxisData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GENPWTwoAxis machine model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the GENPWTwoAxis machine model.
    enum class GenPwTwoAxisParameters : size_t
    {
      H,    ///< \f$H\f$ Rotor inertia constant
      D,    ///< \f$D\f$ Damping coefficient
      Ra,   ///< \f$R_\mathrm{a}\f$ Stator resistance
      Tdop, ///< \f$T'_{d0}\f$ Open circuit direct axis transient time constant
      Tqop, ///< \f$T'_{q0}\f$ Open circuit quadrature axis transient time constant
      Xd,   ///< \f$X_d\f$ Direct axis synchronous reactance
      Xdp,  ///< \f$X'_{d}\f$ Direct axis transient reactance
      Xq,   ///< \f$X_q\f$ Quadrature axis synchronous reactance
      Xqp,  ///< \f$X'_{q}\f$ Quadrature axis transient reactance
      mva,  ///< \f$S^\mathrm{base}\f$ Machine power base
    };

    /// Buses for the GENPWTwoAxis machine model.
    enum class GenPwTwoAxisBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the GENPWTwoAxis machine model.
    enum class GenPwTwoAxisSignalInputs : size_t
    {
      pmech, ///< Optional mechanical power input signal ID
      efd,   ///< Optional field-voltage input signal ID
    };

    /// Signal outputs for the GENPWTwoAxis machine model.
    enum class GenPwTwoAxisSignalOutputs : size_t
    {
      speed, ///< Optional machine speed deviation signal ID
      ifd,   ///< Optional machine field current signal ID
      pelec, ///< Optional electrical power output signal ID
      ir,    ///< Optional terminal-current real component signal ID
      ii,    ///< Optional terminal-current imaginary component signal ID
    };

    /// Variables available through the monitor interface.
    enum class GenPwTwoAxisMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      delta, ///< Rotor angle
      omega, ///< Speed deviation
      ifd,   ///< Field current
    };

    /// Initial values for the GENPWTwoAxis machine model.
    enum class GenPwTwoAxisInitialValues : size_t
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
     * @brief Model data for GENPWTwoAxis: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see GenPwTwoAxis
     */
    template <typename real_type, typename index_type>
    using GenPwTwoAxisData =
        ComponentData<real_type,
                      index_type,
                      GenPwTwoAxisParameters,
                      GenPwTwoAxisBuses,
                      GenPwTwoAxisSignalInputs,
                      GenPwTwoAxisSignalOutputs,
                      GenPwTwoAxisMonitorableVariables,
                      GenPwTwoAxisInitialValues>;

    /// Type of the manifest of the GENPWTwoAxis data
    using GenPwTwoAxisManifest = ComponentManifest<GenPwTwoAxisParameters,
                                                   GenPwTwoAxisBuses,
                                                   GenPwTwoAxisSignalInputs,
                                                   GenPwTwoAxisSignalOutputs,
                                                   GenPwTwoAxisMonitorableVariables,
                                                   GenPwTwoAxisInitialValues>;

    /// Units, symbols and descriptions of the GENPWTwoAxis data
    inline constexpr GenPwTwoAxisManifest GENPWTWOAXIS_MANIFEST{
        .class_name     = "GenPwTwoAxis",
        .description    = "Two-axis transient synchronous machine model",
        .parameters     = {{
            {GenPwTwoAxisParameters::H, "s", "H", "Rotor inertia constant"},
            {GenPwTwoAxisParameters::D, "p.u.", "D", "Damping coefficient"},
            {GenPwTwoAxisParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {GenPwTwoAxisParameters::Tdop, "s", "T'_{d0}", "Open circuit direct axis transient time constant"},
            {GenPwTwoAxisParameters::Tqop, "s", "T'_{q0}", "Open circuit quadrature axis transient time constant"},
            {GenPwTwoAxisParameters::Xd, "p.u.", "X_d", "Direct axis synchronous reactance"},
            {GenPwTwoAxisParameters::Xdp, "p.u.", "X'_{d}", "Direct axis transient reactance"},
            {GenPwTwoAxisParameters::Xq, "p.u.", "X_q", "Quadrature axis synchronous reactance"},
            {GenPwTwoAxisParameters::Xqp, "p.u.", "X'_{q}", "Quadrature axis transient reactance"},
            {GenPwTwoAxisParameters::mva, "MVA", "S^\\mathrm{base}", "Machine power base"},
        }},
        .buses          = {{
            {GenPwTwoAxisBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {GenPwTwoAxisSignalInputs::pmech, "Mechanical power input, system base"},
            {GenPwTwoAxisSignalInputs::efd, "Field-voltage input"},
        }},
        .outputs        = {{
            {GenPwTwoAxisSignalOutputs::speed, "Machine speed deviation"},
            {GenPwTwoAxisSignalOutputs::ifd, "Machine field current"},
            {GenPwTwoAxisSignalOutputs::pelec, "Electrical power output"},
            {GenPwTwoAxisSignalOutputs::ir, "Terminal-current real component"},
            {GenPwTwoAxisSignalOutputs::ii, "Terminal-current imaginary component"},
        }},
        .monitors       = {{
            {GenPwTwoAxisMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GenPwTwoAxisMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GenPwTwoAxisMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {GenPwTwoAxisMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {GenPwTwoAxisMonitorableVariables::delta, "rad", "Rotor angle"},
            {GenPwTwoAxisMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {GenPwTwoAxisMonitorableVariables::ifd, "p.u.", "Field current"},
        }},
        .initial_values = {{
            {GenPwTwoAxisInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {GenPwTwoAxisInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {GenPwTwoAxisInitialValues::in_service, "boolean", "Initial service status"},
            {GenPwTwoAxisInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GenPwTwoAxisInitialValues::ifd, "p.u.", "Machine field current"},
            {GenPwTwoAxisInitialValues::pelec, "p.u.", "Electrical power output"},
            {GenPwTwoAxisInitialValues::pmech, "p.u.", "Mechanical power input"},
            {GenPwTwoAxisInitialValues::efd, "p.u.", "Field-voltage input"},
        }},
    };

    static_assert(GENPWTWOAXIS_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
