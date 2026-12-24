/**
 * @file CimwData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CIMW load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the CIMW load model.
    enum class CimwParameters : size_t
    {
      IT,    ///< \f$T\f$ Rotor circuit type, 1 or 2
      Ra,    ///< \f$R_\mathrm{a}\f$ Stator resistance
      Xa,    ///< \f$X_\mathrm{a}\f$ Stator leakage reactance
      Xm,    ///< \f$X_\mathrm{m}\f$ Magnetizing reactance
      R1,    ///< \f$R_1\f$ First cage resistance
      X1,    ///< \f$X_1\f$ First cage reactance
      R2,    ///< \f$R_2\f$ Second cage resistance
      X2,    ///< \f$X_2\f$ Second cage reactance
      E1,    ///< \f$E_1\f$ First saturation voltage
      SE1,   ///< \f$S_E(E_1)\f$ Saturation factor at the first voltage
      E2,    ///< \f$E_2\f$ Second saturation voltage
      SE2,   ///< \f$S_E(E_2)\f$ Saturation factor at the second voltage
      Mbase, ///< \f$S^\mathrm{base}\f$ Motor power base
      Pmult, ///< \f$P_\mathrm{mult}\f$ Ratio of motor power base to initial active power
      H,     ///< \f$H\f$ Inertia constant
      A,     ///< \f$A\f$ Quadratic load torque coefficient
      B,     ///< \f$B\f$ Linear load torque coefficient
      D,     ///< \f$D\f$ Exponential load torque coefficient
      E,     ///< \f$E\f$ Load torque speed exponent
    };

    /// Buses for the CIMW load model.
    enum class CimwBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the CIMW load model.
    enum class CimwSignalInputs : size_t
    {
    };

    /// Signal outputs for the CIMW load model.
    enum class CimwSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class CimwMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
    };

    /// Initial values for the CIMW load model.
    enum class CimwInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      speed,      ///< Speed deviation
      bsh,        ///< Shunt susceptance on component base
    };

    /**
     * @brief Model data for CIMW: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Cimw
     */
    template <typename real_type, typename index_type>
    using CimwData =
        ComponentData<real_type,
                      index_type,
                      CimwParameters,
                      CimwBuses,
                      CimwSignalInputs,
                      CimwSignalOutputs,
                      CimwMonitorableVariables,
                      CimwInitialValues>;

    /// Type of the manifest of the CIMW data
    using CimwManifest = ComponentManifest<CimwParameters,
                                           CimwBuses,
                                           CimwSignalInputs,
                                           CimwSignalOutputs,
                                           CimwMonitorableVariables,
                                           CimwInitialValues>;

    /// Units, symbols and descriptions of the CIMW data
    inline constexpr CimwManifest CIMW_MANIFEST{
        .class_name     = "Cimw",
        .description    = "Single- or double-cage induction motor load model with polynomial load torque",
        .parameters     = {{
            {CimwParameters::IT, "integer", "T", "Rotor circuit type, 1 or 2"},
            {CimwParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {CimwParameters::Xa, "p.u.", "X_\\mathrm{a}", "Stator leakage reactance"},
            {CimwParameters::Xm, "p.u.", "X_\\mathrm{m}", "Magnetizing reactance"},
            {CimwParameters::R1, "p.u.", "R_1", "First cage resistance"},
            {CimwParameters::X1, "p.u.", "X_1", "First cage reactance"},
            {CimwParameters::R2, "p.u.", "R_2", "Second cage resistance"},
            {CimwParameters::X2, "p.u.", "X_2", "Second cage reactance"},
            {CimwParameters::E1, "p.u.", "E_1", "First saturation voltage"},
            {CimwParameters::SE1, "p.u.", "S_E(E_1)", "Saturation factor at the first voltage"},
            {CimwParameters::E2, "p.u.", "E_2", "Second saturation voltage"},
            {CimwParameters::SE2, "p.u.", "S_E(E_2)", "Saturation factor at the second voltage"},
            {CimwParameters::Mbase, "MVA", "S^\\mathrm{base}", "Motor power base"},
            {CimwParameters::Pmult, "-", "P_\\mathrm{mult}", "Ratio of motor power base to initial active power"},
            {CimwParameters::H, "s", "H", "Inertia constant"},
            {CimwParameters::A, "-", "A", "Quadratic load torque coefficient"},
            {CimwParameters::B, "-", "B", "Linear load torque coefficient"},
            {CimwParameters::D, "-", "D", "Exponential load torque coefficient"},
            {CimwParameters::E, "-", "E", "Load torque speed exponent"},
        }},
        .buses          = {{
            {CimwBuses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {CimwMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {CimwMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {CimwMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {CimwMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {CimwMonitorableVariables::omega, "p.u.", "Speed deviation"},
        }},
        .initial_values = {{
            {CimwInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {CimwInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {CimwInitialValues::in_service, "boolean", "Initial service status"},
            {CimwInitialValues::speed, "p.u.", "Speed deviation"},
            {CimwInitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
        }},
    };

    static_assert(CIMW_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
