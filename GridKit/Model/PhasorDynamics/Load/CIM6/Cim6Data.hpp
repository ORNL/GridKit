/**
 * @file Cim6Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CIM6 load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the CIM6 load model.
    enum class Cim6Parameters : size_t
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
      C0,    ///< \f$C_0\f$ Constant load torque coefficient
    };

    /// Buses for the CIM6 load model.
    enum class Cim6Buses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the CIM6 load model.
    enum class Cim6SignalInputs : size_t
    {
    };

    /// Signal outputs for the CIM6 load model.
    enum class Cim6SignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class Cim6MonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
    };

    /// Initial values for the CIM6 load model.
    enum class Cim6InitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      speed,      ///< Speed deviation
      bsh,        ///< Shunt susceptance on component base
    };

    /**
     * @brief Model data for CIM6: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Cim6
     */
    template <typename real_type, typename index_type>
    using Cim6Data =
        ComponentData<real_type,
                      index_type,
                      Cim6Parameters,
                      Cim6Buses,
                      Cim6SignalInputs,
                      Cim6SignalOutputs,
                      Cim6MonitorableVariables,
                      Cim6InitialValues>;

    /// Type of the manifest of the CIM6 data
    using Cim6Manifest = ComponentManifest<Cim6Parameters,
                                           Cim6Buses,
                                           Cim6SignalInputs,
                                           Cim6SignalOutputs,
                                           Cim6MonitorableVariables,
                                           Cim6InitialValues>;

    /// Units, symbols and descriptions of the CIM6 data
    inline constexpr Cim6Manifest CIM6_MANIFEST{
        .class_name     = "Cim6",
        .description    = "Single- or double-cage induction motor load model with polynomial load torque",
        .parameters     = {{
            {Cim6Parameters::IT, "integer", "T", "Rotor circuit type, 1 or 2"},
            {Cim6Parameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {Cim6Parameters::Xa, "p.u.", "X_\\mathrm{a}", "Stator leakage reactance"},
            {Cim6Parameters::Xm, "p.u.", "X_\\mathrm{m}", "Magnetizing reactance"},
            {Cim6Parameters::R1, "p.u.", "R_1", "First cage resistance"},
            {Cim6Parameters::X1, "p.u.", "X_1", "First cage reactance"},
            {Cim6Parameters::R2, "p.u.", "R_2", "Second cage resistance"},
            {Cim6Parameters::X2, "p.u.", "X_2", "Second cage reactance"},
            {Cim6Parameters::E1, "p.u.", "E_1", "First saturation voltage"},
            {Cim6Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation factor at the first voltage"},
            {Cim6Parameters::E2, "p.u.", "E_2", "Second saturation voltage"},
            {Cim6Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation factor at the second voltage"},
            {Cim6Parameters::Mbase, "MVA", "S^\\mathrm{base}", "Motor power base"},
            {Cim6Parameters::Pmult, "-", "P_\\mathrm{mult}", "Ratio of motor power base to initial active power"},
            {Cim6Parameters::H, "s", "H", "Inertia constant"},
            {Cim6Parameters::A, "-", "A", "Quadratic load torque coefficient"},
            {Cim6Parameters::B, "-", "B", "Linear load torque coefficient"},
            {Cim6Parameters::D, "-", "D", "Exponential load torque coefficient"},
            {Cim6Parameters::E, "-", "E", "Load torque speed exponent"},
            {Cim6Parameters::C0, "-", "C_0", "Constant load torque coefficient"},
        }},
        .buses          = {{
            {Cim6Buses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {Cim6MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {Cim6MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {Cim6MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {Cim6MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {Cim6MonitorableVariables::omega, "p.u.", "Speed deviation"},
        }},
        .initial_values = {{
            {Cim6InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {Cim6InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {Cim6InitialValues::in_service, "boolean", "Initial service status"},
            {Cim6InitialValues::speed, "p.u.", "Speed deviation"},
            {Cim6InitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
        }},
    };

    static_assert(CIM6_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
