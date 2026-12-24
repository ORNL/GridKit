/**
 * @file Cim5Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CIM5 load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the CIM5 load model.
    enum class Cim5Parameters : size_t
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
      D,     ///< \f$D\f$ Load torque speed exponent
    };

    /// Buses for the CIM5 load model.
    enum class Cim5Buses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the CIM5 load model.
    enum class Cim5SignalInputs : size_t
    {
    };

    /// Signal outputs for the CIM5 load model.
    enum class Cim5SignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class Cim5MonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
    };

    /// Initial values for the CIM5 load model.
    enum class Cim5InitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      speed,      ///< Speed deviation
      bsh,        ///< Shunt susceptance on component base
    };

    /**
     * @brief Model data for CIM5: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Cim5
     */
    template <typename real_type, typename index_type>
    using Cim5Data =
        ComponentData<real_type,
                      index_type,
                      Cim5Parameters,
                      Cim5Buses,
                      Cim5SignalInputs,
                      Cim5SignalOutputs,
                      Cim5MonitorableVariables,
                      Cim5InitialValues>;

    /// Type of the manifest of the CIM5 data
    using Cim5Manifest = ComponentManifest<Cim5Parameters,
                                           Cim5Buses,
                                           Cim5SignalInputs,
                                           Cim5SignalOutputs,
                                           Cim5MonitorableVariables,
                                           Cim5InitialValues>;

    /// Units, symbols and descriptions of the CIM5 data
    inline constexpr Cim5Manifest CIM5_MANIFEST{
        .class_name     = "Cim5",
        .description    = "Single- or double-cage induction motor load model",
        .parameters     = {{
            {Cim5Parameters::IT, "integer", "T", "Rotor circuit type, 1 or 2"},
            {Cim5Parameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {Cim5Parameters::Xa, "p.u.", "X_\\mathrm{a}", "Stator leakage reactance"},
            {Cim5Parameters::Xm, "p.u.", "X_\\mathrm{m}", "Magnetizing reactance"},
            {Cim5Parameters::R1, "p.u.", "R_1", "First cage resistance"},
            {Cim5Parameters::X1, "p.u.", "X_1", "First cage reactance"},
            {Cim5Parameters::R2, "p.u.", "R_2", "Second cage resistance"},
            {Cim5Parameters::X2, "p.u.", "X_2", "Second cage reactance"},
            {Cim5Parameters::E1, "p.u.", "E_1", "First saturation voltage"},
            {Cim5Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation factor at the first voltage"},
            {Cim5Parameters::E2, "p.u.", "E_2", "Second saturation voltage"},
            {Cim5Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation factor at the second voltage"},
            {Cim5Parameters::Mbase, "MVA", "S^\\mathrm{base}", "Motor power base"},
            {Cim5Parameters::Pmult, "-", "P_\\mathrm{mult}", "Ratio of motor power base to initial active power"},
            {Cim5Parameters::H, "s", "H", "Inertia constant"},
            {Cim5Parameters::D, "-", "D", "Load torque speed exponent"},
        }},
        .buses          = {{
            {Cim5Buses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {Cim5MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {Cim5MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {Cim5MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {Cim5MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {Cim5MonitorableVariables::omega, "p.u.", "Speed deviation"},
        }},
        .initial_values = {{
            {Cim5InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {Cim5InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {Cim5InitialValues::in_service, "boolean", "Initial service status"},
            {Cim5InitialValues::speed, "p.u.", "Speed deviation"},
            {Cim5InitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
        }},
    };

    static_assert(CIM5_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
