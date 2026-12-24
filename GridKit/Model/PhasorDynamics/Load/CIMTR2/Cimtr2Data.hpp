/**
 * @file Cimtr2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CIMTR2 motor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the CIMTR2 motor model.
    enum class Cimtr2Parameters : size_t
    {
      mva, ///< \f$S^\mathrm{base}\f$ Component power base
      Tp,  ///< \f$T'\f$ Transient rotor time constant
      Tpp, ///< \f$T''\f$ Sub-transient rotor time constant
      H,   ///< \f$H\f$ Inertia constant
      X,   ///< \f$X\f$ Synchronous reactance
      Xp,  ///< \f$X'\f$ Transient reactance
      Xpp, ///< \f$X''\f$ Sub-transient reactance
      Xl,  ///< \f$X_\ell\f$ Stator leakage reactance
      E1,  ///< \f$E_1\f$ First saturation voltage
      SE1, ///< \f$S_E(E_1)\f$ Saturation factor at the first voltage
      E2,  ///< \f$E_2\f$ Second saturation voltage
      SE2, ///< \f$S_E(E_2)\f$ Saturation factor at the second voltage
      D,   ///< \f$D\f$ Load torque speed exponent
    };

    /// Buses for the CIMTR2 motor model.
    enum class Cimtr2Buses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the CIMTR2 motor model.
    enum class Cimtr2SignalInputs : size_t
    {
    };

    /// Signal outputs for the CIMTR2 motor model.
    enum class Cimtr2SignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class Cimtr2MonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
    };

    /// Initial values for the CIMTR2 motor model.
    enum class Cimtr2InitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      speed,      ///< Speed deviation
      bsh,        ///< Shunt susceptance on component base
    };

    /**
     * @brief Model data for CIMTR2: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Cimtr2
     */
    template <typename real_type, typename index_type>
    using Cimtr2Data =
        ComponentData<real_type,
                      index_type,
                      Cimtr2Parameters,
                      Cimtr2Buses,
                      Cimtr2SignalInputs,
                      Cimtr2SignalOutputs,
                      Cimtr2MonitorableVariables,
                      Cimtr2InitialValues>;

    /// Type of the manifest of the CIMTR2 data
    using Cimtr2Manifest = ComponentManifest<Cimtr2Parameters,
                                             Cimtr2Buses,
                                             Cimtr2SignalInputs,
                                             Cimtr2SignalOutputs,
                                             Cimtr2MonitorableVariables,
                                             Cimtr2InitialValues>;

    /// Units, symbols and descriptions of the CIMTR2 data
    inline constexpr Cimtr2Manifest CIMTR2_MANIFEST{
        .class_name     = "Cimtr2",
        .description    = "Single- or double-cage induction motor model with rotor flux transients",
        .parameters     = {{
            {Cimtr2Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
            {Cimtr2Parameters::Tp, "s", "T'", "Transient rotor time constant"},
            {Cimtr2Parameters::Tpp, "s", "T''", "Sub-transient rotor time constant"},
            {Cimtr2Parameters::H, "s", "H", "Inertia constant"},
            {Cimtr2Parameters::X, "p.u.", "X", "Synchronous reactance"},
            {Cimtr2Parameters::Xp, "p.u.", "X'", "Transient reactance"},
            {Cimtr2Parameters::Xpp, "p.u.", "X''", "Sub-transient reactance"},
            {Cimtr2Parameters::Xl, "p.u.", "X_\\ell", "Stator leakage reactance"},
            {Cimtr2Parameters::E1, "p.u.", "E_1", "First saturation voltage"},
            {Cimtr2Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation factor at the first voltage"},
            {Cimtr2Parameters::E2, "p.u.", "E_2", "Second saturation voltage"},
            {Cimtr2Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation factor at the second voltage"},
            {Cimtr2Parameters::D, "-", "D", "Load torque speed exponent"},
        }},
        .buses          = {{
            {Cimtr2Buses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {Cimtr2MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {Cimtr2MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {Cimtr2MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {Cimtr2MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {Cimtr2MonitorableVariables::omega, "p.u.", "Speed deviation"},
        }},
        .initial_values = {{
            {Cimtr2InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {Cimtr2InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {Cimtr2InitialValues::in_service, "boolean", "Initial service status"},
            {Cimtr2InitialValues::speed, "p.u.", "Speed deviation"},
            {Cimtr2InitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
        }},
    };

    static_assert(CIMTR2_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
