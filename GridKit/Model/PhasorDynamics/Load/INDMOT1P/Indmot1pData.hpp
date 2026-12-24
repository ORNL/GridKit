/**
 * @file Indmot1pData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the INDMOT1P load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the INDMOT1P load model.
    enum class Indmot1pParameters : size_t
    {
      LF,    ///< \f$L_\mathrm{F}\f$ Ratio of initial active power to motor power base
      MBase, ///< \f$S^\mathrm{base}\f$ Motor power base
      Rds,   ///< \f$R_{ds}\f$ Stator d-axis resistance
      Xds,   ///< \f$X'_{ds}\f$ Stator d-axis reactance
      Rqs,   ///< \f$R_{qs}\f$ Stator q-axis resistance
      Xqs,   ///< \f$X'_{qs}\f$ Stator q-axis reactance
      Xc,    ///< \f$X_c\f$ Capacitor reactance
      Xm,    ///< \f$X_m\f$ Magnetizing reactance
      n,     ///< \f$n\f$ Turns ratio of the auxiliary to the main stator winding
      H,     ///< \f$H\f$ Inertia constant
      Rr,    ///< \f$R_r\f$ Rotor resistance
      Xr,    ///< \f$X_r\f$ Rotor reactance
      E1,    ///< \f$E_1\f$ First saturation flux
      E2,    ///< \f$E_2\f$ Second saturation flux
      SE1,   ///< \f$S_{E1}\f$ Saturation factor at the first flux
      SE2,   ///< \f$S_{E2}\f$ Saturation factor at the second flux
      A,     ///< \f$A\f$ Quadratic load torque coefficient
      B,     ///< \f$B\f$ Linear load torque coefficient
      C0,    ///< \f$C_0\f$ Constant load torque coefficient
      D,     ///< \f$D\f$ Exponential load torque coefficient
      E,     ///< \f$E\f$ Load torque speed exponent
      Bpgas, ///< \f$B_\mathrm{pgas}\f$ Delayed linear load torque coefficient
      Tpgas, ///< \f$T_\mathrm{pgas}\f$ Gas pressure time constant
    };

    /// Buses for the INDMOT1P load model.
    enum class Indmot1pBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the INDMOT1P load model.
    enum class Indmot1pSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the INDMOT1P load model.
    enum class Indmot1pSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class Indmot1pMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
    };

    /// Initial values for the INDMOT1P load model.
    enum class Indmot1pInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
      speed,      ///< Speed deviation
      psi,        ///< Rotor flux magnitude
    };

    /**
     * @brief Model data for INDMOT1P: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Indmot1p
     */
    template <typename real_type, typename index_type>
    using Indmot1pData =
        ComponentData<real_type,
                      index_type,
                      Indmot1pParameters,
                      Indmot1pBuses,
                      Indmot1pSignalInputs,
                      Indmot1pSignalOutputs,
                      Indmot1pMonitorableVariables,
                      Indmot1pInitialValues>;

    /// Type of the manifest of the INDMOT1P data
    using Indmot1pManifest = ComponentManifest<Indmot1pParameters,
                                               Indmot1pBuses,
                                               Indmot1pSignalInputs,
                                               Indmot1pSignalOutputs,
                                               Indmot1pMonitorableVariables,
                                               Indmot1pInitialValues>;

    /// Units, symbols and descriptions of the INDMOT1P data
    inline constexpr Indmot1pManifest INDMOT1P_MANIFEST{
        .class_name     = "Indmot1p",
        .description    = "Single-phase induction motor load model",
        .parameters     = {{
            {Indmot1pParameters::LF, "-", "L_\\mathrm{F}", "Ratio of initial active power to motor power base"},
            {Indmot1pParameters::MBase, "MVA", "S^\\mathrm{base}", "Motor power base"},
            {Indmot1pParameters::Rds, "p.u.", "R_{ds}", "Stator d-axis resistance"},
            {Indmot1pParameters::Xds, "p.u.", "X'_{ds}", "Stator d-axis reactance"},
            {Indmot1pParameters::Rqs, "p.u.", "R_{qs}", "Stator q-axis resistance"},
            {Indmot1pParameters::Xqs, "p.u.", "X'_{qs}", "Stator q-axis reactance"},
            {Indmot1pParameters::Xc, "p.u.", "X_c", "Capacitor reactance"},
            {Indmot1pParameters::Xm, "p.u.", "X_m", "Magnetizing reactance"},
            {Indmot1pParameters::n, "-", "n", "Turns ratio of the auxiliary to the main stator winding"},
            {Indmot1pParameters::H, "s", "H", "Inertia constant"},
            {Indmot1pParameters::Rr, "p.u.", "R_r", "Rotor resistance"},
            {Indmot1pParameters::Xr, "p.u.", "X_r", "Rotor reactance"},
            {Indmot1pParameters::E1, "p.u.", "E_1", "First saturation flux"},
            {Indmot1pParameters::E2, "p.u.", "E_2", "Second saturation flux"},
            {Indmot1pParameters::SE1, "p.u.", "S_{E1}", "Saturation factor at the first flux"},
            {Indmot1pParameters::SE2, "p.u.", "S_{E2}", "Saturation factor at the second flux"},
            {Indmot1pParameters::A, "-", "A", "Quadratic load torque coefficient"},
            {Indmot1pParameters::B, "-", "B", "Linear load torque coefficient"},
            {Indmot1pParameters::C0, "-", "C_0", "Constant load torque coefficient"},
            {Indmot1pParameters::D, "-", "D", "Exponential load torque coefficient"},
            {Indmot1pParameters::E, "-", "E", "Load torque speed exponent"},
            {Indmot1pParameters::Bpgas, "-", "B_\\mathrm{pgas}", "Delayed linear load torque coefficient"},
            {Indmot1pParameters::Tpgas, "s", "T_\\mathrm{pgas}", "Gas pressure time constant"},
        }},
        .buses          = {{
            {Indmot1pBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {Indmot1pSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {Indmot1pMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {Indmot1pMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {Indmot1pMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {Indmot1pMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {Indmot1pMonitorableVariables::omega, "p.u.", "Speed deviation"},
        }},
        .initial_values = {{
            {Indmot1pInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {Indmot1pInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {Indmot1pInitialValues::in_service, "boolean", "Initial service status"},
            {Indmot1pInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
            {Indmot1pInitialValues::speed, "p.u.", "Speed deviation"},
            {Indmot1pInitialValues::psi, "p.u.", "Rotor flux magnitude"},
        }},
    };

    static_assert(INDMOT1P_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
