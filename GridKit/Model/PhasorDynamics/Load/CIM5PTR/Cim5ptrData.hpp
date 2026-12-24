/**
 * @file Cim5ptrData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CIM5PTR load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the CIM5PTR load model.
    enum class Cim5ptrParameters : size_t
    {
      LF,     ///< \f$L_\mathrm{F}\f$ Ratio of initial active power to motor power base
      MBase,  ///< \f$S^\mathrm{base}\f$ Motor power base
      Ra,     ///< \f$R_\mathrm{a}\f$ Stator resistance
      Xa,     ///< \f$X_\mathrm{a}\f$ Stator leakage reactance
      Xm,     ///< \f$X_\mathrm{m}\f$ Magnetizing reactance
      R1,     ///< \f$R_1\f$ First cage resistance
      X1,     ///< \f$X_1\f$ First cage reactance
      R2,     ///< \f$R_2\f$ Second cage resistance
      X2,     ///< \f$X_2\f$ Second cage reactance
      H,      ///< \f$H\f$ Inertia constant
      Etrq,   ///< \f$E_\mathrm{trq}\f$ Load torque speed exponent
      Tv,     ///< \f$T_\mathrm{v}\f$ Voltage measurement time constant
      V1off,  ///< \f$V_\mathrm{1off}\f$ Voltage below which motors start to disconnect
      V2off,  ///< \f$V_\mathrm{2off}\f$ Voltage below which all motors are disconnected
      V1on,   ///< \f$V_\mathrm{1on}\f$ Voltage above which all motors are reconnected
      V2on,   ///< \f$V_\mathrm{2on}\f$ Voltage above which motors start to reconnect
      Frecon, ///< \f$F_\mathrm{recon}\f$ Fraction of the disconnected motors that reconnects
      Tdelay, ///< \f$T_\mathrm{delay}\f$ Disconnection time constant
      Vtd,    ///< \f$V_\mathrm{td}\f$ Voltage below which the disconnection time constant decreases to 0
      Trecon, ///< \f$T_\mathrm{recon}\f$ Reconnection time constant
    };

    /// Buses for the CIM5PTR load model.
    enum class Cim5ptrBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the CIM5PTR load model.
    enum class Cim5ptrSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the CIM5PTR load model.
    enum class Cim5ptrSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class Cim5ptrMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
      frac,  ///< Connected fraction of the motors
    };

    /// Initial values for the CIM5PTR load model.
    enum class Cim5ptrInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
      speed,      ///< Speed deviation
      bsh,        ///< Shunt susceptance on component base
    };

    /**
     * @brief Model data for CIM5PTR: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Cim5ptr
     */
    template <typename real_type, typename index_type>
    using Cim5ptrData =
        ComponentData<real_type,
                      index_type,
                      Cim5ptrParameters,
                      Cim5ptrBuses,
                      Cim5ptrSignalInputs,
                      Cim5ptrSignalOutputs,
                      Cim5ptrMonitorableVariables,
                      Cim5ptrInitialValues>;

    /// Type of the manifest of the CIM5PTR data
    using Cim5ptrManifest = ComponentManifest<Cim5ptrParameters,
                                              Cim5ptrBuses,
                                              Cim5ptrSignalInputs,
                                              Cim5ptrSignalOutputs,
                                              Cim5ptrMonitorableVariables,
                                              Cim5ptrInitialValues>;

    /// Units, symbols and descriptions of the CIM5PTR data
    inline constexpr Cim5ptrManifest CIM5PTR_MANIFEST{
        .class_name     = "Cim5ptr",
        .description    = "Induction motor load model with progressive tripping and reconnecting",
        .parameters     = {{
            {Cim5ptrParameters::LF, "-", "L_\\mathrm{F}", "Ratio of initial active power to motor power base"},
            {Cim5ptrParameters::MBase, "MVA", "S^\\mathrm{base}", "Motor power base"},
            {Cim5ptrParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {Cim5ptrParameters::Xa, "p.u.", "X_\\mathrm{a}", "Stator leakage reactance"},
            {Cim5ptrParameters::Xm, "p.u.", "X_\\mathrm{m}", "Magnetizing reactance"},
            {Cim5ptrParameters::R1, "p.u.", "R_1", "First cage resistance"},
            {Cim5ptrParameters::X1, "p.u.", "X_1", "First cage reactance"},
            {Cim5ptrParameters::R2, "p.u.", "R_2", "Second cage resistance"},
            {Cim5ptrParameters::X2, "p.u.", "X_2", "Second cage reactance"},
            {Cim5ptrParameters::H, "s", "H", "Inertia constant"},
            {Cim5ptrParameters::Etrq, "-", "E_\\mathrm{trq}", "Load torque speed exponent"},
            {Cim5ptrParameters::Tv, "s", "T_\\mathrm{v}", "Voltage measurement time constant"},
            {Cim5ptrParameters::V1off, "p.u.", "V_\\mathrm{1off}", "Voltage below which motors start to disconnect"},
            {Cim5ptrParameters::V2off, "p.u.", "V_\\mathrm{2off}", "Voltage below which all motors are disconnected"},
            {Cim5ptrParameters::V1on, "p.u.", "V_\\mathrm{1on}", "Voltage above which all motors are reconnected"},
            {Cim5ptrParameters::V2on, "p.u.", "V_\\mathrm{2on}", "Voltage above which motors start to reconnect"},
            {Cim5ptrParameters::Frecon, "-", "F_\\mathrm{recon}", "Fraction of the disconnected motors that reconnects"},
            {Cim5ptrParameters::Tdelay, "s", "T_\\mathrm{delay}", "Disconnection time constant"},
            {Cim5ptrParameters::Vtd, "p.u.", "V_\\mathrm{td}", "Voltage below which the disconnection time constant decreases to 0"},
            {Cim5ptrParameters::Trecon, "s", "T_\\mathrm{recon}", "Reconnection time constant"},
        }},
        .buses          = {{
            {Cim5ptrBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {Cim5ptrSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {Cim5ptrMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {Cim5ptrMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {Cim5ptrMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {Cim5ptrMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {Cim5ptrMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {Cim5ptrMonitorableVariables::frac, "-", "Connected fraction of the motors"},
        }},
        .initial_values = {{
            {Cim5ptrInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {Cim5ptrInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {Cim5ptrInitialValues::in_service, "boolean", "Initial service status"},
            {Cim5ptrInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
            {Cim5ptrInitialValues::speed, "p.u.", "Speed deviation"},
            {Cim5ptrInitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
        }},
    };

    static_assert(CIM5PTR_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
