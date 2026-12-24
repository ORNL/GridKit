/**
 * @file BpainductionmotoriData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAINDUCTIONMOTORI load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the BPAINDUCTIONMOTORI load model.
    enum class BpainductionmotoriParameters : size_t
    {
      mva,  ///< \f$S^\mathrm{base}\f$ Component power base
      Rs,   ///< \f$R_\mathrm{s}\f$ Stator resistance
      Xs,   ///< \f$X_\mathrm{s}\f$ Stator leakage reactance
      Xm,   ///< \f$X_\mathrm{m}\f$ Magnetizing reactance
      Rr,   ///< \f$R_\mathrm{r}\f$ Rotor resistance
      Xr,   ///< \f$X_\mathrm{r}\f$ Rotor leakage reactance
      Emws, ///< \f$E_\mathrm{MWS}\f$ Stored energy at synchronous speed
      A,    ///< \f$A\f$ Quadratic load torque coefficient
      B,    ///< \f$B\f$ Linear load torque coefficient
    };

    /// Buses for the BPAINDUCTIONMOTORI load model.
    enum class BpainductionmotoriBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the BPAINDUCTIONMOTORI load model.
    enum class BpainductionmotoriSignalInputs : size_t
    {
    };

    /// Signal outputs for the BPAINDUCTIONMOTORI load model.
    enum class BpainductionmotoriSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class BpainductionmotoriMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      omega, ///< Speed deviation
    };

    /// Initial values for the BPAINDUCTIONMOTORI load model.
    enum class BpainductionmotoriInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      speed,      ///< Speed deviation
      bsh,        ///< Shunt susceptance on component base
    };

    /**
     * @brief Model data for BPAINDUCTIONMOTORI: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Bpainductionmotori
     */
    template <typename real_type, typename index_type>
    using BpainductionmotoriData =
        ComponentData<real_type,
                      index_type,
                      BpainductionmotoriParameters,
                      BpainductionmotoriBuses,
                      BpainductionmotoriSignalInputs,
                      BpainductionmotoriSignalOutputs,
                      BpainductionmotoriMonitorableVariables,
                      BpainductionmotoriInitialValues>;

    /// Type of the manifest of the BPAINDUCTIONMOTORI data
    using BpainductionmotoriManifest = ComponentManifest<BpainductionmotoriParameters,
                                                         BpainductionmotoriBuses,
                                                         BpainductionmotoriSignalInputs,
                                                         BpainductionmotoriSignalOutputs,
                                                         BpainductionmotoriMonitorableVariables,
                                                         BpainductionmotoriInitialValues>;

    /// Units, symbols and descriptions of the BPAINDUCTIONMOTORI data
    inline constexpr BpainductionmotoriManifest BPAINDUCTIONMOTORI_MANIFEST{
        .class_name     = "Bpainductionmotori",
        .description    = "Induction motor load model with a steady-state equivalent circuit",
        .parameters     = {{
            {BpainductionmotoriParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
            {BpainductionmotoriParameters::Rs, "p.u.", "R_\\mathrm{s}", "Stator resistance"},
            {BpainductionmotoriParameters::Xs, "p.u.", "X_\\mathrm{s}", "Stator leakage reactance"},
            {BpainductionmotoriParameters::Xm, "p.u.", "X_\\mathrm{m}", "Magnetizing reactance"},
            {BpainductionmotoriParameters::Rr, "p.u.", "R_\\mathrm{r}", "Rotor resistance"},
            {BpainductionmotoriParameters::Xr, "p.u.", "X_\\mathrm{r}", "Rotor leakage reactance"},
            {BpainductionmotoriParameters::Emws, "MW s", "E_\\mathrm{MWS}", "Stored energy at synchronous speed"},
            {BpainductionmotoriParameters::A, "-", "A", "Quadratic load torque coefficient"},
            {BpainductionmotoriParameters::B, "-", "B", "Linear load torque coefficient"},
        }},
        .buses          = {{
            {BpainductionmotoriBuses::bus, "Terminal bus"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {BpainductionmotoriMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {BpainductionmotoriMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {BpainductionmotoriMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {BpainductionmotoriMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {BpainductionmotoriMonitorableVariables::omega, "p.u.", "Speed deviation"},
        }},
        .initial_values = {{
            {BpainductionmotoriInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {BpainductionmotoriInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {BpainductionmotoriInitialValues::in_service, "boolean", "Initial service status"},
            {BpainductionmotoriInitialValues::speed, "p.u.", "Speed deviation"},
            {BpainductionmotoriInitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
        }},
    };

    static_assert(BPAINDUCTIONMOTORI_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
