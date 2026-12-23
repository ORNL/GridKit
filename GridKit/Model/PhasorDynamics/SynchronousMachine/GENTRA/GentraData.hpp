/**
 * @file GentraData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GENTRA machine model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the GENTRA machine model.
    enum class GentraParameters : size_t
    {
      H,    ///< \f$H\f$ Rotor inertia constant
      D,    ///< \f$D\f$ Damping coefficient
      Ra,   ///< \f$R_\mathrm{a}\f$ Stator resistance
      Tdop, ///< \f$T'_{d0}\f$ Open circuit direct axis transient time constant
      Xd,   ///< \f$X_d\f$ Direct axis synchronous reactance
      Xdp,  ///< \f$X'_{d}\f$ Direct axis transient reactance
      Xq,   ///< \f$X_q\f$ Quadrature axis synchronous reactance
      S10,  ///< \f$S_{10}\f$ Saturation factor at 1.0 pu flux
      S12,  ///< \f$S_{12}\f$ Saturation factor at 1.2 pu flux
      mva,  ///< \f$S^\mathrm{base}\f$ Machine power base
    };

    /// Buses for the GENTRA machine model.
    enum class GentraBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the GENTRA machine model.
    enum class GentraSignalInputs : size_t
    {
      pmech, ///< Optional mechanical power input signal ID
      efd,   ///< Optional field-voltage input signal ID
    };

    /// Signal outputs for the GENTRA machine model.
    enum class GentraSignalOutputs : size_t
    {
      speed, ///< Optional machine speed deviation signal ID
      ifd,   ///< Optional machine field current signal ID
      pelec, ///< Optional electrical power output signal ID
      ir,    ///< Optional terminal-current real component signal ID
      ii,    ///< Optional terminal-current imaginary component signal ID
    };

    /// Variables available through the monitor interface.
    enum class GentraMonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      delta, ///< Rotor angle
      omega, ///< Speed deviation
      ifd,   ///< Field current
    };

    /// Initial values for the GENTRA machine model.
    enum class GentraInitialValues : size_t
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
     * @brief Model data for GENTRA: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Gentra
     */
    template <typename real_type, typename index_type>
    using GentraData =
        ComponentData<real_type,
                      index_type,
                      GentraParameters,
                      GentraBuses,
                      GentraSignalInputs,
                      GentraSignalOutputs,
                      GentraMonitorableVariables,
                      GentraInitialValues>;

    /// Type of the manifest of the GENTRA data
    using GentraManifest = ComponentManifest<GentraParameters,
                                             GentraBuses,
                                             GentraSignalInputs,
                                             GentraSignalOutputs,
                                             GentraMonitorableVariables,
                                             GentraInitialValues>;

    /// Units, symbols and descriptions of the GENTRA data
    inline constexpr GentraManifest GENTRA_MANIFEST{
        .class_name     = "Gentra",
        .description    = "Salient-pole synchronous machine model without amortisseur windings",
        .parameters     = {{
            {GentraParameters::H, "s", "H", "Rotor inertia constant"},
            {GentraParameters::D, "p.u.", "D", "Damping coefficient"},
            {GentraParameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
            {GentraParameters::Tdop, "s", "T'_{d0}", "Open circuit direct axis transient time constant"},
            {GentraParameters::Xd, "p.u.", "X_d", "Direct axis synchronous reactance"},
            {GentraParameters::Xdp, "p.u.", "X'_{d}", "Direct axis transient reactance"},
            {GentraParameters::Xq, "p.u.", "X_q", "Quadrature axis synchronous reactance"},
            {GentraParameters::S10, "p.u.", "S_{10}", "Saturation factor at 1.0 pu flux"},
            {GentraParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
            {GentraParameters::mva, "MVA", "S^\\mathrm{base}", "Machine power base"},
        }},
        .buses          = {{
            {GentraBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {GentraSignalInputs::pmech, "Mechanical power input, system base"},
            {GentraSignalInputs::efd, "Field-voltage input"},
        }},
        .outputs        = {{
            {GentraSignalOutputs::speed, "Machine speed deviation"},
            {GentraSignalOutputs::ifd, "Machine field current"},
            {GentraSignalOutputs::pelec, "Electrical power output"},
            {GentraSignalOutputs::ir, "Terminal-current real component"},
            {GentraSignalOutputs::ii, "Terminal-current imaginary component"},
        }},
        .monitors       = {{
            {GentraMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GentraMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GentraMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {GentraMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {GentraMonitorableVariables::delta, "rad", "Rotor angle"},
            {GentraMonitorableVariables::omega, "p.u.", "Speed deviation"},
            {GentraMonitorableVariables::ifd, "p.u.", "Field current"},
        }},
        .initial_values = {{
            {GentraInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {GentraInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {GentraInitialValues::in_service, "boolean", "Initial service status"},
            {GentraInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GentraInitialValues::ifd, "p.u.", "Machine field current"},
            {GentraInitialValues::pelec, "p.u.", "Electrical power output"},
            {GentraInitialValues::pmech, "p.u.", "Mechanical power input"},
            {GentraInitialValues::efd, "p.u.", "Field-voltage input"},
        }},
    };

    static_assert(GENTRA_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
