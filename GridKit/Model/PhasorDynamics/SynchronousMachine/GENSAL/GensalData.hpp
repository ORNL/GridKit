/**
 * @file GensalData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for a GENSAL generator model.
 *
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Initial parameters for a Gensal generator model
    enum class GensalParameters : size_t
    {
      H,     ///< \f$H\f$ Rotor inertia
      D,     ///< \f$D\f$ Damping coefficient
      Ra,    ///< \f$R_a\f$ Winding resistance
      Tdop,  ///< \f$T'_{d0}\f$ Open circuit direct axis transient time
      Tdopp, ///< \f$T''_{d0}\f$ Open circuit direct axis sub-transient time
      Tqopp, ///< \f$T''_{q0}\f$ Open circuit quadrature axis sub-transient time
      Xd,    ///< \f$X_d\f$ Direct axis synchronous reactance
      Xdp,   ///< \f$X'_d\f$ Direct axis transient reactance
      Xdpp,  ///< \f$X''_d\f$ Direct axis sub-transient reactance
      Xq,    ///< \f$X_q\f$ Quadrature axis synchronous reactance
      Xl,    ///< \f$X_{\ell}\f$ Stator leakage reactance
      S10,   ///< \f$S_{10}\f$ Saturation factor at 1.0 pu flux
      S12,   ///< \f$S_{12}\f$ Saturation factor at 1.2 pu flux
      mva,   ///< \f$S_\mathrm{mach}\f$ MVA base of the gensal model
    };

    /// Buses for a Gensal generator model
    enum class GensalBuses : size_t
    {
      bus, ///< Unique ID of the connecting bus
    };

    /// Signal inputs for a Gensal generator model
    enum class GensalSignalInputs : size_t
    {
      pmech, ///< \f$P_m\f$ Unique ID of the signal providing mechanical power
      efd,   ///< \f$E_{fd}\f$ Unique ID of the signal providing exciter field voltage
    };

    /// Signal outputs for a Gensal generator model
    enum class GensalSignalOutputs : size_t
    {
      speed, ///< \f$\omega\f$ Unique ID of the signal receiving speed deviation
      ifd,   ///< Unique ID of the signal receiving field current
      pelec, ///< Unique ID of the signal receiving electrical power
      ir,    ///< Unique ID of the signal receiving the real terminal current
      ii,    ///< Unique ID of the signal receiving the imaginary terminal current
    };

    /// Variables able to be monitored for a Gensal generator model
    enum class GensalMonitorableVariables : size_t
    {
      ir,     ///< \f$I_r\f$ Network-frame real terminal current
      ii,     ///< \f$I_i\f$ Network-frame imaginary terminal current
      p,      ///< \f$P\f$ Active power
      q,      ///< \f$Q\f$ Reactive power
      delta,  ///< \f$\delta\f$ Rotor angle
      omega,  ///< \f$\omega\f$ Speed deviation
      speed,  ///< \f$1+\omega\f$ Per-unit machine speed
      Eqp,    ///< \f$E'_q\f$ Q-axis transient voltage
      psidp,  ///< \f$\psi'_d\f$ D-axis transient flux
      psiqpp, ///< \f$\psi''_q\f$ Q-axis subtransient flux
      psidpp, ///< \f$\psi''_d\f$ D-axis subtransient flux
      vd,     ///< \f$V_d\f$ D-axis terminal voltage
      vq,     ///< \f$V_q\f$ Q-axis terminal voltage
      te,     ///< \f$T_e\f$ Electrical torque
      id,     ///< \f$I_d\f$ D-axis current
      iq,     ///< \f$I_q\f$ Q-axis current
    };

    /// Initial values for a Gensal generator model
    enum class GensalInitialValues : size_t
    {
      ir,         ///< \f$I_r\f$ Initial real terminal current into the bus on system base; defaults to zero
      ii,         ///< \f$I_i\f$ Initial imaginary terminal current into the bus on system base; defaults to zero
      in_service, ///< Initial service status; defaults to true
      pmech,      ///< \f$P_m\f$ Mechanical power on system base
      efd,        ///< \f$E_{fd}\f$ Field voltage
      speed,      ///< \f$\omega\f$ Machine speed deviation
      ifd,        ///< Machine field current
      pelec,      ///< Electrical power output
    };

    /**
     * @brief Contains modeling data for a Gensal generator model.
     *
     * @tparam real_type  Real parameter data type
     * @tparam index_type Integer parameter data type
     *
     * Integer parameters are of the same type as matrix and vector indices.
     */
    template <typename real_type, typename index_type>
    using GensalData =
        ComponentData<real_type,
                      index_type,
                      GensalParameters,
                      GensalBuses,
                      GensalSignalInputs,
                      GensalSignalOutputs,
                      GensalMonitorableVariables,
                      GensalInitialValues>;

    /// Type of the manifest of the GENSAL data
    using GensalManifest = ComponentManifest<GensalParameters,
                                             GensalBuses,
                                             GensalSignalInputs,
                                             GensalSignalOutputs,
                                             GensalMonitorableVariables,
                                             GensalInitialValues>;

    /// Units, symbols and descriptions of the GENSAL data
    inline constexpr GensalManifest GENSAL_MANIFEST{
        .class_name     = "Gensal",
        .description    = "Fifth-order salient-pole synchronous machine model",
        .parameters     = {{
            {GensalParameters::H, "s", "H", "Rotor inertia"},
            {GensalParameters::D, "p.u.", "D", "Damping coefficient"},
            {GensalParameters::Ra, "p.u.", "R_\\mathrm{a}", "Winding resistance"},
            {GensalParameters::Tdop, "s", "T'_{d0}", "Open circuit direct axis transient time constant"},
            {GensalParameters::Tdopp, "s", "T''_{d0}", "Open circuit direct axis sub-transient time constant"},
            {GensalParameters::Tqopp, "s", "T''_{q0}", "Open circuit quadrature axis sub-transient time constant"},
            {GensalParameters::Xd, "p.u.", "X_d", "Direct axis synchronous reactance"},
            {GensalParameters::Xdp, "p.u.", "X'_d", "Direct axis transient reactance"},
            {GensalParameters::Xdpp, "p.u.", "X''_d", "Direct axis sub-transient reactance"},
            {GensalParameters::Xq, "p.u.", "X_q", "Quadrature axis synchronous reactance"},
            {GensalParameters::Xl, "p.u.", "X_{\\ell}", "Stator leakage reactance"},
            {GensalParameters::S10, "p.u.", "S_{10}", "Saturation factor at 1.0 pu flux"},
            {GensalParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
            {GensalParameters::mva, "MVA", "S^\\mathrm{base}", "Machine power base"},
        }},
        .buses          = {{
            {GensalBuses::bus, "Terminal bus voltage and current-balance residuals"},
        }},
        .inputs         = {{
            {GensalSignalInputs::pmech, "Mechanical-power input on system base, held constant when unconnected"},
            {GensalSignalInputs::efd, "Field-voltage input on machine base, held constant when unconnected"},
        }},
        .outputs        = {{
            {GensalSignalOutputs::speed, "Machine speed-deviation output"},
            {GensalSignalOutputs::ifd, "Machine field current"},
            {GensalSignalOutputs::pelec, "Electrical power output, system base"},
            {GensalSignalOutputs::ir, "Terminal-current real component, system base"},
            {GensalSignalOutputs::ii, "Terminal-current imaginary component, system base"},
        }},
        .monitors       = {{
            {GensalMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {GensalMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {GensalMonitorableVariables::p, "p.u.", "Active power, system base"},
            {GensalMonitorableVariables::q, "p.u.", "Reactive power, system base"},
            {GensalMonitorableVariables::delta, "rad", "Machine internal rotor angle"},
            {GensalMonitorableVariables::omega, "p.u.", "Machine speed deviation"},
            {GensalMonitorableVariables::speed, "p.u.", "Per-unit machine speed"},
            {GensalMonitorableVariables::Eqp, "p.u.", "Quadrature-axis transient flux, machine base"},
            {GensalMonitorableVariables::psidp, "p.u.", "Direct-axis transient flux, machine base"},
            {GensalMonitorableVariables::psiqpp, "p.u.", "Total q-axis subtransient flux, machine base"},
            {GensalMonitorableVariables::psidpp, "p.u.", "Total d-axis subtransient flux, machine base"},
            {GensalMonitorableVariables::vd, "p.u.", "Machine internal voltage, d-axis, machine base"},
            {GensalMonitorableVariables::vq, "p.u.", "Machine internal voltage, q-axis, machine base"},
            {GensalMonitorableVariables::te, "p.u.", "Electrical torque, machine base"},
            {GensalMonitorableVariables::id, "p.u.", "Terminal current, d-axis, machine base"},
            {GensalMonitorableVariables::iq, "p.u.", "Terminal current, q-axis, machine base"},
        }},
        .initial_values = {{
            {GensalInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base, defaults to zero"},
            {GensalInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base, defaults to zero"},
            {GensalInitialValues::in_service, "binary", "Initial service status, defaults to true"},
            {GensalInitialValues::pmech, "p.u.", "Mechanical power on system base"},
            {GensalInitialValues::efd, "p.u.", "Field voltage"},
            {GensalInitialValues::speed, "p.u.", "Machine speed deviation"},
            {GensalInitialValues::ifd, "p.u.", "Machine field current"},
            {GensalInitialValues::pelec, "p.u.", "Electrical power output, system base"},
        }},
    };

    static_assert(GENSAL_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
