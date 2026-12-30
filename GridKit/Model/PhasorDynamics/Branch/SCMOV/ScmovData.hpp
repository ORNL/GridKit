/**
 * @file ScmovData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the SCMOV branch model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the SCMOV branch model.
    enum class ScmovParameters : size_t
    {
      R,       ///< \f$R\f$ Series resistance
      X,       ///< \f$X\f$ Series reactance
      kv,      ///< \f$V_\mathrm{base}\f$ Nominal bus voltage
      Icrated, ///< \f$I_\mathrm{rated}\f$ Rated capacitor current
      Icappro, ///< \f$k_\mathrm{pro}\f$ Capacitor protective level current
      Ithresh, ///< \f$k_\mathrm{th}\f$ Conduction threshold of the varistor
      Daccel,  ///< \f$D_\mathrm{accel}\f$ Acceleration factor
      Enerlim, ///< \f$E^{\max}\f$ Varistor energy limit
      Enerdly, ///< \f$T_\mathrm{DE}\f$ Bypass delay of the energy limit
      Imovlim, ///< \f$k_M\f$ Varistor current limit
      Imovdly, ///< \f$T_\mathrm{DM}\f$ Bypass delay of the varistor current limit
      Icaplim, ///< \f$k_C\f$ Capacitor current limit
      Icapdly, ///< \f$T_\mathrm{DC}\f$ Bypass delay of the capacitor current limit
      Operdly, ///< \f$T_\mathrm{oper}\f$ Operating delay
      Iinsert, ///< \f$k_\mathrm{ins}\f$ Reinsertion current
      Tinsert, ///< \f$T_\mathrm{ins}\f$ Reinsertion time
      ImovTup, ///< \f$T_M\f$ Pickup time of the varistor current limit
      IcapTup, ///< \f$T_C\f$ Pickup time of the capacitor current limit
    };

    /// Buses for the SCMOV branch model.
    enum class ScmovBuses : size_t
    {
      bus1, ///< Bus-1 terminal ID
      bus2, ///< Bus-2 terminal ID
    };

    /// Signal inputs for the SCMOV branch model.
    enum class ScmovSignalInputs : size_t
    {
    };

    /// Signal outputs for the SCMOV branch model.
    enum class ScmovSignalOutputs : size_t
    {
      ir1, ///< Optional real current into bus 1 signal ID
      ii1, ///< Optional imaginary current into bus 1 signal ID
      ir2, ///< Optional real current into bus 2 signal ID
      ii2, ///< Optional imaginary current into bus 2 signal ID
    };

    /// Variables available through the monitor interface.
    enum class ScmovMonitorableVariables : size_t
    {
      ir1,    ///< Real current into bus 1
      ii1,    ///< Imaginary current into bus 1
      ir2,    ///< Real current into bus 2
      ii2,    ///< Imaginary current into bus 2
      itot,   ///< Series current magnitude
      icap,   ///< Capacitor current magnitude
      imov,   ///< Varistor current magnitude
      energy, ///< Varistor energy
      r,      ///< Series resistance of the present mode
      x,      ///< Series reactance of the present mode
      bypass, ///< Bypass state
    };

    /// Initial values for the SCMOV branch model.
    enum class ScmovInitialValues : size_t
    {
      ir1,        ///< Initial real current into bus 1 on system base
      ii1,        ///< Initial imaginary current into bus 1 on system base
      ir2,        ///< Initial real current into bus 2 on system base
      ii2,        ///< Initial imaginary current into bus 2 on system base
      in_service, ///< Initial service status
      energy,     ///< Varistor energy
      bypass,     ///< Bypass state, 0 or 1
    };

    /**
     * @brief Model data for SCMOV: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Scmov
     */
    template <typename real_type, typename index_type>
    using ScmovData =
        ComponentData<real_type,
                      index_type,
                      ScmovParameters,
                      ScmovBuses,
                      ScmovSignalInputs,
                      ScmovSignalOutputs,
                      ScmovMonitorableVariables,
                      ScmovInitialValues>;

    /// Type of the manifest of the SCMOV data
    using ScmovManifest = ComponentManifest<ScmovParameters,
                                            ScmovBuses,
                                            ScmovSignalInputs,
                                            ScmovSignalOutputs,
                                            ScmovMonitorableVariables,
                                            ScmovInitialValues>;

    /// Units, symbols and descriptions of the SCMOV data
    inline constexpr ScmovManifest SCMOV_MANIFEST{
        .class_name     = "Scmov",
        .description    = "SCMOV is a series capacitor with a metal-oxide varistor and a bypass switch",
        .parameters     = {{
            {ScmovParameters::R, "p.u.", "R", "Series resistance"},
            {ScmovParameters::X, "p.u.", "X", "Series reactance"},
            {ScmovParameters::kv, "kV", "V_\\mathrm{base}", "Nominal bus voltage"},
            {ScmovParameters::Icrated, "A", "I_\\mathrm{rated}", "Rated capacitor current"},
            {ScmovParameters::Icappro, "-", "k_\\mathrm{pro}", "Capacitor protective level current"},
            {ScmovParameters::Ithresh, "-", "k_\\mathrm{th}", "Conduction threshold of the varistor"},
            {ScmovParameters::Daccel, "-", "D_\\mathrm{accel}", "Acceleration factor"},
            {ScmovParameters::Enerlim, "MJ", "E^{\\max}", "Varistor energy limit"},
            {ScmovParameters::Enerdly, "s", "T_\\mathrm{DE}", "Bypass delay of the energy limit"},
            {ScmovParameters::Imovlim, "-", "k_M", "Varistor current limit"},
            {ScmovParameters::Imovdly, "s", "T_\\mathrm{DM}", "Bypass delay of the varistor current limit"},
            {ScmovParameters::Icaplim, "-", "k_C", "Capacitor current limit"},
            {ScmovParameters::Icapdly, "s", "T_\\mathrm{DC}", "Bypass delay of the capacitor current limit"},
            {ScmovParameters::Operdly, "s", "T_\\mathrm{oper}", "Operating delay"},
            {ScmovParameters::Iinsert, "-", "k_\\mathrm{ins}", "Reinsertion current"},
            {ScmovParameters::Tinsert, "s", "T_\\mathrm{ins}", "Reinsertion time"},
            {ScmovParameters::ImovTup, "s", "T_M", "Pickup time of the varistor current limit"},
            {ScmovParameters::IcapTup, "s", "T_C", "Pickup time of the capacitor current limit"},
        }},
        .buses          = {{
            {ScmovBuses::bus1, "Bus-1 terminal"},
            {ScmovBuses::bus2, "Bus-2 terminal"},
        }},
        .inputs         = {},
        .outputs        = {{
            {ScmovSignalOutputs::ir1, "Real current into bus 1"},
            {ScmovSignalOutputs::ii1, "Imaginary current into bus 1"},
            {ScmovSignalOutputs::ir2, "Real current into bus 2"},
            {ScmovSignalOutputs::ii2, "Imaginary current into bus 2"},
        }},
        .monitors       = {{
            {ScmovMonitorableVariables::ir1, "p.u.", "Real current into bus 1"},
            {ScmovMonitorableVariables::ii1, "p.u.", "Imaginary current into bus 1"},
            {ScmovMonitorableVariables::ir2, "p.u.", "Real current into bus 2"},
            {ScmovMonitorableVariables::ii2, "p.u.", "Imaginary current into bus 2"},
            {ScmovMonitorableVariables::itot, "p.u.", "Series current magnitude"},
            {ScmovMonitorableVariables::icap, "p.u.", "Capacitor current magnitude"},
            {ScmovMonitorableVariables::imov, "p.u.", "Varistor current magnitude"},
            {ScmovMonitorableVariables::energy, "MJ", "Varistor energy"},
            {ScmovMonitorableVariables::r, "p.u.", "Series resistance of the present mode"},
            {ScmovMonitorableVariables::x, "p.u.", "Series reactance of the present mode"},
            {ScmovMonitorableVariables::bypass, "-", "Bypass state"},
        }},
        .initial_values = {{
            {ScmovInitialValues::ir1, "p.u.", "Initial real current into bus 1 on system base"},
            {ScmovInitialValues::ii1, "p.u.", "Initial imaginary current into bus 1 on system base"},
            {ScmovInitialValues::ir2, "p.u.", "Initial real current into bus 2 on system base"},
            {ScmovInitialValues::ii2, "p.u.", "Initial imaginary current into bus 2 on system base"},
            {ScmovInitialValues::in_service, "boolean", "Initial service status"},
            {ScmovInitialValues::energy, "MJ", "Varistor energy"},
            {ScmovInitialValues::bypass, "-", "Bypass state, 0 or 1"},
        }},
    };

    static_assert(SCMOV_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
