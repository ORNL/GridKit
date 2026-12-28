/**
 * @file BridgeData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT two-level converters.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `Bridge`
    enum class BridgeParameters : size_t
    {
      Np,        ///< Number of identical converters in parallel at the bus, each with its own DC link
      Rs,        ///< Converter-side resistance [ohm]
      Ls,        ///< Converter-side inductance [H]
      C,         ///< Filter capacitance [F]
      G,         ///< Conductance in parallel with the filter capacitor [S]
      Rd,        ///< Damping resistance in series with the filter capacitor [ohm]
      Rg,        ///< Grid-side resistance [ohm]
      Lg,        ///< Grid-side inductance [H]
      fc,        ///< Carrier frequency [Hz]
      alignment, ///< Position of the pulse in the carrier period, from 0 to 1
      injection, ///< Whether the legs add a zero-sequence signal
      k0,        ///< Share of the zero state given to the upper switches
      mu,        ///< Smoothing scale of the switching edges [1/s]
    };

    /// Buses of a `Bridge`
    enum class BridgeBuses : size_t
    {
      bus,  ///< Bus of the grid-side inductors, phases a, b and c
      vpos, ///< Positive rail of the DC link
      vneg, ///< Negative rail of the DC link
    };

    /// Signal inputs of a `Bridge`
    enum class BridgeSignalInputs : size_t
    {
      theta, ///< Angle of the d axis [rad]
      mdq,   ///< Modulation signals, d then q
    };

    /// Signal outputs of a `Bridge`
    enum class BridgeSignalOutputs : size_t
    {
      ig,   ///< Grid-side currents into the bus, of one converter [A]
      idq,  ///< Converter-side currents, d then q [A]
      vodq, ///< Capacitor voltages, d then q [V]
    };

    /// Monitorable variables of a `Bridge`
    enum class BridgeMonitorableVariables : size_t
    {
      i,    ///< Converter-side currents [A]
      vo,   ///< Capacitor voltages [V]
      ig,   ///< Grid-side currents into the bus, of one converter [A]
      s,    ///< Switching function of the upper switch of each leg
      idq,  ///< Converter-side currents, d then q [A]
      vodq, ///< Capacitor voltages, d then q [V]
    };

    /// Initial values of a `Bridge`
    enum class BridgeInitialValues : size_t
    {
      theta, ///< Angle of the d axis
      mdq,   ///< Modulation signals, d then q
      i,     ///< Converter-side currents
      vo,    ///< Capacitor voltages
      ig,    ///< Grid-side currents into the bus, of one converter
      idq,   ///< Converter-side currents, d then q
      vodq,  ///< Capacitor voltages, d then q
    };

    /// Contains modeling data for a `Bridge`
    template <typename real_type, typename index_type>
    using BridgeData =
        ComponentData<real_type,
                      index_type,
                      BridgeParameters,
                      BridgeBuses,
                      BridgeSignalInputs,
                      BridgeSignalOutputs,
                      BridgeMonitorableVariables,
                      BridgeInitialValues>;

    /// Type of the manifest of a `Bridge`
    using BridgeManifest = ComponentManifest<BridgeParameters,
                                             BridgeBuses,
                                             BridgeSignalInputs,
                                             BridgeSignalOutputs,
                                             BridgeMonitorableVariables,
                                             BridgeInitialValues>;

    /// Units, symbols and descriptions of a `Bridge`
    inline constexpr BridgeManifest BRIDGE_MANIFEST{
        .class_name     = "Bridge",
        .description    = "Three-phase two-level converter with an LCL filter",
        .parameters     = {{
            {BridgeParameters::Np, "-", "N_p", "Number of identical converters in parallel at the bus, each with its own DC link"},
            {BridgeParameters::Rs, "\\Omega", "R_s", "Converter-side resistance"},
            {BridgeParameters::Ls, "H", "L_s", "Converter-side inductance"},
            {BridgeParameters::C, "F", "C", "Filter capacitance"},
            {BridgeParameters::G, "S", "G", "Conductance in parallel with the filter capacitor"},
            {BridgeParameters::Rd, "\\Omega", "R_d", "Damping resistance in series with the filter capacitor"},
            {BridgeParameters::Rg, "\\Omega", "R_g", "Grid-side resistance"},
            {BridgeParameters::Lg, "H", "L_g", "Grid-side inductance"},
            {BridgeParameters::fc, "Hz", "f_{\\mathrm{c}}", "Carrier frequency"},
            {BridgeParameters::alignment, "-", "\\alpha", "Position of the pulse in the carrier period, from 0 to 1"},
            {BridgeParameters::injection, "-", "\\mathrm{injection}", "Whether the legs add a zero-sequence signal"},
            {BridgeParameters::k0, "-", "k_0", "Share of the zero state given to the upper switches"},
            {BridgeParameters::mu, "1/s", "\\mu", "Smoothing scale of the switching edges"},
        }},
        .buses          = {{
            {BridgeBuses::bus, "Bus of the grid-side inductors, phases a, b and c"},
            {BridgeBuses::vpos, "Positive rail of the DC link"},
            {BridgeBuses::vneg, "Negative rail of the DC link"},
        }},
        .inputs         = {{
            {BridgeSignalInputs::theta, "Angle of the d axis"},
            {BridgeSignalInputs::mdq, "Modulation signals, d then q"},
        }},
        .outputs        = {{
            {BridgeSignalOutputs::ig, "Grid-side currents into the bus, of one converter"},
            {BridgeSignalOutputs::idq, "Converter-side currents, d then q"},
            {BridgeSignalOutputs::vodq, "Capacitor voltages, d then q"},
        }},
        .monitors       = {{
            {BridgeMonitorableVariables::i, "A", "Converter-side currents"},
            {BridgeMonitorableVariables::vo, "V", "Capacitor voltages"},
            {BridgeMonitorableVariables::ig, "A", "Grid-side currents into the bus, of one converter"},
            {BridgeMonitorableVariables::s, "-", "Switching function of the upper switch of each leg"},
            {BridgeMonitorableVariables::idq, "A", "Converter-side currents, d then q"},
            {BridgeMonitorableVariables::vodq, "V", "Capacitor voltages, d then q"},
        }},
        .initial_values = {{
            {BridgeInitialValues::theta, "rad", "Angle of the d axis"},
            {BridgeInitialValues::mdq, "-", "Modulation signals, d then q"},
            {BridgeInitialValues::i, "A", "Converter-side currents"},
            {BridgeInitialValues::vo, "V", "Capacitor voltages"},
            {BridgeInitialValues::ig, "A", "Grid-side currents into the bus, of one converter"},
            {BridgeInitialValues::idq, "A", "Converter-side currents, d then q"},
            {BridgeInitialValues::vodq, "V", "Capacitor voltages, d then q"},
        }},
    };

    static_assert(BRIDGE_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
