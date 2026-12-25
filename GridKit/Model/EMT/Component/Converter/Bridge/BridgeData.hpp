/**
 * @file BridgeData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT two-level converters.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `Bridge`
    enum class BridgeBuses : size_t
    {
      bus,  ///< Bus of the grid-side inductors, phases a, b and c
      vpos, ///< Positive rail of the DC link
      vneg, ///< Negative rail of the DC link
    };

    /// Parameters of a `Bridge`
    enum class BridgeParameters : size_t
    {
      Np,  ///< Number of identical converters in parallel at the bus, each with its own DC link
      Rs,  ///< Converter-side resistance [ohm]
      Ls,  ///< Converter-side inductance [H]
      C,   ///< Filter capacitance [F]
      G,   ///< Conductance in parallel with the filter capacitor [S]
      Rd,  ///< Damping resistance in series with the filter capacitor [ohm]
      Rg,  ///< Grid-side resistance [ohm]
      Lg,  ///< Grid-side inductance [H]
      pwm, ///< Pulse-width modulation
    };

    /// Signal inputs of a `Bridge`
    enum class BridgeSignalInputs : size_t
    {
      theta, ///< Angle of the d axis [rad]
      mdq,   ///< Modulation signals, d then q
    };

    /// Signal outputs of a `Bridge`, of one converter
    enum class BridgeSignalOutputs : size_t
    {
      ig,   ///< Grid-side currents into the bus, size 3 [A]
      idq,  ///< Converter-side currents, d then q [A]
      vodq, ///< Capacitor voltages, d then q [V]
    };

    /// Monitorable variables of a `Bridge`, of one converter
    enum class BridgeMonitorableVariables : size_t
    {
      i,    ///< Converter-side currents, size 3 [A]
      vo,   ///< Capacitor voltages, size 3 [V]
      ig,   ///< Grid-side currents into the bus, size 3 [A]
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
      ig,    ///< Grid-side currents into the bus
      idq,   ///< Converter-side currents, d then q
      vodq,  ///< Capacitor voltages, d then q
    };

    /// Data of a `Bridge`
    template <typename RealT, typename IdxT>
    struct BridgeData
    {
      using Parameters    = BridgeParameters;
      using InitialValues = BridgeInitialValues;

      static constexpr size_t LEGS{3}; ///< Number of legs

      IdxT                 Np{1};
      RealT                Rs{ZERO<RealT>};
      RealT                Ls{ZERO<RealT>};
      RealT                C{ZERO<RealT>};
      RealT                G{ZERO<RealT>};
      RealT                Rd{ZERO<RealT>};
      RealT                Rg{ZERO<RealT>};
      RealT                Lg{ZERO<RealT>};
      PwmData<RealT, IdxT> pwm;

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalar(values, InitialValues::theta);
        requireInitialValue(values, InitialValues::mdq, 2);
        requireInitialValue(values, InitialValues::i, LEGS);
        requireInitialValue(values, InitialValues::vo, LEGS);
        requireInitialValue(values, InitialValues::ig, LEGS);
        requireInitialValue(values, InitialValues::idq, 2);
        requireInitialValue(values, InitialValues::vodq, 2);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Np, &BridgeData::Np},
                                             Parameter{Parameters::Rs, &BridgeData::Rs},
                                             Parameter{Parameters::Ls, &BridgeData::Ls},
                                             Parameter{Parameters::C, &BridgeData::C},
                                             Parameter{Parameters::G, &BridgeData::G},
                                             Parameter{Parameters::Rd, &BridgeData::Rd},
                                             Parameter{Parameters::Rg, &BridgeData::Rg},
                                             Parameter{Parameters::Lg, &BridgeData::Lg},
                                             Parameter{Parameters::pwm, &BridgeData::pwm}};
    };

    /// Type of the manifest of a `Bridge`
    using BridgeManifest = ComponentManifest<BridgeParameters, BridgeBuses, BridgeSignalInputs, BridgeSignalOutputs, BridgeMonitorableVariables, BridgeInitialValues>;

    /// Units, symbols and descriptions of a `Bridge`
    inline constexpr BridgeManifest BRIDGE_MANIFEST{
        .class_name     = "Bridge",
        .description    = "Three-phase two-level converter with an LCL filter",
        .parameters     = {{
            {BridgeParameters::Np, "-", "N_p", "Number of identical converters in parallel at the bus, each with its own DC link"},
            {BridgeParameters::Rs, "ohm", "R_s", "Converter-side resistance"},
            {BridgeParameters::Ls, "H", "L_s", "Converter-side inductance"},
            {BridgeParameters::C, "F", "C", "Filter capacitance"},
            {BridgeParameters::G, "S", "G", "Conductance in parallel with the filter capacitor"},
            {BridgeParameters::Rd, "ohm", "R_d", "Damping resistance in series with the filter capacitor"},
            {BridgeParameters::Rg, "ohm", "R_g", "Grid-side resistance"},
            {BridgeParameters::Lg, "H", "L_g", "Grid-side inductance"},
            {BridgeParameters::pwm, "-", "\\mathbf{p}", "Pulse-width modulation"},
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
