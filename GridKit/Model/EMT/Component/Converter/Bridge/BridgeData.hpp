/**
 * @file BridgeData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT converter bridges.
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
    /// Terminals of a `Bridge`
    enum class BridgeBuses : size_t
    {
      bus,  ///< Bus of the grid-side filter, phases a, b and c
      vpos, ///< Positive DC terminal
      vneg, ///< Negative DC terminal
    };

    /// Inputs of a `Bridge`
    enum class BridgeInputs : size_t
    {
      theta, ///< \f$\theta\f$ Angle of the dq coordinates [rad]
      mdq,   ///< \f$\mathbf{m}_\mathrm{dq}\f$ Modulation signals, d then q
    };

    /// Parameters of a `Bridge`
    enum class BridgeParameters : size_t
    {
      N,   ///< \f$N\f$ Number of legs
      Rs,  ///< \f$R_\mathrm{s}\f$ Converter-side resistance [Ohm]
      Ls,  ///< \f$L_\mathrm{s}\f$ Converter-side inductance [H]
      C,   ///< \f$C\f$ Filter capacitance [F]
      G,   ///< Conductance in parallel with the filter capacitor [S]
      Rd,  ///< Damping resistance in series with the capacitor [Ohm]
      Rg,  ///< \f$R_g\f$ Grid-side resistance [Ohm]
      Lg,  ///< \f$L_g\f$ Grid-side inductance [H]
      pwm, ///< \f$\mathbf{p}\f$ Pulse-width modulation
    };

    enum class BridgeInternalVariables : size_t
    {
      i,    ///< \f$\mathbf{i}\f$ Converter-side currents, size 3 [A]
      vo,   ///< \f$\mathbf{v}_\mathrm{o}\f$ Capacitor voltages, size 3 [V]
      ig,   ///< \f$\mathbf{i}_g\f$ Grid-side currents, size 3 [A]
      s,    ///< Upper switch functions, size 3
      idq,  ///< \f$\mathbf{i}_\mathrm{dq}\f$ Converter-side currents, d then q [A]
      vodq, ///< \f$\mathbf{v}_\mathrm{o,dq}\f$ Capacitor voltages, d then q [V]
    };

    enum class BridgeInitialValues : size_t
    {
      i,
      vo,
      ig,
      theta,
      mdq,
    };

    /// Data of a `Bridge`
    template <typename RealT, typename IdxT>
    struct BridgeData
    {
      using InitialValues = BridgeInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      using Parameters = BridgeParameters;

      IdxT                 N{0};
      RealT                Rs{ZERO<RealT>};
      RealT                Ls{ZERO<RealT>};
      RealT                C{ZERO<RealT>};
      RealT                G{ZERO<RealT>};
      RealT                Rd{ZERO<RealT>};
      RealT                Rg{ZERO<RealT>};
      RealT                Lg{ZERO<RealT>};
      PwmData<RealT, IdxT> pwm;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &BridgeData::N},
                                             Parameter{Parameters::Rs, &BridgeData::Rs},
                                             Parameter{Parameters::Ls, &BridgeData::Ls},
                                             Parameter{Parameters::C, &BridgeData::C},
                                             Parameter{Parameters::G, &BridgeData::G},
                                             Parameter{Parameters::Rd, &BridgeData::Rd},
                                             Parameter{Parameters::Rg, &BridgeData::Rg},
                                             Parameter{Parameters::Lg, &BridgeData::Lg},
                                             Parameter{Parameters::pwm, &BridgeData::pwm}};
    };

    using BridgeManifest = ComponentManifest<BridgeParameters, BridgeBuses, BridgeInputs, Utilities::EmptyEnum, BridgeInternalVariables, BridgeInitialValues>;

    inline constexpr BridgeManifest BRIDGE_MANIFEST{
        .class_name     = "Bridge",
        .description    = "Three-phase two-level bridge with an LCL filter",
        .parameters     = {{
            {BridgeParameters::N, "-", "N", "Number of legs"},
            {BridgeParameters::Rs, "ohm", "R_s", "Converter-side resistance"},
            {BridgeParameters::Ls, "H", "L_s", "Converter-side inductance"},
            {BridgeParameters::C, "F", "C", "Filter capacitance"},
            {BridgeParameters::G, "S", "G", "Filter shunt conductance"},
            {BridgeParameters::Rd, "ohm", "R_d", "Capacitor damping resistance"},
            {BridgeParameters::Rg, "ohm", "R_g", "Grid-side resistance"},
            {BridgeParameters::Lg, "H", "L_g", "Grid-side inductance"},
            {BridgeParameters::pwm, "-", "PWM", "Pulse-width modulation"},
        }},
        .buses          = {{
            {BridgeBuses::bus, "Three-phase AC bus"},
            {BridgeBuses::vpos, "Positive DC terminal"},
            {BridgeBuses::vneg, "Negative DC terminal"},
        }},
        .inputs         = {{
            {BridgeInputs::theta, "Angle of the rotating frame"},
            {BridgeInputs::mdq, "Modulation signals, d then q"},
        }},
        .outputs        = {},
        .variables      = {{
            {BridgeInternalVariables::i, "A", "Converter-side currents"},
            {BridgeInternalVariables::vo, "V", "Filter capacitor voltages"},
            {BridgeInternalVariables::ig, "A", "Grid current injections"},
            {BridgeInternalVariables::s, "-", "Upper switch functions"},
            {BridgeInternalVariables::idq, "A", "Converter-side currents in dq"},
            {BridgeInternalVariables::vodq, "V", "Filter capacitor voltages in dq"},
        }},
        .initial_values = {{
            {BridgeInitialValues::i, "A", "Converter-side currents"},
            {BridgeInitialValues::vo, "V", "Filter capacitor voltages"},
            {BridgeInitialValues::ig, "A", "Grid current injections"},
            {BridgeInitialValues::theta, "rad", "Angle of the rotating frame"},
            {BridgeInitialValues::mdq, "-", "Modulation signals"},
        }},
    };
    static_assert(BRIDGE_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
