/**
 * @file PmuData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT phasor measurement units.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pll/PllData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Inputs of a `Pmu`
    enum class PmuInputs : size_t
    {
      v,   ///< Voltage that is measured, phases a, b and c [V]
      i,   ///< Current that is measured, phases a, b and c [A]
      pll, ///< Angle and integrator state of submodel `pll`, which the unit connects
    };

    /// Outputs of a `Pmu`, each of size 1
    enum class PmuOutputs : size_t
    {
      vrms,  ///< Line-to-line RMS voltage [V]
      theta, ///< Angle [rad]
      omega, ///< Frequency [rad/s]
    };

    /// Parameters of a `Pmu`
    enum class PmuParameters : size_t
    {
      pll, ///< Phase-locked loop
    };

    /// Internal variables of a `Pmu`, each of size 1
    enum class PmuInternalVariables : size_t
    {
      vms, ///< Mean-square voltage [V^2]
      p,   ///< Active power [W]
      q,   ///< Reactive power [var]
    };

    enum class PmuInitialValues : size_t
    {
      v,
      theta,
      omega,
      i,
      vrms,
      p,
      q,
    };

    /// Data of a `Pmu`
    template <typename RealT, typename IdxT>
    struct PmuData
    {
      using InitialValues = PmuInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      using Parameters = PmuParameters;

      PllData<RealT, IdxT> pll;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::pll, &PmuData::pll}};
    };

    /// Type of the manifest of a `Pmu`
    using PmuManifest = ComponentManifest<PmuParameters, Utilities::EmptyEnum, PmuInputs, PmuOutputs, PmuInternalVariables, PmuInitialValues>;

    /// Units, symbols and descriptions of a `Pmu`
    inline constexpr PmuManifest PMU_MANIFEST{
        .class_name     = "Pmu",
        .description    = "Phasor measurement unit on a three-phase bus",
        .parameters     = {{
            {PmuParameters::pll, "-", "\\mathrm{pll}", "Phase-locked loop"},
        }},
        .buses          = {},
        .inputs         = {{
            {PmuInputs::v, "Voltage that is measured, phases a, b and c"},
            {PmuInputs::i, "Current that is measured, phases a, b and c"},
            {PmuInputs::pll, "Angle and integrator state of submodel pll"},
        }},
        .outputs        = {{
            {PmuOutputs::vrms, "Line-to-line RMS voltage"},
            {PmuOutputs::theta, "Angle"},
            {PmuOutputs::omega, "Frequency"},
        }},
        .variables      = {{
            {PmuInternalVariables::vms, "V^2", "Mean-square voltage"},
            {PmuInternalVariables::p, "W", "Active power"},
            {PmuInternalVariables::q, "var", "Reactive power"},
        }},
        .initial_values = {{
            {PmuInitialValues::v, "V", "Phase voltages"},
            {PmuInitialValues::theta, "rad", "Angle"},
            {PmuInitialValues::omega, "rad/s", "Angular frequency"},
            {PmuInitialValues::i, "A", "Phase currents"},
            {PmuInitialValues::vrms, "V", "Line-to-line RMS voltage"},
            {PmuInitialValues::p, "W", "Active power"},
            {PmuInitialValues::q, "var", "Reactive power"},
        }},
    };

    static_assert(PMU_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
