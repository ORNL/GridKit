/**
 * @file PmuData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT phasor measurement units.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `Pmu`
    enum class PmuBuses : size_t
    {
      bus, ///< Bus whose voltage is measured
    };

    /// Parameters of a `Pmu`
    enum class PmuParameters : size_t
    {
      Kp, ///< Proportional gain of the phase-locked loop [rad/(V s)]
      Ki, ///< Integral gain of the phase-locked loop [rad/(V s^2)]
    };

    /// Signal inputs of a `Pmu`
    enum class PmuSignalInputs : size_t
    {
      i, ///< Current that is measured, phases a, b and c [A]
    };

    /// Signal outputs of a `Pmu`
    enum class PmuSignalOutputs : size_t
    {
      vrms,  ///< Line-to-line RMS voltage [V]
      theta, ///< Angle [rad]
      omega, ///< Frequency [rad/s]
      p,     ///< Active power [W]
      q,     ///< Reactive power [var]
    };

    /// Monitorable variables of a `Pmu`
    enum class PmuMonitorableVariables : size_t
    {
      vms,   ///< Mean-square voltage [V^2]
      p,     ///< Active power [W]
      q,     ///< Reactive power [var]
      theta, ///< Angle [rad]
      x,     ///< Integrator state [rad/s]
      vrms,  ///< Line-to-line RMS voltage [V]
      omega, ///< Frequency [rad/s]
    };

    /// Initial values of a `Pmu`
    enum class PmuInitialValues : size_t
    {
      i,     ///< Phase currents
      vrms,  ///< Line-to-line RMS voltage
      theta, ///< Angle
      omega, ///< Frequency
      p,     ///< Active power
      q,     ///< Reactive power
    };

    /// Data of a `Pmu`
    template <typename RealT, typename IdxT>
    struct PmuData
    {
      using Parameters    = PmuParameters;
      using InitialValues = PmuInitialValues;

      RealT Kp{ZERO<RealT>};
      RealT Ki{ZERO<RealT>};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialValue(values, InitialValues::i, 3);
        requireInitialScalar(values, InitialValues::vrms);
        requireInitialScalar(values, InitialValues::theta);
        requireInitialScalar(values, InitialValues::omega);
        requireInitialScalar(values, InitialValues::p);
        requireInitialScalar(values, InitialValues::q);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Kp, &PmuData::Kp}, Parameter{Parameters::Ki, &PmuData::Ki}};
    };

    /// Type of the manifest of a `Pmu`
    using PmuManifest = ComponentManifest<PmuParameters, PmuBuses, PmuSignalInputs, PmuSignalOutputs, PmuMonitorableVariables, PmuInitialValues>;

    /// Units, symbols and descriptions of a `Pmu`
    inline constexpr PmuManifest PMU_MANIFEST{
        .class_name     = "Pmu",
        .description    = "Phasor measurement unit on a three-phase bus",
        .parameters     = {{
            {PmuParameters::Kp, "rad/(V s)", "K_P", "Proportional gain of the phase-locked loop"},
            {PmuParameters::Ki, "rad/(V s^2)", "K_I", "Integral gain of the phase-locked loop"},
        }},
        .buses          = {{
            {PmuBuses::bus, "Bus whose voltage is measured"},
        }},
        .inputs         = {{
            {PmuSignalInputs::i, "Current that is measured, phases a, b and c"},
        }},
        .outputs        = {{
            {PmuSignalOutputs::vrms, "Line-to-line RMS voltage"},
            {PmuSignalOutputs::theta, "Angle"},
            {PmuSignalOutputs::omega, "Frequency"},
            {PmuSignalOutputs::p, "Active power"},
            {PmuSignalOutputs::q, "Reactive power"},
        }},
        .monitors       = {{
            {PmuMonitorableVariables::vms, "V^2", "Mean-square voltage"},
            {PmuMonitorableVariables::p, "W", "Active power"},
            {PmuMonitorableVariables::q, "var", "Reactive power"},
            {PmuMonitorableVariables::theta, "rad", "Angle"},
            {PmuMonitorableVariables::x, "rad/s", "Integrator state"},
            {PmuMonitorableVariables::vrms, "V", "Line-to-line RMS voltage"},
            {PmuMonitorableVariables::omega, "rad/s", "Frequency"},
        }},
        .initial_values = {{
            {PmuInitialValues::i, "A", "Phase currents"},
            {PmuInitialValues::vrms, "V", "Line-to-line RMS voltage"},
            {PmuInitialValues::theta, "rad", "Angle"},
            {PmuInitialValues::omega, "rad/s", "Frequency"},
            {PmuInitialValues::p, "W", "Active power"},
            {PmuInitialValues::q, "var", "Reactive power"},
        }},
    };

    static_assert(PMU_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
