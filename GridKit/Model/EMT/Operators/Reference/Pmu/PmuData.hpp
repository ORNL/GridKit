/**
 * @file PmuData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT phasor measurement units.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `Pmu`
    enum class PmuParameters : size_t
    {
      Kp, ///< Proportional gain of the phase-locked loop [rad/(V s)]
      Ki, ///< Integral gain of the phase-locked loop [rad/(V s^2)]
    };

    /// Buses of a `Pmu`
    enum class PmuBuses : size_t
    {
      bus, ///< Bus whose voltage is measured
    };

    /// Signal inputs of a `Pmu`
    enum class PmuSignalInputs : size_t
    {
      i, ///< Current that is measured, phases a, b and c [A]
    };

    /// Signal outputs of a `Pmu`
    enum class PmuSignalOutputs : size_t
    {
      vrms,  ///< Line-to-line RMS voltage [p.u.]
      theta, ///< Angle [rad]
      omega, ///< Angular frequency [rad/s]
      freq,  ///< Frequency [p.u.]
      p,     ///< Active power on the system base [p.u.]
      q,     ///< Reactive power on the system base [p.u.]
    };

    /// Monitorable variables of a `Pmu`
    enum class PmuMonitorableVariables : size_t
    {
      vms,   ///< Mean-square voltage [p.u.]
      p,     ///< Active power on the system base [p.u.]
      q,     ///< Reactive power on the system base [p.u.]
      theta, ///< Angle [rad]
      x,     ///< Integrator state [rad/s]
      vrms,  ///< Line-to-line RMS voltage [p.u.]
      omega, ///< Angular frequency [rad/s]
      freq,  ///< Frequency [p.u.]
    };

    /// Initial values of a `Pmu`
    enum class PmuInitialValues : size_t
    {
      i,     ///< Phase currents
      vrms,  ///< Line-to-line RMS voltage
      theta, ///< Angle
      omega, ///< Angular frequency
      freq,  ///< Frequency in per unit
      p,     ///< Active power
      q,     ///< Reactive power
    };

    /// Contains modeling data for a `Pmu`
    template <typename real_type, typename index_type>
    using PmuData =
        ComponentData<real_type,
                      index_type,
                      PmuParameters,
                      PmuBuses,
                      PmuSignalInputs,
                      PmuSignalOutputs,
                      PmuMonitorableVariables,
                      PmuInitialValues>;

    /// Type of the manifest of a `Pmu`
    using PmuManifest = ComponentManifest<PmuParameters,
                                          PmuBuses,
                                          PmuSignalInputs,
                                          PmuSignalOutputs,
                                          PmuMonitorableVariables,
                                          PmuInitialValues>;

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
            {PmuSignalOutputs::omega, "Angular frequency"},
            {PmuSignalOutputs::freq, "Frequency in per unit of the system frequency"},
            {PmuSignalOutputs::p, "Active power on the system base"},
            {PmuSignalOutputs::q, "Reactive power on the system base"},
        }},
        .monitors       = {{
            {PmuMonitorableVariables::vms, "p.u.", "Mean-square voltage"},
            {PmuMonitorableVariables::p, "p.u.", "Active power on the system base"},
            {PmuMonitorableVariables::q, "p.u.", "Reactive power on the system base"},
            {PmuMonitorableVariables::theta, "rad", "Angle"},
            {PmuMonitorableVariables::x, "rad/s", "Integrator state"},
            {PmuMonitorableVariables::vrms, "p.u.", "Line-to-line RMS voltage"},
            {PmuMonitorableVariables::omega, "rad/s", "Angular frequency"},
            {PmuMonitorableVariables::freq, "p.u.", "Frequency"},
        }},
        .initial_values = {{
            {PmuInitialValues::i, "A", "Phase currents"},
            {PmuInitialValues::vrms, "p.u.", "Line-to-line RMS voltage"},
            {PmuInitialValues::theta, "rad", "Angle"},
            {PmuInitialValues::omega, "rad/s", "Angular frequency"},
            {PmuInitialValues::freq, "p.u.", "Frequency"},
            {PmuInitialValues::p, "p.u.", "Active power on the system base"},
            {PmuInitialValues::q, "p.u.", "Reactive power on the system base"},
        }},
    };

    static_assert(PMU_MANIFEST.complete() && PMU_MANIFEST.signalsComplete());
  } // namespace EMT
} // namespace GridKit
