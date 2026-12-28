/**
 * @file MmcControlData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT power controls with frequency and voltage support.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of an `MmcControl`
    enum class MmcControlParameters : size_t
    {
      Imax, ///< Current limit on the system base [p.u.]
      Tf,   ///< Frequency measurement time constant [s]
      Kd,   ///< Damping gain [p.u.]
      Ki,   ///< Inertia gain [s]
      Kv,   ///< Voltage support gain [p.u.]
    };

    /// Buses of an `MmcControl`
    enum class MmcControlBuses : size_t
    {
    };

    /// Signal inputs of an `MmcControl`
    enum class MmcControlSignalInputs : size_t
    {
      vt,      ///< Terminal voltage magnitude [p.u.]
      omega,   ///< Angular frequency of the terminal voltage [rad/s]
      pref,    ///< Active-power order on the system base [p.u.]
      qref,    ///< Reactive-power order on the system base [p.u.]
      vref,    ///< Voltage reference [p.u.]
      support, ///< Share of the frequency and voltage support
    };

    /// Signal outputs of an `MmcControl`
    enum class MmcControlSignalOutputs : size_t
    {
      ipcmd, ///< Active-current order on the system base [p.u.]
      iqcmd, ///< Reactive-current order on the system base [p.u.]
    };

    /// Monitorable variables of an `MmcControl`
    enum class MmcControlMonitorableVariables : size_t
    {
      df,    ///< Measured frequency below the system frequency [p.u.]
      ipcmd, ///< Active-current order on the system base [p.u.]
      iqcmd, ///< Reactive-current order on the system base [p.u.]
    };

    /// Initial values of an `MmcControl`
    enum class MmcControlInitialValues : size_t
    {
      vt,      ///< Terminal voltage magnitude
      omega,   ///< Angular frequency of the terminal voltage
      pref,    ///< Active-power order on the system base
      qref,    ///< Reactive-power order on the system base
      vref,    ///< Voltage reference
      support, ///< Share of the frequency and voltage support
      ipcmd,   ///< Active-current order on the system base
      iqcmd,   ///< Reactive-current order on the system base
    };

    /// Contains modeling data for an `MmcControl`
    template <typename real_type, typename index_type>
    using MmcControlData =
        ComponentData<real_type,
                      index_type,
                      MmcControlParameters,
                      MmcControlBuses,
                      MmcControlSignalInputs,
                      MmcControlSignalOutputs,
                      MmcControlMonitorableVariables,
                      MmcControlInitialValues>;

    /// Type of the manifest of an `MmcControl`
    using MmcControlManifest = ComponentManifest<MmcControlParameters,
                                                 MmcControlBuses,
                                                 MmcControlSignalInputs,
                                                 MmcControlSignalOutputs,
                                                 MmcControlMonitorableVariables,
                                                 MmcControlInitialValues>;

    /// Units, symbols and descriptions of an `MmcControl`
    inline constexpr MmcControlManifest MMCCONTROL_MANIFEST{
        .class_name     = "MmcControl",
        .description    = "Power control with frequency and voltage support",
        .parameters     = {{
            {MmcControlParameters::Imax, "p.u.", "I^{\\max}", "Current limit on the system base"},
            {MmcControlParameters::Tf, "s", "T_f", "Frequency measurement time constant"},
            {MmcControlParameters::Kd, "p.u.", "K_D", "Damping gain"},
            {MmcControlParameters::Ki, "s", "K_I", "Inertia gain"},
            {MmcControlParameters::Kv, "p.u.", "K_V", "Voltage support gain"},
        }},
        .buses          = {},
        .inputs         = {{
            {MmcControlSignalInputs::vt, "Terminal voltage magnitude"},
            {MmcControlSignalInputs::omega, "Angular frequency of the terminal voltage"},
            {MmcControlSignalInputs::pref, "Active-power order on the system base"},
            {MmcControlSignalInputs::qref, "Reactive-power order on the system base"},
            {MmcControlSignalInputs::vref, "Voltage reference"},
            {MmcControlSignalInputs::support, "Share of the frequency and voltage support"},
        }},
        .outputs        = {{
            {MmcControlSignalOutputs::ipcmd, "Active-current order on the system base"},
            {MmcControlSignalOutputs::iqcmd, "Reactive-current order on the system base"},
        }},
        .monitors       = {{
            {MmcControlMonitorableVariables::df, "p.u.", "Measured frequency below the system frequency"},
            {MmcControlMonitorableVariables::ipcmd, "p.u.", "Active-current order on the system base"},
            {MmcControlMonitorableVariables::iqcmd, "p.u.", "Reactive-current order on the system base"},
        }},
        .initial_values = {{
            {MmcControlInitialValues::vt, "p.u.", "Terminal voltage magnitude"},
            {MmcControlInitialValues::omega, "rad/s", "Angular frequency of the terminal voltage"},
            {MmcControlInitialValues::pref, "p.u.", "Active-power order on the system base"},
            {MmcControlInitialValues::qref, "p.u.", "Reactive-power order on the system base"},
            {MmcControlInitialValues::vref, "p.u.", "Voltage reference"},
            {MmcControlInitialValues::support, "-", "Share of the frequency and voltage support"},
            {MmcControlInitialValues::ipcmd, "p.u.", "Active-current order on the system base"},
            {MmcControlInitialValues::iqcmd, "p.u.", "Reactive-current order on the system base"},
        }},
    };

    static_assert(MMCCONTROL_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
