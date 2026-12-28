/**
 * @file MpptData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT maximum power point tracking.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of an `Mppt`
    enum class MpptParameters : size_t
    {
      Tp,   ///< Voltage and power measurement time constant [s]
      Veps, ///< Voltage ripple below which the slope of the power is attenuated [V]
      Km,   ///< Tracking gain [V^2/s]
      Kp,   ///< Voltage proportional gain [p.u./V]
      Ki,   ///< Voltage integral gain [p.u./(V s)]
    };

    /// Buses of an `Mppt`
    enum class MpptBuses : size_t
    {
      vpos, ///< Positive terminal of the array, whose voltage is read
      vneg, ///< Negative terminal of the array, whose voltage is read
    };

    /// Signal inputs of an `Mppt`
    enum class MpptSignalInputs : size_t
    {
      i, ///< Current of the array [A]
    };

    /// Signal outputs of an `Mppt`
    enum class MpptSignalOutputs : size_t
    {
      pref, ///< Power order on the system base [p.u.]
    };

    /// Monitorable variables of an `Mppt`
    enum class MpptMonitorableVariables : size_t
    {
      v,    ///< Measured voltage of the array [V]
      p,    ///< Measured power of the array on the system base [p.u.]
      vref, ///< Voltage reference [V]
      x,    ///< Integral state [p.u.]
      pref, ///< Power order on the system base [p.u.]
    };

    /// Initial values of an `Mppt`
    enum class MpptInitialValues : size_t
    {
      i,    ///< Current of the array
      pref, ///< Power order on the system base
    };

    /// Contains modeling data for an `Mppt`
    template <typename real_type, typename index_type>
    using MpptData =
        ComponentData<real_type,
                      index_type,
                      MpptParameters,
                      MpptBuses,
                      MpptSignalInputs,
                      MpptSignalOutputs,
                      MpptMonitorableVariables,
                      MpptInitialValues>;

    /// Type of the manifest of an `Mppt`
    using MpptManifest = ComponentManifest<MpptParameters,
                                           MpptBuses,
                                           MpptSignalInputs,
                                           MpptSignalOutputs,
                                           MpptMonitorableVariables,
                                           MpptInitialValues>;

    /// Units, symbols and descriptions of an `Mppt`
    inline constexpr MpptManifest MPPT_MANIFEST{
        .class_name     = "Mppt",
        .description    = "Maximum power point tracking of a photovoltaic array",
        .parameters     = {{
            {MpptParameters::Tp, "s", "T_p", "Voltage and power measurement time constant"},
            {MpptParameters::Veps, "V", "V_\\epsilon", "Voltage ripple below which the slope of the power is attenuated"},
            {MpptParameters::Km, "V^2/s", "K_m", "Tracking gain"},
            {MpptParameters::Kp, "p.u./V", "K_P", "Voltage proportional gain"},
            {MpptParameters::Ki, "p.u./(V s)", "K_I", "Voltage integral gain"},
        }},
        .buses          = {{
            {MpptBuses::vpos, "Positive terminal of the array, whose voltage is read"},
            {MpptBuses::vneg, "Negative terminal of the array, whose voltage is read"},
        }},
        .inputs         = {{
            {MpptSignalInputs::i, "Current of the array"},
        }},
        .outputs        = {{
            {MpptSignalOutputs::pref, "Power order on the system base"},
        }},
        .monitors       = {{
            {MpptMonitorableVariables::v, "V", "Measured voltage of the array"},
            {MpptMonitorableVariables::p, "p.u.", "Measured power of the array on the system base"},
            {MpptMonitorableVariables::vref, "V", "Voltage reference"},
            {MpptMonitorableVariables::x, "p.u.", "Integral state"},
            {MpptMonitorableVariables::pref, "p.u.", "Power order on the system base"},
        }},
        .initial_values = {{
            {MpptInitialValues::i, "A", "Current of the array"},
            {MpptInitialValues::pref, "p.u.", "Power order on the system base"},
        }},
    };

    static_assert(MPPT_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
