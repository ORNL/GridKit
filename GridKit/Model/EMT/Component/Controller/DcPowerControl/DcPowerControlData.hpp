/**
 * @file DcPowerControlData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT DC-DC converter power controls.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `DcPowerControl`
    enum class DcPowerControlParameters : size_t
    {
      Tp, ///< Power measurement time constant [s]
      Kp, ///< Proportional gain
      Ki, ///< Integral gain [1/s]
    };

    /// Buses of a `DcPowerControl`
    enum class DcPowerControlBuses : size_t
    {
      vlow, ///< Low side of the converter, whose voltage is read
      vneg, ///< Negative rail of the DC link, whose voltage is read
    };

    /// Signal inputs of a `DcPowerControl`
    enum class DcPowerControlSignalInputs : size_t
    {
      i,    ///< Current from the low side [A]
      pref, ///< Power order from the low side on the system base [p.u.]
    };

    /// Signal outputs of a `DcPowerControl`
    enum class DcPowerControlSignalOutputs : size_t
    {
      duty, ///< Duty ratio of the upper switch
    };

    /// Monitorable variables of a `DcPowerControl`
    enum class DcPowerControlMonitorableVariables : size_t
    {
      p,    ///< Measured power from the low side on the system base [p.u.]
      x,    ///< Integral state
      duty, ///< Duty ratio of the upper switch
    };

    /// Initial values of a `DcPowerControl`
    enum class DcPowerControlInitialValues : size_t
    {
      i,    ///< Current from the low side
      pref, ///< Power order from the low side on the system base
      duty, ///< Duty ratio of the upper switch
    };

    /// Contains modeling data for a `DcPowerControl`
    template <typename real_type, typename index_type>
    using DcPowerControlData =
        ComponentData<real_type,
                      index_type,
                      DcPowerControlParameters,
                      DcPowerControlBuses,
                      DcPowerControlSignalInputs,
                      DcPowerControlSignalOutputs,
                      DcPowerControlMonitorableVariables,
                      DcPowerControlInitialValues>;

    /// Type of the manifest of a `DcPowerControl`
    using DcPowerControlManifest = ComponentManifest<DcPowerControlParameters,
                                                     DcPowerControlBuses,
                                                     DcPowerControlSignalInputs,
                                                     DcPowerControlSignalOutputs,
                                                     DcPowerControlMonitorableVariables,
                                                     DcPowerControlInitialValues>;

    /// Units, symbols and descriptions of a `DcPowerControl`
    inline constexpr DcPowerControlManifest DCPOWERCONTROL_MANIFEST{
        .class_name     = "DcPowerControl",
        .description    = "DC-DC converter power control",
        .parameters     = {{
            {DcPowerControlParameters::Tp, "s", "T_p", "Power measurement time constant"},
            {DcPowerControlParameters::Kp, "-", "K_P", "Proportional gain"},
            {DcPowerControlParameters::Ki, "1/s", "K_I", "Integral gain"},
        }},
        .buses          = {{
            {DcPowerControlBuses::vlow, "Low side of the converter, whose voltage is read"},
            {DcPowerControlBuses::vneg, "Negative rail of the DC link, whose voltage is read"},
        }},
        .inputs         = {{
            {DcPowerControlSignalInputs::i, "Current from the low side"},
            {DcPowerControlSignalInputs::pref, "Power order from the low side on the system base"},
        }},
        .outputs        = {{
            {DcPowerControlSignalOutputs::duty, "Duty ratio of the upper switch"},
        }},
        .monitors       = {{
            {DcPowerControlMonitorableVariables::p, "p.u.", "Measured power from the low side on the system base"},
            {DcPowerControlMonitorableVariables::x, "-", "Integral state"},
            {DcPowerControlMonitorableVariables::duty, "-", "Duty ratio of the upper switch"},
        }},
        .initial_values = {{
            {DcPowerControlInitialValues::i, "A", "Current from the low side"},
            {DcPowerControlInitialValues::pref, "p.u.", "Power order from the low side on the system base"},
            {DcPowerControlInitialValues::duty, "-", "Duty ratio of the upper switch"},
        }},
    };

    static_assert(DCPOWERCONTROL_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
