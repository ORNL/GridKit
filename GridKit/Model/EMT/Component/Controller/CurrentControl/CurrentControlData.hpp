/**
 * @file CurrentControlData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT converter current controls.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `CurrentControl`
    enum class CurrentControlParameters : size_t
    {
      V,    ///< Rated line-to-line RMS voltage [V]
      Kp,   ///< Proportional gain [ohm]
      Ki,   ///< Integral gain [ohm/s]
      L,    ///< Inductance whose coupling is canceled [H]
      C,    ///< Filter capacitance whose current is added to the orders [F]
      G,    ///< Filter conductance whose current is added to the orders [S]
      Tv,   ///< Voltage measurement time constant, or zero [s]
      Mmax, ///< Largest modulation signal
    };

    /// Buses of a `CurrentControl`
    enum class CurrentControlBuses : size_t
    {
      vpos, ///< Positive rail of the DC link, whose voltage is read
      vneg, ///< Negative rail of the DC link, whose voltage is read
    };

    /// Signal inputs of a `CurrentControl`
    enum class CurrentControlSignalInputs : size_t
    {
      vdq,   ///< Voltages beyond the inductor, d then q [V]
      idq,   ///< Inductor currents, d then q [A]
      omega, ///< Angular frequency of the axes [rad/s]
      ipcmd, ///< Active-current order on the system base [p.u.]
      iqcmd, ///< Reactive-current order on the system base [p.u.]
    };

    /// Signal outputs of a `CurrentControl`
    enum class CurrentControlSignalOutputs : size_t
    {
      mdq, ///< Modulation signals, d then q
    };

    /// Monitorable variables of a `CurrentControl`
    enum class CurrentControlMonitorableVariables : size_t
    {
      xdq, ///< Integral states, d then q [V]
      vf,  ///< Measured voltages, d then q [V]
      mdq, ///< Modulation signals, d then q
    };

    /// Initial values of a `CurrentControl`
    enum class CurrentControlInitialValues : size_t
    {
      vdq,   ///< Voltages beyond the inductor, d then q
      idq,   ///< Inductor currents, d then q
      omega, ///< Angular frequency of the axes
      ipcmd, ///< Active-current order on the system base
      iqcmd, ///< Reactive-current order on the system base
      mdq,   ///< Modulation signals, d then q
    };

    /// Contains modeling data for a `CurrentControl`
    template <typename real_type, typename index_type>
    using CurrentControlData =
        ComponentData<real_type,
                      index_type,
                      CurrentControlParameters,
                      CurrentControlBuses,
                      CurrentControlSignalInputs,
                      CurrentControlSignalOutputs,
                      CurrentControlMonitorableVariables,
                      CurrentControlInitialValues>;

    /// Type of the manifest of a `CurrentControl`
    using CurrentControlManifest = ComponentManifest<CurrentControlParameters,
                                                     CurrentControlBuses,
                                                     CurrentControlSignalInputs,
                                                     CurrentControlSignalOutputs,
                                                     CurrentControlMonitorableVariables,
                                                     CurrentControlInitialValues>;

    /// Units, symbols and descriptions of a `CurrentControl`
    inline constexpr CurrentControlManifest CURRENTCONTROL_MANIFEST{
        .class_name     = "CurrentControl",
        .description    = "Converter current control on the d and q axes",
        .parameters     = {{
            {CurrentControlParameters::V, "V", "V", "Rated line-to-line RMS voltage"},
            {CurrentControlParameters::Kp, "\\Omega", "K_P", "Proportional gain"},
            {CurrentControlParameters::Ki, "\\Omega/s", "K_I", "Integral gain"},
            {CurrentControlParameters::L, "H", "L", "Inductance whose coupling is canceled"},
            {CurrentControlParameters::C, "F", "C", "Filter capacitance whose current is added to the orders"},
            {CurrentControlParameters::G, "S", "G", "Filter conductance whose current is added to the orders"},
            {CurrentControlParameters::Tv, "s", "T_v", "Voltage measurement time constant, or zero"},
            {CurrentControlParameters::Mmax, "-", "M^{\\max}", "Largest modulation signal"},
        }},
        .buses          = {{
            {CurrentControlBuses::vpos, "Positive rail of the DC link, whose voltage is read"},
            {CurrentControlBuses::vneg, "Negative rail of the DC link, whose voltage is read"},
        }},
        .inputs         = {{
            {CurrentControlSignalInputs::vdq, "Voltages beyond the inductor, d then q"},
            {CurrentControlSignalInputs::idq, "Inductor currents, d then q"},
            {CurrentControlSignalInputs::omega, "Angular frequency of the axes"},
            {CurrentControlSignalInputs::ipcmd, "Active-current order on the system base"},
            {CurrentControlSignalInputs::iqcmd, "Reactive-current order on the system base"},
        }},
        .outputs        = {{
            {CurrentControlSignalOutputs::mdq, "Modulation signals, d then q"},
        }},
        .monitors       = {{
            {CurrentControlMonitorableVariables::xdq, "V", "Integral states, d then q"},
            {CurrentControlMonitorableVariables::vf, "V", "Measured voltages, d then q"},
            {CurrentControlMonitorableVariables::mdq, "-", "Modulation signals, d then q"},
        }},
        .initial_values = {{
            {CurrentControlInitialValues::vdq, "V", "Voltages beyond the inductor, d then q"},
            {CurrentControlInitialValues::idq, "A", "Inductor currents, d then q"},
            {CurrentControlInitialValues::omega, "rad/s", "Angular frequency of the axes"},
            {CurrentControlInitialValues::ipcmd, "p.u.", "Active-current order on the system base"},
            {CurrentControlInitialValues::iqcmd, "p.u.", "Reactive-current order on the system base"},
            {CurrentControlInitialValues::mdq, "-", "Modulation signals, d then q"},
        }},
    };

    static_assert(CURRENTCONTROL_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
