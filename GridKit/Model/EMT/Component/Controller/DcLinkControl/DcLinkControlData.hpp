/**
 * @file DcLinkControlData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT DC-link voltage and reactive-power controls.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `DcLinkControl`
    enum class DcLinkControlParameters : size_t
    {
      Kvp,  ///< Voltage proportional gain [p.u./V]
      Kvi,  ///< Voltage integral gain [p.u./(V s)]
      Kqp,  ///< Reactive-power proportional gain [p.u.]
      Kqi,  ///< Reactive-power integral gain [p.u./s]
      Imax, ///< Current limit on the system base [p.u.]
    };

    /// Buses of a `DcLinkControl`
    enum class DcLinkControlBuses : size_t
    {
      vpos, ///< Positive rail of the DC link, whose voltage is read
      vneg, ///< Negative rail of the DC link, whose voltage is read
    };

    /// Signal inputs of a `DcLinkControl`
    enum class DcLinkControlSignalInputs : size_t
    {
      vref, ///< DC-link voltage reference [V]
      q,    ///< Reactive power into the network on the system base [p.u.]
      qref, ///< Reactive-power order on the system base [p.u.]
    };

    /// Signal outputs of a `DcLinkControl`
    enum class DcLinkControlSignalOutputs : size_t
    {
      ipcmd, ///< Active-current order on the system base [p.u.]
      iqcmd, ///< Reactive-current order on the system base [p.u.]
    };

    /// Monitorable variables of a `DcLinkControl`
    enum class DcLinkControlMonitorableVariables : size_t
    {
      xv,    ///< Integral state of the voltage control [p.u.]
      xq,    ///< Integral state of the reactive-power control [p.u.]
      ipcmd, ///< Active-current order on the system base [p.u.]
      iqcmd, ///< Reactive-current order on the system base [p.u.]
    };

    /// Initial values of a `DcLinkControl`
    enum class DcLinkControlInitialValues : size_t
    {
      vref,  ///< DC-link voltage reference
      q,     ///< Reactive power into the network on the system base
      qref,  ///< Reactive-power order on the system base
      ipcmd, ///< Active-current order on the system base
      iqcmd, ///< Reactive-current order on the system base
    };

    /// Contains modeling data for a `DcLinkControl`
    template <typename real_type, typename index_type>
    using DcLinkControlData =
        ComponentData<real_type,
                      index_type,
                      DcLinkControlParameters,
                      DcLinkControlBuses,
                      DcLinkControlSignalInputs,
                      DcLinkControlSignalOutputs,
                      DcLinkControlMonitorableVariables,
                      DcLinkControlInitialValues>;

    /// Type of the manifest of a `DcLinkControl`
    using DcLinkControlManifest = ComponentManifest<DcLinkControlParameters,
                                                    DcLinkControlBuses,
                                                    DcLinkControlSignalInputs,
                                                    DcLinkControlSignalOutputs,
                                                    DcLinkControlMonitorableVariables,
                                                    DcLinkControlInitialValues>;

    /// Units, symbols and descriptions of a `DcLinkControl`
    inline constexpr DcLinkControlManifest DCLINKCONTROL_MANIFEST{
        .class_name     = "DcLinkControl",
        .description    = "DC-link voltage and reactive-power control",
        .parameters     = {{
            {DcLinkControlParameters::Kvp, "p.u./V", "K_{\\mathrm{vp}}", "Voltage proportional gain"},
            {DcLinkControlParameters::Kvi, "p.u./(V s)", "K_{\\mathrm{vi}}", "Voltage integral gain"},
            {DcLinkControlParameters::Kqp, "p.u.", "K_{\\mathrm{qp}}", "Reactive-power proportional gain"},
            {DcLinkControlParameters::Kqi, "p.u./s", "K_{\\mathrm{qi}}", "Reactive-power integral gain"},
            {DcLinkControlParameters::Imax, "p.u.", "I^{\\max}", "Current limit on the system base"},
        }},
        .buses          = {{
            {DcLinkControlBuses::vpos, "Positive rail of the DC link, whose voltage is read"},
            {DcLinkControlBuses::vneg, "Negative rail of the DC link, whose voltage is read"},
        }},
        .inputs         = {{
            {DcLinkControlSignalInputs::vref, "DC-link voltage reference"},
            {DcLinkControlSignalInputs::q, "Reactive power into the network on the system base"},
            {DcLinkControlSignalInputs::qref, "Reactive-power order on the system base"},
        }},
        .outputs        = {{
            {DcLinkControlSignalOutputs::ipcmd, "Active-current order on the system base"},
            {DcLinkControlSignalOutputs::iqcmd, "Reactive-current order on the system base"},
        }},
        .monitors       = {{
            {DcLinkControlMonitorableVariables::xv, "p.u.", "Integral state of the voltage control"},
            {DcLinkControlMonitorableVariables::xq, "p.u.", "Integral state of the reactive-power control"},
            {DcLinkControlMonitorableVariables::ipcmd, "p.u.", "Active-current order on the system base"},
            {DcLinkControlMonitorableVariables::iqcmd, "p.u.", "Reactive-current order on the system base"},
        }},
        .initial_values = {{
            {DcLinkControlInitialValues::vref, "V", "DC-link voltage reference"},
            {DcLinkControlInitialValues::q, "p.u.", "Reactive power into the network on the system base"},
            {DcLinkControlInitialValues::qref, "p.u.", "Reactive-power order on the system base"},
            {DcLinkControlInitialValues::ipcmd, "p.u.", "Active-current order on the system base"},
            {DcLinkControlInitialValues::iqcmd, "p.u.", "Reactive-current order on the system base"},
        }},
    };

    static_assert(DCLINKCONTROL_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
