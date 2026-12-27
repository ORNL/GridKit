/**
 * @file VoltageSourceData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT voltage sources.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `VoltageSource`
    enum class VoltageSourceParameters : size_t
    {
      num_phases, ///< Number of phases
      E,          ///< RMS source voltages [V]
      phi,        ///< Source phase offsets [rad]
      omega,      ///< Source angular frequency [rad/s]
      Y,          ///< Terminal admittance matrix with one row and column per phase
    };

    /// Buses of a `VoltageSource`
    enum class VoltageSourceBuses : size_t
    {
      bus, ///< Bus of the source
    };

    /// Signal inputs of a `VoltageSource`
    enum class VoltageSourceSignalInputs : size_t
    {
    };

    /// Signal outputs of a `VoltageSource`
    enum class VoltageSourceSignalOutputs : size_t
    {
      i, ///< Current injection into the bus [A]
    };

    /// Monitorable variables of a `VoltageSource`
    enum class VoltageSourceMonitorableVariables : size_t
    {
      u, ///< Voltage across the admittance [V]
      i, ///< Current injection into the bus [A]
    };

    /// Initial values of a `VoltageSource`
    enum class VoltageSourceInitialValues : size_t
    {
      i, ///< Current injection into the bus
    };

    /// Contains modeling data for a `VoltageSource`
    template <typename real_type, typename index_type>
    using VoltageSourceData =
        ComponentData<real_type,
                      index_type,
                      VoltageSourceParameters,
                      VoltageSourceBuses,
                      VoltageSourceSignalInputs,
                      VoltageSourceSignalOutputs,
                      VoltageSourceMonitorableVariables,
                      VoltageSourceInitialValues>;

    /// Type of the manifest of a `VoltageSource`
    using VoltageSourceManifest = ComponentManifest<VoltageSourceParameters,
                                                    VoltageSourceBuses,
                                                    VoltageSourceSignalInputs,
                                                    VoltageSourceSignalOutputs,
                                                    VoltageSourceMonitorableVariables,
                                                    VoltageSourceInitialValues>;

    /// Units, symbols and descriptions of a `VoltageSource`
    inline constexpr VoltageSourceManifest VOLTAGESOURCE_MANIFEST{
        .class_name     = "VoltageSource",
        .description    = "Polyphase sinusoidal voltage source behind an admittance",
        .parameters     = {{
            {VoltageSourceParameters::num_phases, "-", "N", "Number of phases"},
            {VoltageSourceParameters::E, "V", "\\mathbf{E}", "RMS source voltages"},
            {VoltageSourceParameters::phi, "rad", "\\boldsymbol{\\phi}", "Source phase offsets"},
            {VoltageSourceParameters::omega, "rad/s", "\\omega", "Source angular frequency"},
            {VoltageSourceParameters::Y, "S", "\\mathbf{y}", "Terminal admittance matrix with one row and column per phase"},
        }},
        .buses          = {{
            {VoltageSourceBuses::bus, "Bus of the source"},
        }},
        .inputs         = {},
        .outputs        = {{
            {VoltageSourceSignalOutputs::i, "Current injection into the bus"},
        }},
        .monitors       = {{
            {VoltageSourceMonitorableVariables::u, "V", "Voltage across the admittance"},
            {VoltageSourceMonitorableVariables::i, "A", "Current injection into the bus"},
        }},
        .initial_values = {{
            {VoltageSourceInitialValues::i, "A", "Current injection into the bus"},
        }},
    };

    static_assert(VOLTAGESOURCE_MANIFEST.complete() && VOLTAGESOURCE_MANIFEST.signalsComplete());
  } // namespace EMT
} // namespace GridKit
