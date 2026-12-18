#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    enum class ConstantSignalSourceParameters : size_t
    {
      Sr,
      Si
    };

    enum class ConstantSignalSourceBuses : size_t
    {
    };

    enum class ConstantSignalSourceSignalInputs : size_t
    {
    };

    enum class ConstantSignalSourceSignalOutputs : size_t
    {
      sr,
      si
    };

    enum class ConstantSignalSourceMonitorableVariables : size_t
    {
    };

    enum class ConstantSignalSourceInitialValues : size_t
    {
      sr,
      si,
    };

    template <typename real_type, typename index_type>
    using ConstantSignalSourceData =
        ComponentData<real_type,
                      index_type,
                      ConstantSignalSourceParameters,
                      ConstantSignalSourceBuses,
                      ConstantSignalSourceSignalInputs,
                      ConstantSignalSourceSignalOutputs,
                      ConstantSignalSourceMonitorableVariables,
                      ConstantSignalSourceInitialValues>;

    /// Type of the manifest of the ConstantSignalSource data
    using ConstantSignalSourceManifest = ComponentManifest<ConstantSignalSourceParameters,
                                                           ConstantSignalSourceBuses,
                                                           ConstantSignalSourceSignalInputs,
                                                           ConstantSignalSourceSignalOutputs,
                                                           ConstantSignalSourceMonitorableVariables,
                                                           ConstantSignalSourceInitialValues>;

    /// Units, symbols and descriptions of the ConstantSignalSource data
    inline constexpr ConstantSignalSourceManifest CONSTANT_SIGNAL_SOURCE_MANIFEST{
        .class_name     = "ConstantSignalSource",
        .description    = "Constant real and imaginary signal source",
        .parameters     = {{
            {ConstantSignalSourceParameters::Sr, "unspecified", "S_r", "Constant real output value"},
            {ConstantSignalSourceParameters::Si, "unspecified", "S_i", "Constant imaginary output value"},
        }},
        .buses          = {},
        .inputs         = {},
        .outputs        = {{
            {ConstantSignalSourceSignalOutputs::sr, "Constant real component"},
            {ConstantSignalSourceSignalOutputs::si, "Constant imaginary component"},
        }},
        .monitors       = {},
        .initial_values = {{
            {ConstantSignalSourceInitialValues::sr, "p.u.", "Real signal value"},
            {ConstantSignalSourceInitialValues::si, "p.u.", "Imaginary signal value"},
        }},
    };

    static_assert(CONSTANT_SIGNAL_SOURCE_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
