#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    enum class FunctionSignalSourceParameters : size_t
    {
      Fr,
      Fi
    };

    enum class FunctionSignalSourceBuses : size_t
    {
    };

    enum class FunctionSignalSourceSignalInputs : size_t
    {
    };

    enum class FunctionSignalSourceSignalOutputs : size_t
    {
      sr,
      si
    };

    enum class FunctionSignalSourceMonitorableVariables : size_t
    {
    };

    enum class FunctionSignalSourceInitialValues : size_t
    {
      sr,
      si,
    };

    template <typename real_type, typename index_type>
    using FunctionSignalSourceData =
        ComponentData<real_type,
                      index_type,
                      FunctionSignalSourceParameters,
                      FunctionSignalSourceBuses,
                      FunctionSignalSourceSignalInputs,
                      FunctionSignalSourceSignalOutputs,
                      FunctionSignalSourceMonitorableVariables,
                      FunctionSignalSourceInitialValues>;

    /// Type of the manifest of the FunctionSignalSource data
    using FunctionSignalSourceManifest = ComponentManifest<FunctionSignalSourceParameters,
                                                           FunctionSignalSourceBuses,
                                                           FunctionSignalSourceSignalInputs,
                                                           FunctionSignalSourceSignalOutputs,
                                                           FunctionSignalSourceMonitorableVariables,
                                                           FunctionSignalSourceInitialValues>;

    /// Units, symbols and descriptions of the FunctionSignalSource data
    inline constexpr FunctionSignalSourceManifest FUNCTION_SIGNAL_SOURCE_MANIFEST{
        .class_name     = "FunctionSignalSource",
        .description    = "Time-dependent real and imaginary signal source",
        .parameters     = {{
            {FunctionSignalSourceParameters::Fr, "", "", "Time function for the real output (sin or cos)"},
            {FunctionSignalSourceParameters::Fi, "", "", "Time function for the imaginary output (sin or cos)"},
        }},
        .buses          = {},
        .inputs         = {},
        .outputs        = {{
            {FunctionSignalSourceSignalOutputs::sr, "Real function output"},
            {FunctionSignalSourceSignalOutputs::si, "Imaginary function output"},
        }},
        .monitors       = {},
        .initial_values = {{
            {FunctionSignalSourceInitialValues::sr, "p.u.", "Real signal value"},
            {FunctionSignalSourceInitialValues::si, "p.u.", "Imaginary signal value"},
        }},
    };

    static_assert(FUNCTION_SIGNAL_SOURCE_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
