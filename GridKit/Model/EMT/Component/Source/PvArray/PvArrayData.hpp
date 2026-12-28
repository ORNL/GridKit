/**
 * @file PvArrayData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT photovoltaic arrays.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `PvArray`
    enum class PvArrayParameters : size_t
    {
      V, ///< Voltage at each point of the curve, from zero to open circuit [V]
      I, ///< Current at each point of the curve, from short circuit to zero [A]
    };

    /// Buses of a `PvArray`
    enum class PvArrayBuses : size_t
    {
      vpos, ///< Positive terminal
      vneg, ///< Negative terminal
    };

    /// Signal inputs of a `PvArray`
    enum class PvArraySignalInputs : size_t
    {
      irradiance, ///< Irradiance over that of the curve
    };

    /// Signal outputs of a `PvArray`
    enum class PvArraySignalOutputs : size_t
    {
      i, ///< Current out of the positive terminal [A]
    };

    /// Monitorable variables of a `PvArray`
    enum class PvArrayMonitorableVariables : size_t
    {
      i, ///< Current out of the positive terminal [A]
    };

    /// Initial values of a `PvArray`
    enum class PvArrayInitialValues : size_t
    {
      irradiance, ///< Irradiance over that of the curve
      i,          ///< Current out of the positive terminal
    };

    /// Contains modeling data for a `PvArray`
    template <typename real_type, typename index_type>
    using PvArrayData =
        ComponentData<real_type,
                      index_type,
                      PvArrayParameters,
                      PvArrayBuses,
                      PvArraySignalInputs,
                      PvArraySignalOutputs,
                      PvArrayMonitorableVariables,
                      PvArrayInitialValues>;

    /// Type of the manifest of a `PvArray`
    using PvArrayManifest = ComponentManifest<PvArrayParameters,
                                              PvArrayBuses,
                                              PvArraySignalInputs,
                                              PvArraySignalOutputs,
                                              PvArrayMonitorableVariables,
                                              PvArrayInitialValues>;

    /// Units, symbols and descriptions of a `PvArray`
    inline constexpr PvArrayManifest PVARRAY_MANIFEST{
        .class_name     = "PvArray",
        .description    = "Photovoltaic array with a five-point current-voltage curve",
        .parameters     = {{
            {PvArrayParameters::V, "V", "\\mathbf{V}", "Voltage at each point of the curve, from zero to open circuit"},
            {PvArrayParameters::I, "A", "\\mathbf{I}", "Current at each point of the curve, from short circuit to zero"},
        }},
        .buses          = {{
            {PvArrayBuses::vpos, "Positive terminal"},
            {PvArrayBuses::vneg, "Negative terminal"},
        }},
        .inputs         = {{
            {PvArraySignalInputs::irradiance, "Irradiance over that of the curve"},
        }},
        .outputs        = {{
            {PvArraySignalOutputs::i, "Current out of the positive terminal"},
        }},
        .monitors       = {{
            {PvArrayMonitorableVariables::i, "A", "Current out of the positive terminal"},
        }},
        .initial_values = {{
            {PvArrayInitialValues::irradiance, "-", "Irradiance over that of the curve"},
            {PvArrayInitialValues::i, "A", "Current out of the positive terminal"},
        }},
    };

    static_assert(PVARRAY_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
