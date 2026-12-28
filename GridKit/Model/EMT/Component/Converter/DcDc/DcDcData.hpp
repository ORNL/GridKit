/**
 * @file DcDcData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT DC-DC converters.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `DcDc`
    enum class DcDcParameters : size_t
    {
      R,         ///< Inductor resistance [ohm]
      L,         ///< Inductance [H]
      fc,        ///< Carrier frequency [Hz]
      alignment, ///< Position of the pulse in the carrier period, from 0 to 1
      mu,        ///< Smoothing scale of the switching edges [1/s]
    };

    /// Buses of a `DcDc`
    enum class DcDcBuses : size_t
    {
      vpos, ///< Positive rail of the DC link
      vneg, ///< Negative rail of the DC link
      vlow, ///< Low side, positive to the negative rail
    };

    /// Signal inputs of a `DcDc`
    enum class DcDcSignalInputs : size_t
    {
      duty, ///< Duty ratio of the upper switch
    };

    /// Signal outputs of a `DcDc`
    enum class DcDcSignalOutputs : size_t
    {
      i, ///< Inductor current toward the switches [A]
    };

    /// Monitorable variables of a `DcDc`
    enum class DcDcMonitorableVariables : size_t
    {
      i, ///< Inductor current toward the switches [A]
      s, ///< Switching function of the upper switch
    };

    /// Initial values of a `DcDc`
    enum class DcDcInitialValues : size_t
    {
      duty, ///< Duty ratio of the upper switch
      i,    ///< Inductor current toward the switches
    };

    /// Contains modeling data for a `DcDc`
    template <typename real_type, typename index_type>
    using DcDcData =
        ComponentData<real_type,
                      index_type,
                      DcDcParameters,
                      DcDcBuses,
                      DcDcSignalInputs,
                      DcDcSignalOutputs,
                      DcDcMonitorableVariables,
                      DcDcInitialValues>;

    /// Type of the manifest of a `DcDc`
    using DcDcManifest = ComponentManifest<DcDcParameters,
                                           DcDcBuses,
                                           DcDcSignalInputs,
                                           DcDcSignalOutputs,
                                           DcDcMonitorableVariables,
                                           DcDcInitialValues>;

    /// Units, symbols and descriptions of a `DcDc`
    inline constexpr DcDcManifest DCDC_MANIFEST{
        .class_name     = "DcDc",
        .description    = "Half-bridge DC-DC converter with a low-side inductor",
        .parameters     = {{
            {DcDcParameters::R, "\\Omega", "R", "Inductor resistance"},
            {DcDcParameters::L, "H", "L", "Inductance"},
            {DcDcParameters::fc, "Hz", "f_{\\mathrm{c}}", "Carrier frequency"},
            {DcDcParameters::alignment, "-", "\\alpha", "Position of the pulse in the carrier period, from 0 to 1"},
            {DcDcParameters::mu, "1/s", "\\mu", "Smoothing scale of the switching edges"},
        }},
        .buses          = {{
            {DcDcBuses::vpos, "Positive rail of the DC link"},
            {DcDcBuses::vneg, "Negative rail of the DC link"},
            {DcDcBuses::vlow, "Low side, positive to the negative rail"},
        }},
        .inputs         = {{
            {DcDcSignalInputs::duty, "Duty ratio of the upper switch"},
        }},
        .outputs        = {{
            {DcDcSignalOutputs::i, "Inductor current toward the switches"},
        }},
        .monitors       = {{
            {DcDcMonitorableVariables::i, "A", "Inductor current toward the switches"},
            {DcDcMonitorableVariables::s, "-", "Switching function of the upper switch"},
        }},
        .initial_values = {{
            {DcDcInitialValues::duty, "-", "Duty ratio of the upper switch"},
            {DcDcInitialValues::i, "A", "Inductor current toward the switches"},
        }},
    };

    static_assert(DCDC_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
