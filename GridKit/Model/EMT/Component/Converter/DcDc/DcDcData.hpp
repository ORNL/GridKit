/**
 * @file DcDcData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT DC-DC converters.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `DcDc`
    enum class DcDcBuses : size_t
    {
      vpos, ///< Positive rail of the DC link
      vneg, ///< Negative rail of the DC link
      vlow, ///< Low side, positive to the negative rail
    };

    /// Parameters of a `DcDc`
    enum class DcDcParameters : size_t
    {
      R,   ///< Inductor resistance [ohm]
      L,   ///< Inductance [H]
      pwm, ///< Pulse-width modulation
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

    /// Data of a `DcDc`
    template <typename RealT, typename IdxT>
    struct DcDcData
    {
      using Parameters    = DcDcParameters;
      using InitialValues = DcDcInitialValues;

      RealT                R{ZERO<RealT>};
      RealT                L{ZERO<RealT>};
      PwmData<RealT, IdxT> pwm;

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::R, &DcDcData::R},
                                             Parameter{Parameters::L, &DcDcData::L},
                                             Parameter{Parameters::pwm, &DcDcData::pwm}};
    };

    /// Type of the manifest of a `DcDc`
    using DcDcManifest = ComponentManifest<DcDcParameters, DcDcBuses, DcDcSignalInputs, DcDcSignalOutputs, DcDcMonitorableVariables, DcDcInitialValues>;

    /// Units, symbols and descriptions of a `DcDc`
    inline constexpr DcDcManifest DCDC_MANIFEST{
        .class_name     = "DcDc",
        .description    = "Half-bridge DC-DC converter with a low-side inductor",
        .parameters     = {{
            {DcDcParameters::R, "ohm", "R", "Inductor resistance"},
            {DcDcParameters::L, "H", "L", "Inductance"},
            {DcDcParameters::pwm, "-", "\\mathbf{p}", "Pulse-width modulation"},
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
