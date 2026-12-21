/**
 * @file DcDcData.hpp
 * @brief Modeling data for a bidirectional DC-DC converter.
 */

#pragma once

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmData.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class DcDcBuses : size_t
    {
      vpos, ///< Positive DC link terminal
      vneg, ///< Common negative terminal
      vlow, ///< Positive low-voltage terminal
    };

    enum class DcDcInputs : size_t
    {
      duty, ///< Upper switch duty ratio
    };

    enum class DcDcParameters : size_t
    {
      R,   ///< Series resistance [ohm]
      L,   ///< Inductance [H]
      pwm, ///< Single-leg modulation
    };

    enum class DcDcInternalVariables : size_t
    {
      i, ///< Current toward the switching leg [A]
      s, ///< Upper switching function
    };

    enum class DcDcInitialValues : size_t
    {
      i,
      duty,
    };

    template <typename RealT, typename IdxT>
    struct DcDcData
    {
      using InitialValues = DcDcInitialValues;
      using Parameters    = DcDcParameters;

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      RealT                R{ZERO<RealT>};
      RealT                L{ZERO<RealT>};
      PwmData<RealT, IdxT> pwm;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::R, &DcDcData::R},
                                             Parameter{Parameters::L, &DcDcData::L},
                                             Parameter{Parameters::pwm, &DcDcData::pwm}};
    };

    using DcDcManifest = ComponentManifest<DcDcParameters, DcDcBuses, DcDcInputs, Utilities::EmptyEnum, DcDcInternalVariables, DcDcInitialValues>;

    inline constexpr DcDcManifest DCDC_MANIFEST{
        .class_name     = "DcDc",
        .description    = "Bidirectional synchronous buck-boost converter",
        .parameters     = {{
            {DcDcParameters::R, "ohm", "R", "Inductor series resistance"},
            {DcDcParameters::L, "H", "L", "Inductance"},
            {DcDcParameters::pwm, "-", "PWM", "Single-leg pulse-width modulation"},
        }},
        .buses          = {{
            {DcDcBuses::vpos, "Positive DC link terminal"},
            {DcDcBuses::vneg, "Common negative terminal"},
            {DcDcBuses::vlow, "Positive low-voltage terminal"},
        }},
        .inputs         = {{
            {DcDcInputs::duty, "Upper switch duty ratio"},
        }},
        .outputs        = {},
        .variables      = {{
            {DcDcInternalVariables::i, "A", "Inductor current toward the switching leg"},
            {DcDcInternalVariables::s, "-", "Upper switching function"},
        }},
        .initial_values = {{
            {DcDcInitialValues::i, "A", "Inductor current toward the switching leg"},
            {DcDcInitialValues::duty, "-", "Upper switch duty ratio"},
        }},
    };
    static_assert(DCDC_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
