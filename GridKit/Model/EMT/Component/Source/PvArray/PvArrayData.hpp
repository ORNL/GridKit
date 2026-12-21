/**
 * @file PvArrayData.hpp
 * @brief Five-point photovoltaic array data.
 */

#pragma once

#include <vector>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class PvArrayBuses : size_t
    {
      vpos,
      vneg,
    };

    enum class PvArrayInputs : size_t
    {
      irradiance,
    };

    enum class PvArrayParameters : size_t
    {
      V,
      I,
    };

    enum class PvArrayInternalVariables : size_t
    {
      i,
    };

    enum class PvArrayInitialValues : size_t
    {
      irradiance,
    };

    template <typename RealT, typename IdxT>
    struct PvArrayData
    {
      using InitialValues = PvArrayInitialValues;
      using Parameters    = PvArrayParameters;

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      std::vector<RealT> V;
      std::vector<RealT> I;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::V, &PvArrayData::V},
                                             Parameter{Parameters::I, &PvArrayData::I}};
    };

    using PvArrayManifest = ComponentManifest<PvArrayParameters, PvArrayBuses, PvArrayInputs, Utilities::EmptyEnum, PvArrayInternalVariables, PvArrayInitialValues>;

    inline constexpr PvArrayManifest PVARRAY_MANIFEST{
        .class_name     = "PvArray",
        .description    = "Five-point photovoltaic array",
        .parameters     = {{
            {PvArrayParameters::V, "V", "V", "Array voltages from short circuit to open circuit"},
            {PvArrayParameters::I, "A", "I", "Array currents at reference irradiance"},
        }},
        .buses          = {{
            {PvArrayBuses::vpos, "Positive array terminal"},
            {PvArrayBuses::vneg, "Negative array terminal"},
        }},
        .inputs         = {{
            {PvArrayInputs::irradiance, "Irradiance relative to reference"},
        }},
        .outputs        = {},
        .variables      = {{
            {PvArrayInternalVariables::i, "A", "Current delivered to the positive terminal"},
        }},
        .initial_values = {{
            {PvArrayInitialValues::irradiance, "p.u.", "Irradiance relative to reference"},
        }},
    };
    static_assert(PVARRAY_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
