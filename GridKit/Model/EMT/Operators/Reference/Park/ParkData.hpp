/**
 * @file ParkData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT Park transforms.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Inputs of a `Park`
    enum class ParkInputs : size_t
    {
      abc,   ///< Three-phase quantities, phases a, b and c
      theta, ///< Angle of the d axis from the axis of phase a [rad]
    };

    /// Parameters of a `Park`
    enum class ParkParameters : size_t
    {
      base, ///< Rated peak magnitude, in the units of the input
    };

    /// Internal variables of a `Park`, each of size 2
    enum class ParkInternalVariables : size_t
    {
      dq,   ///< Input in rotating coordinates, d then q, in the units of the input
      axis, ///< Unit direction of the input in rotating coordinates
    };

    enum class ParkInitialValues : size_t
    {
      abc,
      theta,
      dq,
      axis,
    };

    /// Data of a `Park`
    template <typename RealT, typename IdxT>
    struct ParkData
    {
      using InitialValues = ParkInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      using Parameters = ParkParameters;

      RealT base{ONE<RealT>};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::base, &ParkData::base}};
    };

    /// Type of the manifest of a `Park`
    using ParkManifest = ComponentManifest<ParkParameters, Utilities::EmptyEnum, ParkInputs, Utilities::EmptyEnum, ParkInternalVariables, ParkInitialValues>;

    /// Units, symbols and descriptions of a `Park`
    inline constexpr ParkManifest PARK_MANIFEST{
        .class_name     = "Park",
        .description    = "Three-phase quantities in rotating coordinates, with their direction",
        .parameters     = {{
            {ParkParameters::base, "[u]", "U^\\mathrm{base}", "Rated peak magnitude"},
        }},
        .buses          = {},
        .inputs         = {{
            {ParkInputs::abc, "Three-phase quantities, phases a, b and c"},
            {ParkInputs::theta, "Angle of the d axis from the axis of phase a"},
        }},
        .outputs        = {},
        .variables      = {{
            {ParkInternalVariables::dq, "[u]", "Input in rotating coordinates, d then q"},
            {ParkInternalVariables::axis, "-", "Unit direction of the input in rotating coordinates"},
        }},
        .initial_values = {{
            {ParkInitialValues::abc, "[u]", "Phase values"},
            {ParkInitialValues::theta, "rad", "Angle"},
            {ParkInitialValues::dq, "[u]", "Rotating coordinates"},
            {ParkInitialValues::axis, "-", "Unit direction"},
        }},
    };

    static_assert(PARK_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
