/**
 * @file LineLumpedData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT lumped lines.
 */

#pragma once

#include <cstddef>
#include <tuple>
#include <vector>

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `LineLumped`
    enum class LineLumpedBuses : size_t
    {
      bus1, ///< Bus at terminal 1
      bus2, ///< Bus at terminal 2
    };

    /// Parameters of a `LineLumped`
    enum class LineLumpedParameters : size_t
    {
      N,          ///< Number of phases
      K,          ///< Number of conductors
      conductors, ///< Phase of each conductor, from 1
      dx,         ///< Segment length [m]
      Zp,         ///< Series impedance per unit length per conductor pair
      Yp,         ///< Shunt admittance per unit length per conductor pair
    };

    /// Internal variables of a `LineLumped`
    enum class LineLumpedInternalVariables : size_t
    {
      i12, ///< Series current from terminal 1 to terminal 2 [A]
    };

    enum class LineLumpedInitialValues : size_t
    {
      i12,
    };

    /// Data of a `LineLumped`
    template <typename RealT, typename IdxT>
    struct LineLumpedData
    {
      using InitialValues = LineLumpedInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      using Parameters = LineLumpedParameters;

      IdxT                       N{0};
      IdxT                       K{0};
      std::vector<IdxT>          conductors;
      RealT                      dx{ZERO<RealT>};
      VectorFitData<RealT, IdxT> Zp;
      VectorFitData<RealT, IdxT> Yp;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &LineLumpedData::N},
                                             Parameter{Parameters::K, &LineLumpedData::K},
                                             Parameter{Parameters::conductors, &LineLumpedData::conductors},
                                             Parameter{Parameters::dx, &LineLumpedData::dx},
                                             Parameter{Parameters::Zp, &LineLumpedData::Zp},
                                             Parameter{Parameters::Yp, &LineLumpedData::Yp}};
    };

    /// Type of the manifest of a `LineLumped`
    using LineLumpedManifest = ComponentManifest<LineLumpedParameters, LineLumpedBuses, Utilities::EmptyEnum, Utilities::EmptyEnum, LineLumpedInternalVariables, LineLumpedInitialValues>;

    /// Units, symbols and descriptions of a `LineLumped`
    inline constexpr LineLumpedManifest LINELUMPED_MANIFEST{
        .class_name     = "LineLumped",
        .description    = "Polyphase lumped line",
        .parameters     = {{
            {LineLumpedParameters::N, "-", "N", "Number of phases"},
            {LineLumpedParameters::K, "-", "K", "Number of conductors"},
            {LineLumpedParameters::conductors, "-", "\\mathbf{c}", "Phase of each conductor, from 1"},
            {LineLumpedParameters::dx, "m", "\\Delta x", "Segment length"},
            {LineLumpedParameters::Zp, "\\Omega/m", "\\mathbf{z}", "Series impedance per unit length per conductor pair"},
            {LineLumpedParameters::Yp, "S/m", "\\mathbf{y}", "Shunt admittance per unit length per conductor pair"},
        }},
        .buses          = {{
            {LineLumpedBuses::bus1, "Bus at terminal 1"},
            {LineLumpedBuses::bus2, "Bus at terminal 2"},
        }},
        .inputs         = {},
        .outputs        = {},
        .variables      = {{
            {LineLumpedInternalVariables::i12, "A", "Series current from terminal 1 to terminal 2"},
        }},
        .initial_values = {{
            {LineLumpedInitialValues::i12, "A", "Series current from terminal 1 to terminal 2 per conductor"},
        }},
    };

    static_assert(LINELUMPED_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
