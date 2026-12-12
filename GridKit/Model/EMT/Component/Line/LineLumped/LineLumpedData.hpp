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
    /// Buses of a `LineLumped`, each of size N
    enum class LineLumpedBuses : size_t
    {
      bus1, ///< Bus at terminal 1
      bus2, ///< Bus at terminal 2
    };

    /// Parameters of a `LineLumped`
    enum class LineLumpedParameters : size_t
    {
      N,          ///< \f$N\f$ Number of phases
      K,          ///< \f$K\f$ Number of conductors
      conductors, ///< \f$\mathbf{c}\f$ Phase of each conductor, from 1
      dx,         ///< \f$\Delta x\f$ Segment length [m]
      Zp,         ///< \f$\mathbf{z}\f$ Series impedance per unit length, K by K
      Yp,         ///< \f$\mathbf{y}\f$ Shunt admittance per unit length, K by K
    };

    /// Internal variables of a `LineLumped`, each of size K
    enum class LineLumpedInternalVariables : size_t
    {
      i12, ///< \f$\mathbf{i}_{12}\f$ Series current from terminal 1 to terminal 2 [A]
    };

    /// Data of a `LineLumped`
    template <typename RealT, typename IdxT>
    struct LineLumpedData
    {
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
    using LineLumpedManifest = ComponentManifest<LineLumpedParameters, LineLumpedBuses, Utilities::EmptyEnum, Utilities::EmptyEnum, LineLumpedInternalVariables>;

    /// Units, symbols and descriptions of a `LineLumped`
    inline constexpr LineLumpedManifest LINELUMPED_MANIFEST{
        .class_name  = "LineLumped",
        .description = "N-phase, K-conductor lumped line",
        .parameters  = {{
            {LineLumpedParameters::N, "-", "N", "Number of phases"},
            {LineLumpedParameters::K, "-", "K", "Number of conductors"},
            {LineLumpedParameters::conductors, "-", "\\mathbf{c}", "Phase of each conductor, from 1"},
            {LineLumpedParameters::dx, "m", "\\Delta x", "Segment length"},
            {LineLumpedParameters::Zp, "\\Omega/m", "\\mathbf{z}", "Series impedance per unit length, K by K"},
            {LineLumpedParameters::Yp, "S/m", "\\mathbf{y}", "Shunt admittance per unit length, K by K"},
        }},
        .buses       = {{
            {LineLumpedBuses::bus1, "Bus at terminal 1"},
            {LineLumpedBuses::bus2, "Bus at terminal 2"},
        }},
        .inputs      = {},
        .outputs     = {},
        .variables   = {{
            {LineLumpedInternalVariables::i12, "A", "Series current from terminal 1 to terminal 2"},
        }},
    };

    static_assert(LINELUMPED_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
