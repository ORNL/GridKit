/**
 * @file VectorFitData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT VectorFit operators.
 */

#pragma once

#include <cstddef>
#include <vector>

#include <GridKit/Model/EMT/InitialValue.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename value_type>
    using Matrix = std::vector<std::vector<value_type>>;

    /// Parameters of a `VectorFit`
    enum class VectorFitParameters : size_t
    {
      D,        ///< Coefficients of the input, indexed by output and input
      E,        ///< Coefficients of the input derivative, indexed by output and input
      poles,    ///< Real and imaginary parts of each pole [1/s]
      residues, ///< Complex residues indexed by output, input and pole
    };

    /// Data of a `VectorFit`
    template <typename real_type, typename index_type>
    struct VectorFitData
    {
      using RealT      = real_type;
      using Parameters = VectorFitParameters;

      Matrix<RealT>                    D;
      Matrix<RealT>                    E;
      std::vector<Pair<RealT>>         poles;
      Matrix<std::vector<Pair<RealT>>> residues;
    };
  } // namespace EMT
} // namespace GridKit
