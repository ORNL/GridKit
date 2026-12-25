/**
 * @file VectorFitData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT VectorFit operators.
 */

#pragma once

#include <cstddef>
#include <tuple>
#include <vector>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `VectorFit`
    enum class VectorFitParameters : size_t
    {
      D,        ///< Coefficients of the input, indexed by output and input
      E,        ///< Coefficients of the input derivative, indexed by output and input
      poles,    ///< Real and imaginary parts of each pole [1/s]
      residues, ///< Complex residues indexed by output, input and pole
    };

    /// Data of a `VectorFit`
    template <typename RealT, typename IdxT>
    struct VectorFitData
    {
      using Parameters = VectorFitParameters;

      Matrix<RealT>                    D;
      Matrix<RealT>                    E;
      std::vector<Pair<RealT>>         poles;
      Matrix<std::vector<Pair<RealT>>> residues;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::D, &VectorFitData::D},
                                             Parameter{Parameters::E, &VectorFitData::E},
                                             Parameter{Parameters::poles, &VectorFitData::poles},
                                             Parameter{Parameters::residues, &VectorFitData::residues}};
    };

    /// `data` with `D`, `E` and the residues multiplied by `factor`
    template <typename RealT, typename IdxT>
    VectorFitData<RealT, IdxT> scaled(VectorFitData<RealT, IdxT> data, RealT factor)
    {
      for (Matrix<RealT>* matrix : {&data.D, &data.E})
      {
        for (auto& row : *matrix)
        {
          for (RealT& value : row)
          {
            value *= factor;
          }
        }
      }
      for (auto& row : data.residues)
      {
        for (auto& entry : row)
        {
          for (Pair<RealT>& residue : entry)
          {
            residue[0] *= factor;
            residue[1] *= factor;
          }
        }
      }
      return data;
    }

    /// True if the case gives no `D`, `E` or residues
    template <typename RealT, typename IdxT>
    bool omitted(const VectorFitData<RealT, IdxT>& data)
    {
      return data.D.empty() && data.E.empty() && data.residues.empty();
    }
  } // namespace EMT
} // namespace GridKit
