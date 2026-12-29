/**
 * @file CooBuffer.hpp
 * @brief Sparse derivative entries for optimal power flow.
 */

#pragma once

#include <GridKit/LinearAlgebra/Vector/Vector.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Derivatives in global indices, sized for the dense local block.
    template <typename real_type, typename index_type>
    struct CooBuffer
    {
      using IdxT         = index_type;
      using RealT        = real_type;
      using IndexVectorT = LinearAlgebra::Vector<IdxT, IdxT>;
      using RealVectorT  = LinearAlgebra::Vector<RealT, IdxT>;

      int resize(IdxT capacity)
      {
        if (rows.resize(capacity) != 0
            || cols.resize(capacity) != 0
            || values.resize(capacity) != 0)
        {
          return 1;
        }
        return 0;
      }

      void setDataUpdated()
      {
        rows.setDataUpdated();
        cols.setDataUpdated();
        values.setDataUpdated();
      }

      /// Keep the Hessian entries on or below the diagonal.
      void keepLowerTriangle()
      {
        IdxT*  row  = rows.getData();
        IdxT*  col  = cols.getData();
        RealT* val  = values.getData();
        IdxT   kept = 0;
        for (IdxT k = 0; k < nnz; ++k)
        {
          if (row[k] >= col[k])
          {
            row[kept] = row[k];
            col[kept] = col[k];
            val[kept] = val[k];
            ++kept;
          }
        }
        nnz = kept;
      }

      IndexVectorT rows;
      IndexVectorT cols;
      RealVectorT  values;
      IdxT         nnz{0};
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
