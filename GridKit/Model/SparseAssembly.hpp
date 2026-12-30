/**
 * @file SparseAssembly.hpp
 * @brief CSR sparsity and destinations for component Jacobians.
 */

#pragma once

#include <algorithm>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <vector>

#include <GridKit/LinearAlgebra/SparseMatrix/CsrMatrix.hpp>
#include <GridKit/Utilities/Parallel.hpp>

namespace GridKit
{
  namespace Model
  {
    /// The visitor passes each (row, column) in component order.
    template <typename RealT, typename IdxT, typename Visit>
    auto assembleSparse(IdxT nrows, IdxT ncols, const Visit& visit)
    {
      std::vector<IdxT> first(nrows + 1, 0);
      visit(
          [&](IdxT row, IdxT col)
          {
            if (row >= nrows || col >= ncols)
            {
              throw std::out_of_range("Sparse entry outside matrix");
            }
            ++first[row + 1];
          });
      std::partial_sum(first.begin(), first.end(), first.begin());
      std::vector<IdxT> grouped(first.back());

      visit([&](IdxT row, IdxT col)
            { grouped[first[row]++] = col; });
      std::move_backward(first.begin(), first.end() - 1, first.end());
      first.front() = 0;

      auto rows = std::make_unique<IdxT[]>(nrows + 1);
      Utilities::parallelFor(nrows,
                             512,
                             [&](IdxT row)
                             {
                               auto begin = grouped.begin() + static_cast<std::ptrdiff_t>(first[row]);
                               auto end   = grouped.begin() + static_cast<std::ptrdiff_t>(first[row + 1]);
                               std::sort(begin, end);
                               rows[row + 1] = static_cast<IdxT>(std::unique(begin, end) - begin);
                             });
      std::partial_sum(rows.get(), rows.get() + nrows + 1, rows.get());
      const IdxT nnz  = rows[nrows];
      auto       cols = std::make_unique<IdxT[]>(nnz);
      Utilities::forEachBlock(nrows,
                              [&](IdxT first_row, IdxT last_row)
                              {
                                for (IdxT row = first_row; row < last_row; ++row)
                                {
                                  std::copy_n(grouped.data() + first[row], rows[row + 1] - rows[row], cols.get() + rows[row]);
                                }
                              });
      std::vector<IdxT>().swap(grouped);
      std::vector<IdxT>().swap(first);
      auto values = std::make_unique<RealT[]>(nnz);

      // CsrMatrix takes ownership of all three arrays.
      auto* r = rows.release();
      auto* c = cols.release();
      auto* v = values.release();
      return std::make_unique<LinearAlgebra::CsrMatrix<RealT, IdxT>>(nrows, ncols, nnz, &r, &c, &v);
    }

    template <typename RealT, typename IdxT>
    IdxT findEntry(LinearAlgebra::CsrMatrix<RealT, IdxT>& matrix, IdxT row, IdxT column)
    {
      const auto* rows  = matrix.getRowData();
      const auto* cols  = matrix.getColData();
      const auto* end   = cols + rows[row + 1];
      const auto* found = std::lower_bound(cols + rows[row], end, column);
      if (found == end || *found != column)
      {
        throw std::logic_error("Jacobian entry outside the resolved sparsity pattern");
      }
      return static_cast<IdxT>(found - cols);
    }
  } // namespace Model
} // namespace GridKit
