#pragma once

#include <algorithm>
#include <stdexcept>

#include <GridKit/LinearAlgebra/SparseMatrix/CooMatrix.hpp>
#include <GridKit/LinearAlgebra/SparseMatrix/CsrMatrix.hpp>

namespace GridKit::PhasorDynamics
{
  /// Assemble component COO matrices in global indices. Subsequent visits
  /// with a map use the same structural order. Without a map, entries may
  /// arrive in any order within the assembled sparsity pattern.
  template <class RealT, class IdxT, class Visit>
  void assembleJacobian(IdxT size, Visit visit, LinearAlgebra::CsrMatrix<RealT, IdxT>*& csr, IdxT** map = nullptr)
  {
    if (csr)
    {
      auto* values = csr->getValues();
      std::fill_n(values, csr->getNnz(), RealT{});
      size_t      offset     = 0;
      const auto* pointers   = csr->getRowData();
      const auto* columns    = csr->getColData();
      auto        accumulate = [&](IdxT count, const IdxT* rows, const IdxT* cols, const RealT* entries)
      {
        for (IdxT i = 0; i < count; ++i)
        {
          if (map)
            values[(*map)[offset++]] += entries[i];
          else
          {
            const auto end  = columns + pointers[rows[i] + 1];
            const auto slot = std::lower_bound(columns + pointers[rows[i]], end, cols[i]);
            if (slot == end || *slot != cols[i])
              throw std::logic_error("Jacobian entry outside assembled sparsity pattern");
            values[slot - columns] += entries[i];
          }
        }
      };
      visit(accumulate);
      return;
    }
    IdxT count{};
    visit([&](IdxT n, const IdxT*, const IdxT*, const RealT*)
          { count += n; });
    auto*  rows   = new IdxT[count];
    auto*  cols   = new IdxT[count];
    auto*  vals   = new RealT[count];
    size_t offset = 0;
    visit([&](IdxT n, const IdxT* r, const IdxT* c, const RealT* v)
          {
            std::copy_n(r,n,rows+offset);
            std::copy_n(c,n,cols+offset);
            std::copy_n(v,n,vals+offset);
            offset += static_cast<size_t>(n); });
    LinearAlgebra::CooMatrix<RealT, IdxT> coo(size, size, count, &rows, &cols, &vals);
    auto*                                 pointers = coo.getCsrRowData();
    const auto                            nnz      = coo.getNnz();
    cols                                           = new IdxT[nnz];
    vals                                           = new RealT[nnz];
    std::copy_n(coo.getColData(), nnz, cols);
    std::copy_n(coo.getValues(), nnz, vals);
    csr = new LinearAlgebra::CsrMatrix<RealT, IdxT>(size, size, nnz, &pointers, &cols, &vals);
    if (map)
    {
      *map                     = new IdxT[count];
      const auto* sorted       = coo.getMapToSorted();
      const auto* deduplicated = coo.getMapToDeduplicated();
      for (IdxT i = 0; i < count; ++i)
        (*map)[sorted[i]] = deduplicated[i];
    }
  }
} // namespace GridKit::PhasorDynamics
