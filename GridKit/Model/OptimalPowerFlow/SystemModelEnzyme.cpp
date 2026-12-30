/**
 * @file SystemModelEnzyme.cpp
 * @brief Optimal power flow system derivatives from model Enzyme entries.
 *
 * Each model writes its derivative entries to its own buffer, so the
 * models can be differentiated in parallel. `refill` then adds every entry
 * into the CSR values, and entries from devices at the same bus land on the
 * same value, so a parallel refill must synchronize those additions.
 */

#include <algorithm>
#include <new>

#include <GridKit/LinearAlgebra/SparseMatrix/CooMatrix.hpp>

#include "SystemModelImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateGradient()
    {
      gradient_.setToZero();
      for (const auto& bus : buses_)
      {
        const int status = bus->evaluateGradient();
        if (status != 0)
        {
          return status;
        }
      }

      for (const auto& device : devices_)
      {
        const int status = device->evaluateGradient();
        if (status != 0)
        {
          return status;
        }
      }
      gradient_.setDataUpdated();

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateJacobian()
    {
      for (const auto& bus : buses_)
      {
        const int status = bus->evaluateJacobian();
        if (status != 0)
        {
          return status;
        }
      }

      for (const auto& device : devices_)
      {
        const int status = device->evaluateJacobian();
        if (status != 0)
        {
          return status;
        }
      }

      return refill(*jacobian_, jacobian_assembly_);
    }

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateHessian(RealT sigma)
    {
      for (const auto& bus : buses_)
      {
        const int status = bus->evaluateHessian(sigma);
        if (status != 0)
        {
          return status;
        }
      }

      for (const auto& device : devices_)
      {
        const int status = device->evaluateHessian(sigma);
        if (status != 0)
        {
          return status;
        }
      }

      return refill(*hessian_, hessian_assembly_);
    }

    /// CSR patterns from the model entries, which are structural
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::allocateDerivatives()
    {
      jacobian_assembly_.entries.clear();
      hessian_assembly_.entries.clear();
      for (const auto& bus : buses_)
      {
        if (bus->evaluateJacobian() != 0 || bus->evaluateHessian(ONE<RealT>) != 0)
        {
          return 1;
        }

        jacobian_assembly_.entries.push_back(&bus->jacobianEntries());
        hessian_assembly_.entries.push_back(&bus->hessianEntries());
      }

      for (const auto& device : devices_)
      {
        if (device->evaluateJacobian() != 0 || device->evaluateHessian(ONE<RealT>) != 0)
        {
          return 1;
        }

        jacobian_assembly_.entries.push_back(&device->jacobianEntries());
        hessian_assembly_.entries.push_back(&device->hessianEntries());
      }

      jacobian_ = assemble(g_.getSize(), x_.getSize(), jacobian_assembly_);
      hessian_  = assemble(x_.getSize(), x_.getSize(), hessian_assembly_);

      return 0;
    }

    /// Sort and deduplicate the entries of `assembly` into a CSR matrix, and record the CSR entry of each
    template <typename scalar_type, typename index_type>
    std::unique_ptr<typename SystemModel<scalar_type, index_type>::CsrMatrixT>
    SystemModel<scalar_type, index_type>::assemble(IdxT rows, IdxT cols, Assembly& assembly) const
    {
      IdxT nnz_dup = 0;
      for (const CooBufferT* entries : assembly.entries)
      {
        nnz_dup += entries->nnz;
      }

      if (assembly.map_to_csr.resize(nnz_dup) != 0)
      {
        Log::error() << "OptimalPowerFlow::SystemModel: failed to allocate the CSR map\n";
        throw std::bad_alloc{};
      }

      // COO triplet arrays, handed off to the COO matrix
      IdxT*  rows_dup = new IdxT[nnz_dup];
      IdxT*  cols_dup = new IdxT[nnz_dup];
      RealT* vals_dup = new RealT[nnz_dup];

      IdxT counter = 0;
      for (const CooBufferT* entries : assembly.entries)
      {
        std::copy_n(entries->rows.getData(), entries->nnz, rows_dup + counter);
        std::copy_n(entries->cols.getData(), entries->nnz, cols_dup + counter);
        std::copy_n(entries->values.getData(), entries->nnz, vals_dup + counter);
        counter += entries->nnz;
      }

      LinearAlgebra::CooMatrix<RealT, IdxT> coo(rows, cols, nnz_dup, &rows_dup, &cols_dup, &vals_dup);

      // Populate CSR data with sort and deduplicate
      IdxT*      row_ptrs = coo.getCsrRowData();
      const IdxT nnz      = coo.getNnz();

      IdxT*  csr_cols = new IdxT[nnz];
      RealT* csr_vals = new RealT[nnz];
      std::copy(coo.getColData(), coo.getColData() + nnz, csr_cols);
      std::copy(coo.getValues(), coo.getValues() + nnz, csr_vals);

      const IdxT* map_to_sorted = coo.getMapToSorted();
      const IdxT* map_to_dedup  = coo.getMapToDeduplicated();

      IdxT* map = assembly.map_to_csr.getData();
      for (IdxT i = 0; i < nnz_dup; ++i)
      {
        map[map_to_sorted[i]] = map_to_dedup[i];
      }
      assembly.map_to_csr.setDataUpdated();

      return std::make_unique<CsrMatrixT>(rows, cols, nnz, &row_ptrs, &csr_cols, &csr_vals);
    }

    /// Sum the model entries into the CSR values, or fail if their number changed
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::refill(CsrMatrixT& matrix, const Assembly& assembly) const
    {
      IdxT nnz_dup = 0;
      for (const CooBufferT* entries : assembly.entries)
      {
        nnz_dup += entries->nnz;
      }

      if (nnz_dup != assembly.map_to_csr.getSize())
      {
        Log::error() << "OptimalPowerFlow::SystemModel: " << nnz_dup << " derivative entries, but "
                     << assembly.map_to_csr.getSize() << " at assembly\n";
        return 1;
      }

      const IdxT* map    = assembly.map_to_csr.getData();
      RealT*      values = matrix.getValues();
      std::fill_n(values, matrix.getNnz(), ZERO<RealT>);

      IdxT counter = 0;
      for (const CooBufferT* entries : assembly.entries)
      {
        const RealT* entry_values = entries->values.getData();
        for (IdxT k = 0; k < entries->nnz; ++k)
        {
          values[map[counter++]] += entry_values[k];
        }
      }

      return matrix.setUpdated(memory::HOST);
    }

    // Available template instantiations
    template class BusBase<double, size_t>;
    template class Component<double, size_t>;
    template class SystemModel<double, size_t>;
  } // namespace OptimalPowerFlow
} // namespace GridKit
