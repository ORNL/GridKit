/**
 * @file SystemModel.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT system derivatives assembled from the component entries.
 */

#include <algorithm>
#include <new>
#include <vector>

#include <GridKit/LinearAlgebra/SparseMatrix/CooMatrix.hpp>

#include "SystemModelImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Evaluate the Jacobian entries of every component, then sum them
     *        into the system Jacobian.
     *
     * @return 0 on success, or the status of the first component that fails.
     *
     * @pre `allocate` has succeeded.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateJacobian()
    {
      for (ComponentT* component : blocks_)
      {
        const int status = component->evaluateJacobian();
        if (status != 0)
        {
          return status;
        }
      }

      return refill(*jacobian_, jacobian_assembly_);
    }

    /**
     * @brief Tag each system variable whose derivative a residual uses.
     *
     * Each component tags its internal variables and the external values
     * whose derivatives it reads.
     *
     * @return 0 on success, or the status of the first component that fails.
     *
     * @pre `allocate` has succeeded.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::tagDifferentiable()
    {
      tag_.assign(y_.getSize(), false);
      for (ComponentT* component : blocks_)
      {
        const int status = component->tagDifferentiable();
        if (status != 0)
        {
          return status;
        }
        for (IdxT local = 0; local < component->size_; ++local)
        {
          if (component->tag_[local])
          {
            tag_[component->variable_indices_[local]] = true;
          }
        }
        for (IdxT external = 0; external < component->external_tag_.size(); ++external)
        {
          if (component->external_tag_[external])
          {
            tag_[component->variable_indices_[component->size_ + external]] = true;
          }
        }
      }
      return 0;
    }

    /**
     * @brief Allocate the entries of every component and the system Jacobian.
     *
     * The component entries are structural, so their pattern is the CSR
     * pattern of the system Jacobian.
     *
     * @return 0 on success, 1 if a component fails.
     *
     * @pre `compose` has succeeded.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::allocateDerivatives()
    {
      jacobian_assembly_.entries.clear();
      for (ComponentT* component : blocks_)
      {
        if (component->allocate() != 0 || component->evaluateJacobian() != 0)
        {
          return 1;
        }
        jacobian_assembly_.entries.push_back(&component->jacobian_entries_);
      }

      jacobian_ = assemble(y_.getSize(), y_.getSize(), jacobian_assembly_);
      return 0;
    }

    /**
     * @brief Sort and deduplicate the component entries into a CSR matrix.
     *
     * @param[in] rows Number of rows.
     * @param[in] cols Number of columns.
     * @param[in,out] assembly Component entries, and on return the CSR value of each.
     * @return The CSR matrix, its values the sums of the entries.
     *
     * @throws std::bad_alloc if the map cannot be allocated.
     */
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
        Log::error() << "EMT::SystemModel: failed to allocate the CSR map\n";
        throw std::bad_alloc{};
      }

      // Handed off to the COO matrix
      IdxT*  rows_dup = new IdxT[nnz_dup];
      IdxT*  cols_dup = new IdxT[nnz_dup];
      RealT* vals_dup = new RealT[nnz_dup];

      IdxT first = 0;
      for (const CooBufferT* entries : assembly.entries)
      {
        std::copy_n(entries->rows.getData(), entries->nnz, rows_dup + first);
        std::copy_n(entries->cols.getData(), entries->nnz, cols_dup + first);
        std::copy_n(entries->values.getData(), entries->nnz, vals_dup + first);
        first += entries->nnz;
      }

      LinearAlgebra::CooMatrix<RealT, IdxT> coo(rows, cols, nnz_dup, &rows_dup, &cols_dup, &vals_dup);

      IdxT*      row_ptrs = coo.getCsrRowData();
      const IdxT nnz      = coo.getNnz();

      IdxT*  csr_cols = new IdxT[nnz];
      RealT* csr_vals = new RealT[nnz];
      std::copy(coo.getColData(), coo.getColData() + nnz, csr_cols);
      std::copy(coo.getValues(), coo.getValues() + nnz, csr_vals);

      const IdxT* map_to_sorted = coo.getMapToSorted();
      const IdxT* map_to_dedup  = coo.getMapToDeduplicated();

      IdxT* map = assembly.map_to_csr.getData();
      for (IdxT sorted = 0; sorted < nnz_dup; ++sorted)
      {
        map[map_to_sorted[sorted]] = map_to_dedup[sorted];
      }
      assembly.map_to_csr.setDataUpdated();

      return std::make_unique<CsrMatrixT>(rows, cols, nnz, &row_ptrs, &csr_cols, &csr_vals);
    }

    /**
     * @brief Sum the component entries into the values of `matrix`.
     *
     * @param[in,out] matrix System Jacobian that `assemble` built.
     * @param[in] assembly Component entries and the CSR value of each.
     * @return 0 on success, 1 if the number of entries changed since assembly.
     */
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
        Log::error() << "EMT::SystemModel: " << nnz_dup << " derivative entries, but "
                     << assembly.map_to_csr.getSize() << " at assembly\n";
        return 1;
      }

      RealT* values = matrix.getValues();
      std::fill_n(values, matrix.getNnz(), ZERO<RealT>);

      const IdxT* csr = assembly.map_to_csr.getData();
      for (const CooBufferT* entries : assembly.entries)
      {
        const RealT* entry_values = entries->values.getData();
        for (IdxT entry = 0; entry < entries->nnz; ++entry)
        {
          values[csr[entry]] += entry_values[entry];
        }
        csr += entries->nnz;
      }

      return matrix.setUpdated(memory::HOST);
    }

    // Available template instantiations
    template class Component<double, size_t>;
    template class SystemModel<double, size_t>;
  } // namespace EMT
} // namespace GridKit
