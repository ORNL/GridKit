/**
 * @file ComponentEnzyme.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme partials of fixed-layout EMT models.
 *
 * Enzyme's sparsity analysis needs the local values on the stack and the
 * numbers of internal and external variables as run-time loop bounds.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cassert>

#include <GridKit/AutomaticDifferentiation/Enzyme/DfDy.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Set the Jacobian entries of `kernels` to dF/dy + alpha dF/dy'
     *        at the current values.
     *
     * The local values are copied to the stack: the internal variables, then
     * the external values of the buses and of the inputs. An output that
     * is not connected is not differentiated and has no entries.
     *
     * @tparam KernelsT Fixed-layout model providing the residual kernels.
     * @param[in] kernels This component as its derived type.
     * @return 0.
     *
     * @pre The system has bound this component and resolved its indices.
     * @post `jacobian_entries_` has the entries in system indices.
     */
    template <typename scalar_type, typename index_type>
    template <ComponentKernels<scalar_type, index_type> KernelsT>
    int Component<scalar_type, index_type>::evaluateJacobian(const KernelsT& kernels)
    {
      using DfDyT = Enzyme::Sparse::DfDy<KernelsT, Enzyme::Sparse::MemberFunctions::Residual>;

      std::array<ScalarT, valueSize<KernelsT>()> y;
      std::array<ScalarT, valueSize<KernelsT>()> yp;
      const auto [w, wp]       = gather();
      const IdxT external_size = local_y_.getSize();
      std::copy_n(y_.getData(), size_, y.data());
      std::copy_n(yp_.getData(), size_, yp.data());
      std::copy_n(w, external_size, y.data() + size_);
      std::copy_n(wp, external_size, yp.data() + size_);

      IdxT*  rows   = jacobian_entries_.rows.getData();
      IdxT*  cols   = jacobian_entries_.cols.getData();
      RealT* values = jacobian_entries_.values.getData();

      jacobian_entries_.nnz = 0;
      DfDyT::eval(&kernels,
                  size_,
                  external_size,
                  residual_indices_.data(),
                  variable_indices_.data(),
                  y.data(),
                  yp.data(),
                  ONE<RealT>,
                  clock_->alpha,
                  rows,
                  cols,
                  values,
                  jacobian_entries_.nnz);
      assert(jacobian_entries_.nnz <= jacobian_entries_.values.getSize());
      return 0;
    }
  } // namespace EMT
} // namespace GridKit
