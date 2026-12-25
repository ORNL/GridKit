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
     * @brief Set the Jacobian entries of `model` to dF/dy + alpha dF/dy'
     *        at the current values.
     *
     * The local values are copied to the stack: the internal variables, then
     * the external values of the buses and of the signal inputs. A system
     * input has no variable index and no entries.
     *
     * @tparam ModelT Fixed-layout model providing the residual kernels.
     * @param[in] model This component as its derived type.
     * @return 0.
     *
     * @pre The system has bound this component.
     * @post `jacobian_entries_` has the entries in system indices.
     */
    template <typename scalar_type, typename index_type>
    template <FixedLayout ModelT>
    int Component<scalar_type, index_type>::evaluateJacobian(const ModelT& model)
    {
      using DfDyT = Enzyme::Sparse::DfDy<ModelT, Enzyme::Sparse::MemberFunctions::Residual>;

      std::array<ScalarT, valueSize<ModelT>()>    y;
      std::array<ScalarT, residualSize<ModelT>()> yp;

      const auto [w, wp]       = gather();
      const IdxT external_size = local_y_.getSize();
      std::copy_n(y_.getData(), size_, y.data());
      std::copy_n(yp_.getData(), size_, yp.data());
      std::copy_n(w, external_size, y.data() + size_);
      std::copy_n(wp, buses_size_, yp.data() + size_);

      jacobian_entries_.nnz = 0;
      DfDyT::eval(&model,
                  size_,
                  external_size,
                  residual_indices_.data(),
                  variable_indices_.data(),
                  y.data(),
                  yp.data(),
                  ONE<RealT>,
                  clock_->alpha,
                  jacobian_entries_.rows.getData(),
                  jacobian_entries_.cols.getData(),
                  jacobian_entries_.values.getData(),
                  jacobian_entries_.nnz);
      assert(jacobian_entries_.nnz <= jacobian_entries_.values.getSize());
      return 0;
    }
  } // namespace EMT
} // namespace GridKit
