/**
 * @file ComponentEnzyme.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the Enzyme Jacobian of EMT components.
 *
 * Local variables live on the stack, where Enzyme's sparsity analysis works,
 * and their count is a run-time argument, which Enzyme needs for the loop.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>

#include <GridKit/AutomaticDifferentiation/Enzyme/DgDx.hpp>
#include <GridKit/Model/EMT/Component.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Evaluate the COO entries of a model of fixed size with Enzyme.
     *
     * An unconnected input is a constant. An entry that is zero for the
     * present values is kept, so the entries do not depend on the values.
     *
     * @tparam model_type Fixed-size device implementing the residual kernels.
     * @param[in] model This component as its derived type.
     *
     * @return The first failing kernel status, negative for invalid dimensions or sparsity, or zero.
     * @pre The system has bound this component and gathered its inputs.
     */
    template <typename scalar_type, typename index_type>
    template <typename model_type>
    int Component<scalar_type, index_type>::evaluateEnzymePartials(const model_type& model)
    {
      using ModelT   = model_type;
      using Fn       = Enzyme::Sparse::MemberFunctions;
      using WrapperT = Enzyme::Sparse::ModelWrapper<ModelT, Fn::Residual>;

      constexpr size_t MAX_ENTRIES = WrapperT::NUM_INPUTS * WrapperT::NUM_OUTPUTS;

      if (size_ != WrapperT::NUM_INTERNAL_INPUTS
          || 2 * size_ + w_size_ != WrapperT::NUM_INPUTS
          || size_ + h_size_ != WrapperT::NUM_OUTPUTS)
      {
        Log::error() << "EMT model dimensions disagree with the Enzyme wrapper\n";
        return -1;
      }

      std::array<ScalarT, WrapperT::NUM_INPUTS> x;
      std::copy_n(y_.getData(), size_, x.data());
      std::copy_n(yp_.getData(), size_, x.data() + size_);
      std::copy_n(w_.getData(), w_size_, x.data() + 2 * size_);

      // The differentiated wrapper cannot return a failing kernel status.
      std::array<ScalarT, WrapperT::NUM_OUTPUTS> residual;
      if (const int status = evaluateKernels(model, x.data(), x.data() + size_, x.data() + 2 * size_, residual.data(), residual.data() + size_))
      {
        return status;
      }

      std::array<IdxT, WrapperT::NUM_OUTPUTS> row_indices;
      std::copy_n(f_indices_.getData(), size_, row_indices.data());
      if constexpr (WrapperT::NUM_OUTPUTS > WrapperT::NUM_INTERNAL_INPUTS)
      {
        std::copy_n(h_indices_.getData(), h_size_, row_indices.data() + size_);
      }

      // Dependency 2k denotes system variable k and 2k + 1 its derivative.
      std::array<IdxT, WrapperT::NUM_INPUTS> column_indices;
      column_indices.fill(INVALID_INDEX<IdxT>);
      for (IdxT j = 0; j < size_; ++j)
      {
        column_indices[j]         = 2 * y_indices_.getData()[j];
        column_indices[size_ + j] = 2 * y_indices_.getData()[j] + 1;
      }
      for (IdxT j = 0; j < w_size_; ++j)
      {
        const IdxT index = w_indices_.getData()[j];
        if (index != INVALID_INDEX<IdxT>)
        {
          column_indices[2 * size_ + j] = 2 * index + static_cast<IdxT>(w_tag_[j]);
        }
      }

      std::array<IdxT, MAX_ENTRIES>  rows;
      std::array<IdxT, MAX_ENTRIES>  columns;
      std::array<RealT, MAX_ENTRIES> values;
      IdxT                           count = 0;
      Enzyme::Sparse::DgDx<ModelT, Fn::Residual>::eval(&model,
                                                       2 * size_ + w_size_,
                                                       row_indices.data(),
                                                       column_indices.data(),
                                                       x.data(),
                                                       rows.data(),
                                                       columns.data(),
                                                       values.data(),
                                                       count);

      for (IdxT i = 0; i < count; ++i)
      {
        const bool  derivative = columns[i] % 2 != 0;
        const RealT dfdy       = derivative ? ZERO<RealT> : values[i];
        const RealT dfdyp      = derivative ? values[i] : ZERO<RealT>;
        if (!setPartial(i, rows[i], columns[i] / 2, dfdy, dfdyp))
        {
          return -1;
        }
      }
      return finishPartials(count);
    }
  } // namespace EMT
} // namespace GridKit
