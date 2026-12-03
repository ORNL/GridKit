/**
 * @file BranchEnzyme.cpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#include <algorithm>

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "BranchImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Jacobian evaluation experimental
     *
     * @return int - error code, 0 = success
     */
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::evaluateJacobian()
    {
      if (J_rows_buffer_ == nullptr)
      {
        const auto size = static_cast<size_t>(bus1_->size() + bus2_->size());
        J_rows_buffer_  = new IdxT[size * size];
        J_cols_buffer_  = new IdxT[size * size];
        J_vals_buffer_  = new RealT[size * size];
      }

      constexpr IdxT invalid       = INVALID_INDEX<IdxT>;
      IdxT           res_indices[] = {invalid, invalid, invalid, invalid};
      IdxT           var_indices[] = {invalid, invalid, invalid, invalid};
      std::ranges::copy(bus1_->getResidualIndices(), res_indices);
      std::ranges::copy(bus2_->getResidualIndices(), res_indices + 2);
      std::ranges::copy(bus1_->getVariableIndices(), var_indices);
      std::ranges::copy(bus2_->getVariableIndices(), var_indices + 2);

      nnz_ = 0;
      Enzyme::Sparse::DhDwb<Branch, Enzyme::Sparse::MemberFunctions::ExternalResidual>::eval(
          this,
          static_cast<size_t>(h_.getSize()),
          static_cast<size_t>(wb_.getSize()),
          res_indices,
          var_indices,
          nullptr,
          nullptr,
          wb_.getData(),
          J_rows_buffer_,
          J_cols_buffer_,
          J_vals_buffer_,
          nnz_);

      this->constructCoo();

      return 0;
    }

    // Available template instantiations
    template class Branch<double, long int>;
    template class Branch<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
