/**
 * @file BusEnzyme.cpp
 * @brief Optimal power flow bus instantiation with Enzyme derivatives.
 */

#include <algorithm>
#include <array>
#include <cassert>

#include <GridKit/AutomaticDifferentiation/Enzyme/D2LDx2.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/DgDx.hpp>

#include "BusImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    // Enzyme's sparsity analysis needs stack arrays and a run-time variable count.
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::evaluateJacobian()
    {
      std::array<ScalarT, Utilities::enum_size<InternalVariablesT>()> x;
      std::copy_n(x_.getData(), x.size(), x.data());

      auto& entries = this->jacobian_entries_;
      entries.nnz   = 0;
      Enzyme::Sparse::DgDx<Bus>::eval(this,
                                      x_.getSize(),
                                      this->constraint_indices_.getData(),
                                      this->variable_indices_.getData(),
                                      x.data(),
                                      entries.rows.getData(),
                                      entries.cols.getData(),
                                      entries.values.getData(),
                                      entries.nnz);
      assert(entries.nnz <= entries.values.getSize());
      entries.setDataUpdated();
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::evaluateHessian(RealT sigma)
    {
      std::array<ScalarT, Utilities::enum_size<InternalVariablesT>()> x;
      std::array<RealT, Utilities::enum_size<InternalConstraintsT>()> lambda;
      std::copy_n(x_.getData(), x.size(), x.data());
      std::copy_n(this->lambda_.getData(), lambda.size(), lambda.data());

      auto& entries = this->hessian_entries_;
      entries.nnz   = 0;
      Enzyme::Sparse::D2LDx2<Bus>::eval(this,
                                        x_.getSize(),
                                        this->variable_indices_.getData(),
                                        x.data(),
                                        sigma,
                                        lambda.data(),
                                        entries.rows.getData(),
                                        entries.cols.getData(),
                                        entries.values.getData(),
                                        entries.nnz);
      assert(entries.nnz <= entries.values.getSize());
      entries.keepLowerTriangle();
      entries.setDataUpdated();
      return 0;
    }

    // Available template instantiations
    template class Bus<double, size_t>;
  } // namespace OptimalPowerFlow
} // namespace GridKit
