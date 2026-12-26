/**
 * @file BranchDependencyTracking.cpp
 * @author Slaven Peles (peless@ornl.gov)
 *
 */

#include "BranchImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::evaluateParameterJacobian()
    {
      throw Utilities::NotImplementedError(__func__);
    }

    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::evaluateHessian()
    {
      throw Utilities::NotImplementedError(__func__);
    }

    // Available template instantiations
    template class Branch<DependencyTracking::Variable, long int>;
    template class Branch<DependencyTracking::Variable, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
