/**
 * @file ConstantSignalSourceDependencyTracking.cpp
 * @author Philip Fackler (facklerpw@ornl.gov)
 *
 */

#include "ConstantSignalSourceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Evaluate the DependencyTracking::Variable Jacobian
     *
     * @return int - error code, 0 = success
     */
    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();
      return 0;
    }

    /**
     * @brief Adjoint integrand evaluation not implemented
     */
    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateAdjointIntegrand()
    {
      return Component<scalar_type, index_type>::evaluateAdjointIntegrand();
    }

    // Available template instantiations
    template class ConstantSignalSource<DependencyTracking::Variable, long int>;
    template class ConstantSignalSource<DependencyTracking::Variable, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
