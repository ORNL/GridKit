
#include "GenClassicalImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Evaluate DependencyTracking::Variable Jacobian.
     *
     * @note Currently only used for testing.
     *
     * DependencyTracking::Variable stores the Jacobian as dependency maps,
     * updated during calls to evaluateResidual().
     *
     * @return int - error code, 0 = success
     */
    template <typename scalar_type, typename index_type>
    int GenClassical<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    /// Available with Enzyme only
    template <typename scalar_type, typename index_type>
    int GenClassical<scalar_type, index_type>::evaluateHessian(const RealT* lambda)
    {
      return Component<ScalarT, IdxT>::evaluateHessian(lambda);
    }

    // Available template instantiations
    template class GenClassical<DependencyTracking::Variable, long int>;
    template class GenClassical<DependencyTracking::Variable, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
