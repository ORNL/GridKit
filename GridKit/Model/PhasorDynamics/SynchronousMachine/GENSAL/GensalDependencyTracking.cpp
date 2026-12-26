#include "GensalImpl.hpp"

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
    int Gensal<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    /**
     * @brief Adjoint integrand evaluation not implemented
     */
    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::evaluateAdjointIntegrand()
    {
      return Component<scalar_type, index_type>::evaluateAdjointIntegrand();
    }

    // Available template instantiations
    template class Gensal<DependencyTracking::Variable, long int>;
    template class Gensal<DependencyTracking::Variable, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
