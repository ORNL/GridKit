/**
 * @file ScrxDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the SCRX exciter model.
 */

#include "ScrxImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /**
       * @brief Evaluate DependencyTracking::Variable Jacobian.
       *
       * @note Currently only used for testing.
       *
       * DependencyTracking::Variable stores the Jacobian as dependency maps,
       * updated during calls to evaluateResidual().
       *
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      /**
       * @brief Adjoint integrand evaluation not implemented
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::evaluateAdjointIntegrand()
      {
        return Component<scalar_type, index_type>::evaluateAdjointIntegrand();
      }

      // Available template instantiations
      template class Scrx<DependencyTracking::Variable, long int>;
      template class Scrx<DependencyTracking::Variable, size_t>;

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
