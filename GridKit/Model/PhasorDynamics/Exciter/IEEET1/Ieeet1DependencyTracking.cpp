/**
 * @file Ieeet1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 *
 * @brief Definition of a IEEET1 Exciter.
 *
 */

#include "Ieeet1Impl.hpp"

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
       * @return int - error code, 0 = success
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      /// Available with Enzyme only
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::evaluateHessian(const RealT* lambda)
      {
        return Component<ScalarT, IdxT>::evaluateHessian(lambda);
      }

      // Available template instantiations
      template class Ieeet1<DependencyTracking::Variable, long int>;
      template class Ieeet1<DependencyTracking::Variable, size_t>;

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
