/**
 * @file Tgov1DependencyTracking.cpp
 *
 */

#include "Tgov1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::evaluateParameterJacobian()
      {
        throw Utilities::NotImplementedError(__func__);
      }

      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::evaluateHessian()
      {
        throw Utilities::NotImplementedError(__func__);
      }

      // Available template instantiations
      template class Tgov1<DependencyTracking::Variable, long int>;
      template class Tgov1<DependencyTracking::Variable, size_t>;

    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
